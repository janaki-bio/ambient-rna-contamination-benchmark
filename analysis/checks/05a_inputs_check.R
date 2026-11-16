# 05a_inputs_check.R
# Phase 5 feasibility check 1 (docs/phase5_design.md, DRAFT; 2026-10-23;
# read-only). Inventory of the existing Phase 4 / 4b outputs that the Phase 5
# signals (S1-S5) and truth labels would read: what each stored file holds,
# how many units exist per set x scenario, and what is not stored. No
# signal is computed.
#
# Reads: data/intermediate/04_base/shared.rds, one example file of each kind
# (scenario file, methods rds atlas / data clusters, FastCAR rds), the file
# listings of every set, results/04b_de/statements/seed_values.csv.
# Output: results/checks/05a_inputs/{inventory.csv, structure.txt, summary.txt}.
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/checks/05a_inputs_check.R

source("analysis/sim_helpers.R")
check_root()
options(width = 200)
od <- "results/checks/05a_inputs"
dir.create(od, recursive = TRUE, showWarnings = FALSE)
txt <- character()
say <- function(...) { x <- paste0(...); txt <<- c(txt, x); cat(x, "\n") }
str_txt <- function(x, max.level = 2) capture.output(str(x, max.level = max.level, give.attr = FALSE, list.len = 40))

# ---- 1. Unit counts per set x seed x scenario ---------------------------------
count_dir <- function(root, set, ext = "rds") {
  if (!dir.exists(root)) return(NULL)
  seeds <- list.files(root, pattern = "^seed[0-9]+$")
  do.call(rbind, lapply(seeds, function(sd) {
    scs <- list.dirs(file.path(root, sd), recursive = FALSE, full.names = FALSE)
    scs <- setdiff(scs, c("planted"))
    if (!length(scs)) return(NULL)
    do.call(rbind, lapply(scs, function(sc) {
      f <- list.files(file.path(root, sd, sc), pattern = sprintf("^sample[0-9]+\\.%s$", ext), full.names = TRUE)
      data.frame(set = set, seed = sd, scenario = sc, n_files = length(f),
                 mb = round(sum(file.size(f)) / 2^20, 1))
    }))
  }))
}
inv <- rbind(
  count_dir("data/intermediate/04_sim", "scenario files (cells + non-cell droplets)"),
  count_dir("data/intermediate/04_methods", "methods rds, atlas clusters"),
  count_dir("data/intermediate/04b_datacl", "methods rds, data clusters"),
  count_dir("data/intermediate/04b_fastcar/primary", "FastCAR primary rds"),
  count_dir("results/04_methods", "methods csv, atlas clusters", "csv"),
  count_dir("results/04b_datacl", "methods csv, data clusters", "csv"))
write.csv(inv, file.path(od, "inventory.csv"), row.names = FALSE)
agg <- aggregate(cbind(n_files, mb) ~ set + scenario, inv, sum)
say("## 1. Units per set x scenario (summed over seeds; seed0 = null versions)")
txt <- c(txt, capture.output(print(agg, row.names = FALSE))); print(agg, row.names = FALSE)

# ---- 2. What each stored file holds ------------------------------------------
st <- character()
sh <- readRDS(shared_file())
st <- c(st, "## shared.rds", str_txt(sh, 1),
        sprintf("soup_peak: %d samples (native peak-window soup counts per sample)", length(sh$soup_peak)),
        sprintf("types: %s", paste(names(sh$types), collapse = ", ")))
p1 <- readRDS(plan_file(1)); st <- c(st, "", "## plan.rds (seed 1)", str_txt(p1, 1)); rm(p1)
v <- readRDS(vectors_file(16)); st <- c(st, "", "## sample16_vectors.rds", str_txt(v, 1)); rm(v)
b <- readRDS(base_file(16))
st <- c(st, "", "## 04_base sample16.rds", str_txt(b, 1), "cell_meta columns:", paste(names(b$cell_meta), collapse = ", ")); rm(b)
sc <- readRDS(layer_file(1, "c6_f0.10", 24))
st <- c(st, "", "## scenario file seed1/c6_f0.10/sample24.rds", str_txt(sc, 1),
        "cell_added columns:", paste(names(sc$cell_added), collapse = ", "), "meta:", str_txt(sc$meta, 1)); rm(sc)
m <- readRDS("data/intermediate/04_methods/seed1/c6_f0.10/sample24.rds")
st <- c(st, "", "## methods rds (atlas) seed1/c6_f0.10/sample24.rds", str_txt(m, 1),
        "pb$none:", str_txt(m$pb$none, 1), "soupx (automatic):", str_txt(m$soupx, 1),
        "soupx_hb:", str_txt(m$soupx_hb, 1))
m <- readRDS("data/intermediate/04b_datacl/seed1/c6_f0.10/sample24.rds")
st <- c(st, "", "## methods rds (data clusters) seed1/c6_f0.10/sample24.rds", str_txt(m, 1),
        "clusters:", str_txt(m$clusters, 1)); rm(m)
fc <- list.files("data/intermediate/04b_fastcar/primary/seed1/c6_f0.10", full.names = TRUE)[1]
if (!is.na(fc)) { m <- readRDS(fc); st <- c(st, "", paste("## FastCAR rds", fc), str_txt(m, 1)); rm(m) }
writeLines(st, file.path(od, "structure.txt"))

# ---- 3. Comparison-level truth available in development -----------------------
sv <- read.csv("results/04b_de/statements/seed_values.csv")
none <- sv[sv$method == "none", c("set", "seed", "scenario", "B_FP_noHb_excess")]
names(none)[4] <- "none_excess"
x <- merge(sv[sv$method != "none", ], none, by = c("set", "seed", "scenario"))
x <- x[x$scenario != "f0" & !grepl("null", x$scenario) & !is.na(x$B_FP_noHb_excess), ]
x$s2_holds <- x$B_FP_noHb_excess <= 0.10 * x$none_excess | x$B_FP_noHb_excess <= 5
x$s2_fails <- !x$s2_holds
tab <- aggregate(cbind(units = 1, s2_fails) ~ set + method, x, sum)
say("")
say("## 3. Development comparison units with an S2 status (seed_values.csv; method x scenario x seed; f > 0)")
txt <- c(txt, capture.output(print(tab, row.names = FALSE))); print(tab, row.names = FALSE)
tab2 <- aggregate(cbind(units = 1, s2_fails) ~ set + scenario, x, sum)
txt <- c(txt, "", capture.output(print(tab2, row.names = FALSE))); print(tab2, row.names = FALSE)
write.csv(x, file.path(od, "dev_comparison_units.csv"), row.names = FALSE)
say("")
say("Detail of stored structures: ", file.path(od, "structure.txt"))
writeLines(txt, file.path(od, "summary.txt"))
cat("Done.\n")
