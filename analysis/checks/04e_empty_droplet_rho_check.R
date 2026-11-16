# 04e_empty_droplet_rho_check.R
# Phase 4, Step 4.1: for the "absolute per-droplet" contamination model
# (docs/phase4_design.md, section 7), what is the typical count of a truly
# empty droplet, and what native contamination (rho) does it imply?
#
# Truly empty droplets. Non-cell barcodes form two populations: a large
# low-count tail (1-10 UMIs; far more barcodes than droplet partitions,
# mostly barcode errors) and a distinct peak of empty droplets (gel beads
# without a cell) at tens of UMIs. Per sample, among non-cell barcodes with
# 10 <= UMIs < 1000: the mode of a kernel density of log10(UMIs); the empty
# window is [mode / 2, mode * 2]; the typical empty count t is the median
# UMIs inside the window. Comparison: median of non-cell barcodes with
# 10 <= UMIs < 100 (fixed range). Non-cell = not in the sample's cell
# barcodes (all called cells, including doublets / stripped nuclei).
#
# Implied native rho per cell = t / cell library size (clean cells: atlas
# not doublet / stripped / unassigned; Tal1 celltype.mapped not Doublet /
# Stripped). Assumes a cell droplet captures as much ambient RNA as an empty
# droplet, so it is a lower bound if cells carry extra (e.g. surface-bound)
# ambient RNA. Also: the factor k that the absolute model needs for a median
# cell to reach an extra-soup fraction f: k = f / (1 - f) * median(L) / t.
# Design factor c (docs/phase4_design.md, section 7): native cell ambient =
# c * t, so k = f / (1 - f) * median(L) / (c * t) and the typical empty
# droplet grows to t * (1 + k); flagged when that reaches the sample's
# smallest clean-cell library. C_FACTORS (default "1,6") sets the c values.
#
# Samples: atlas E8.0-E8.5 (base dataset) and Tal1 1-4 (to compare with the
# Phase 3 SoupX estimates, results/03_soupx/contamination_fraction.csv).
# Cached files only (ExperimentHub localHub; Tal1 cells from
# data/intermediate/03_soupx/sample<N>_filtered.rds). One sample per R
# process, then SAMPLE=summary:
#   for s in atlas:16 atlas:33 ... tal1:4 summary; do
#     docker run --rm --name ambient-04e --memory=10g --memory-swap=10g \
#       --user "$(id -u):$(id -g)" -e HOME=/tmp \
#       -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache -e SAMPLE=$s \
#       -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#       ambient-r:0.2 Rscript analysis/checks/04e_empty_droplet_rho_check.R
#   done
#
# Output: results/checks/04e_empty_droplet_rho/ (<dataset>_sample<N>.csv,
# <dataset>_sample<N>_hist.csv, implied_rho.csv, k_empty_by_c.csv, summary.txt)

if (!file.exists(".project-root")) {
  stop("Run this script from the project root.")
}
out_dir <- "results/checks/04e_empty_droplet_rho"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
atlas_set <- c(16, 33, 34, 35, 24, 25, 28, 17, 29, 36, 37)
all_ids <- c(paste0("atlas:", atlas_set), paste0("tal1:", 1:4))
arg <- Sys.getenv("SAMPLE")
f_levels <- c(0.02, 0.05, 0.10, 0.20)
c_factors <- as.numeric(strsplit(Sys.getenv("C_FACTORS", "1,6"), ",")[[1]])

# ---- Summary mode -----------------------------------------------------------
if (arg == "summary") {
  files <- file.path(out_dir, paste0(sub(":", "_sample", all_ids), ".csv"))
  if (!all(file.exists(files))) stop("Missing: ", paste(files[!file.exists(files)], collapse = ", "))
  tab <- do.call(rbind, lapply(files, read.csv, stringsAsFactors = FALSE))
  p3 <- read.csv("results/03_soupx/contamination_fraction.csv", stringsAsFactors = FALSE)
  is_t <- tab$dataset == "tal1"
  pick <- function(meth) p3$rho[p3$method == meth][match(tab$sample[is_t], p3$sample[p3$method == meth])]
  tab$soupx_auto <- NA_real_
  tab$soupx_hb <- NA_real_
  tab$soupx_auto[is_t] <- pick("soupx_auto")
  tab$soupx_hb[is_t] <- pick("soupx_hb")
  write.csv(tab, file.path(out_dir, "implied_rho.csv"), row.names = FALSE)
  f3 <- function(x) formatC(x, format = "f", digits = 4)
  show <- data.frame(
    set = tab$dataset, sample = tab$sample, stage = tab$stage,
    window = paste0(tab$win_lo, "-", tab$win_hi), empties = tab$n_window,
    t = tab$t_typical, t_10_99 = tab$t_fixed, med_lib = tab$lib_median,
    rho_med = f3(tab$rho_median), rho_IQR = paste0(f3(tab$rho_q25), "-", f3(tab$rho_q75)),
    rho_5_95 = paste0(f3(tab$rho_q05), "-", f3(tab$rho_q95)),
    soupx_auto = ifelse(is.na(tab$soupx_auto), "", f3(tab$soupx_auto)),
    soupx_hb = ifelse(is.na(tab$soupx_hb), "", f3(tab$soupx_hb)))
  kt <- data.frame(set = tab$dataset, sample = tab$sample,
                   setNames(lapply(f_levels, function(f) round(f / (1 - f) * tab$lib_median / tab$t_typical, 1)),
                            paste0("k_f", f_levels)))
  # k and typical empty count per sample, f and c (atlas samples only).
  at <- tab[tab$dataset == "atlas", ]
  kc <- do.call(rbind, lapply(c_factors, function(cc) do.call(rbind, lapply(f_levels, function(f) {
    k <- f / (1 - f) * at$lib_median / (cc * at$t_typical)
    data.frame(c = cc, f = f, sample = at$sample, native_rho_median = cc * at$rho_median,
               k = k, empty_typical = at$t_typical * (1 + k), lib_min = at$lib_min,
               exceeds_min_cell = at$t_typical * (1 + k) >= at$lib_min)
  }))))
  write.csv(kc, file.path(out_dir, "k_empty_by_c.csv"), row.names = FALSE)
  kc_txt <- character()
  for (cc in c_factors) {
    w <- data.frame(sample = at$sample, t = at$t_typical, lib_min = at$lib_min,
                    native_rho = sprintf("%.4f", cc * at$rho_median))
    for (f in f_levels) {
      x <- kc[kc$c == cc & kc$f == f, ]
      w[[paste0("f", f)]] <- paste0(formatC(x$k, format = "f", digits = 1), " / ",
                                    round(x$empty_typical), ifelse(x$exceeds_min_cell, " !", ""))
    }
    kc_txt <- c(kc_txt, paste0("c = ", cc, ": k / typical empty count (UMIs); ! = reaches the smallest cell library"),
                capture.output(print(w, row.names = FALSE)), "")
  }
  txt <- c(paste0("# 04e empty-droplet implied rho check (", format(Sys.time(), tz = "UTC"), " UTC)"),
           "window = empty-droplet window [mode/2, mode*2] (UMIs); empties = non-cell droplets in it;",
           "t = median UMIs in the window; t_10_99 = median of non-cell droplets with 10-99 UMIs;",
           "rho = t / cell library (clean cells): median, IQR, 5-95%. soupx_* = Phase 3 (Tal1 only).", "",
           capture.output(print(show, row.names = FALSE)), "",
           "Absolute model: k for the median cell to reach extra-soup fraction f (k = f/(1-f) * median L / t);",
           "empty droplets grow by a factor (1 + k):",
           capture.output(print(kt, row.names = FALSE)), "",
           "Design factor c (native cell ambient = c * t; atlas samples):", kc_txt, "Done.")
  writeLines(txt, file.path(out_dir, "summary.txt"))
  cat(txt, sep = "\n")
  quit(save = "no")
}

# ---- Per-sample mode ----------------------------------------------------------
if (!(arg %in% all_ids)) stop("Set SAMPLE to one of ", paste(all_ids, collapse = ", "), " or summary.")
if (!nzchar(Sys.getenv("EXPERIMENT_HUB_CACHE"))) {
  stop("Set EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache (docker run -e ...).")
}
ds <- sub(":.*", "", arg)
s <- as.integer(sub(".*:", "", arg))
suppressPackageStartupMessages(library(ExperimentHub))
eh <- ExperimentHub(localHub = TRUE)
q <- query(eh, "MouseGastrulationData")
hub_get <- function(file) {
  hit <- names(q)[q$rdatapath == file]
  if (length(hit) != 1) stop(file, " is not cached; this check does not download.")
  eh[[hit]]
}

t0 <- Sys.time()
if (ds == "atlas") {
  raw <- hub_get(sprintf("MouseGastrulationData/atlas/1.0.0/counts-raw-sample%d.rds", s))
  cd <- as.data.frame(hub_get(sprintf("MouseGastrulationData/atlas/1.0.0/coldata-sample%d.rds", s)))
  cells <- cd$barcode
  clean <- !(is.na(cd$celltype) | cd$celltype %in% c("Doublet", "Stripped") |
               (as.logical(cd$doublet) %in% TRUE) | (as.logical(cd$stripped) %in% TRUE))
  clean_cells <- cells[clean]
  stage <- paste(unique(as.character(cd$stage)), collapse = "|")
} else {
  raw <- hub_get(sprintf("MouseGastrulationData/tal1-chimera/1.0.0/counts-raw-sample%d.rds", s))
  meta <- readRDS(sprintf("data/intermediate/03_soupx/sample%d_filtered.rds", s))$meta
  cells <- rownames(meta)
  clean_cells <- cells[!(as.character(meta$celltype.mapped) %in% c("Doublet", "Stripped"))]
  stage <- "E8.5"
}
n <- Matrix::colSums(raw)
names(n) <- colnames(raw)
rm(raw)
if (!all(cells %in% names(n))) stop("cell barcodes missing from the raw matrix")
lib <- n[clean_cells]
e <- n[!(names(n) %in% cells)]

# Empty-droplet peak: mode of log10 UMIs among non-cell droplets, 10-999 UMIs.
le <- log10(e[e >= 10 & e < 1000])
d <- density(le, bw = 0.05)
mode_umis <- 10^d$x[which.max(d$y)]
win <- c(ceiling(mode_umis / 2), floor(mode_umis * 2))
in_win <- e >= win[1] & e <= win[2]
t_typ <- median(e[in_win])
t_fix <- median(e[e >= 10 & e < 100])
rho <- t_typ / lib
qs <- quantile(rho, c(0.05, 0.25, 0.5, 0.75, 0.95))

br <- c(0, 1, 2, 3, 5, 10, 20, 50, 100, 200, 500, 1000, Inf)
h <- data.frame(bin = levels(cut(0, br, right = FALSE)),
                droplets = as.vector(table(cut(e, br, right = FALSE))))
write.csv(h, file.path(out_dir, sprintf("%s_sample%d_hist.csv", ds, s)), row.names = FALSE)

res <- data.frame(
  dataset = ds, sample = s, stage = stage, barcodes = length(n), cells = length(cells),
  clean_cells = length(clean_cells), noncell = length(e), noncell_zero = sum(e == 0),
  mode_umis = round(mode_umis, 1), win_lo = win[1], win_hi = win[2], n_window = sum(in_win),
  window_umi_share = round(sum(e[in_win]) / sum(e), 3),
  soup_range_in_window = round(sum(in_win & e < 100) / sum(e > 0 & e < 100), 3),
  t_typical = t_typ, t_fixed = t_fix, lib_median = median(lib), lib_min = min(lib),
  rho_q05 = qs[[1]], rho_q25 = qs[[2]], rho_median = qs[[3]], rho_q75 = qs[[4]], rho_q95 = qs[[5]],
  seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs"))))
write.csv(res, file.path(out_dir, sprintf("%s_sample%d.csv", ds, s)), row.names = FALSE)
print(res, row.names = FALSE)
cat("Done.\n")
