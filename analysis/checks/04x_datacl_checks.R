# 04x_datacl_checks.R
# Phase 4b step 4 (docs/phase4b_design.md D; conditions agreed 2026-10-12):
# checks of the data-cluster mode of analysis/04_methods_sample.R before the
# grid runs. Exits 1 on any failure (scripts/run_steps.sh then stops).
#   MODE=regress      CLUSTERS=atlas rerun of seed 1, c6_f0.10, sample 37
#                     (written under results/checks/04b_datacl/regress/) vs
#                     the stored Phase 4 result: rds byte-identical (md5);
#                     CSV identical except `seconds` (timing) and
#                     `soupx_auto_same_as_previous` (NA when no earlier file).
#   MODE=repro        data clusters of seed 1 f0 samples 29 and 37
#                     (data/intermediate/04b_datacl/) vs check 04t: cluster
#                     count, smallest / largest cluster, ARI all / clean
#                     (as written by write.csv, 15 significant digits) and the
#                     cluster x atlas label table, all exactly equal.
#   MODE=determinism  two data-mode reruns of seed 1, c6_f0.10, sample 37
#                     (results/checks/04b_datacl/det1, det2): rds
#                     byte-identical; CSV identical except seconds / cluster_s.
# Writes results/checks/04b_datacl/<MODE>.txt.

source("analysis/sim_helpers.R")
check_root()
mode <- Sys.getenv("MODE")
od <- "results/checks/04b_datacl"
dir.create(od, recursive = TRUE, showWarnings = FALSE)
lines <- character()
fail <- FALSE
say <- function(ok, ...) {
  l <- paste0(if (ok) "PASS  " else "FAIL  ", ...)
  lines <<- c(lines, l); cat(l, "\n")
  if (!ok) fail <<- TRUE
}
md5 <- function(f) unname(tools::md5sum(f))
csv_same <- function(a, b, drop) {
  x <- read.csv(a, colClasses = "character"); y <- read.csv(b, colClasses = "character")
  x <- x[setdiff(names(x), drop)]; y <- y[setdiff(names(y), drop)]
  identical(x, y)
}
unit <- "seed1/c6_f0.10/sample37"

if (mode == "regress") {
  ref_rds <- file.path("data/intermediate/04_methods", paste0(unit, ".rds"))
  new_rds <- file.path(od, "regress/rds", paste0(unit, ".rds"))
  say(md5(ref_rds) == md5(new_rds), "atlas rds byte-identical: ", ref_rds, " vs ", new_rds, " (", md5(new_rds), ")")
  ref_csv <- file.path("results/04_methods", paste0(unit, ".csv"))
  new_csv <- file.path(od, "regress/csv", paste0(unit, ".csv"))
  say(csv_same(ref_csv, new_csv, c("seconds", "soupx_auto_same_as_previous")),
      "atlas CSV identical except seconds / soupx_auto_same_as_previous")
} else if (mode == "repro") {
  for (s in c(29, 37)) {
    ref <- read.csv(sprintf("results/checks/04t_cluster_feasibility/seed1_f0_sample%d.csv", s), colClasses = "character")
    ref_tab <- read.csv(sprintf("results/checks/04t_cluster_feasibility/seed1_f0_sample%d_clusters.csv", s),
                        row.names = 1, check.names = FALSE)
    x <- readRDS(sprintf("data/intermediate/04b_datacl/seed1/f0/sample%d.rds", s))$clusters
    base <- readRDS(base_file(s))$cell_meta
    labels <- ifelse(is.na(base$celltype), "unlabelled", base$celltype)
    tab <- as.data.frame.matrix(table(cluster = x$labels, atlas = labels))
    tab <- tab[rownames(ref_tab), colnames(ref_tab)]
    say(as.character(x$n) == ref$clusters, sprintf("sample %d clusters %d (04t %s)", s, x$n, ref$clusters))
    say(as.character(min(x$sizes)) == ref$smallest_cluster && as.character(max(x$sizes)) == ref$largest_cluster,
        sprintf("sample %d smallest / largest cluster %d / %d (04t %s / %s)", s, min(x$sizes), max(x$sizes),
                ref$smallest_cluster, ref$largest_cluster))
    say(as.character(x$ari_all) == ref$ari_all, sprintf("sample %d ARI all %s (04t %s)", s, as.character(x$ari_all), ref$ari_all))
    say(as.character(x$ari_clean) == ref$ari_clean,
        sprintf("sample %d ARI clean %s (04t %s)", s, as.character(x$ari_clean), ref$ari_clean))
    say(as.character(x$rng) == ref$rng_seed && x$seurat == ref$seurat,
        sprintf("sample %d rng %d, Seurat %s (04t %s, %s)", s, x$rng, x$seurat, ref$rng_seed, ref$seurat))
    say(nrow(tab) == nrow(ref_tab) && isTRUE(all(as.matrix(tab) == as.matrix(ref_tab))),
        sprintf("sample %d cluster x atlas table identical (%d x %d)", s, nrow(ref_tab), ncol(ref_tab)))
  }
} else if (mode == "determinism") {
  a <- file.path(od, "det1/rds", paste0(unit, ".rds")); b <- file.path(od, "det2/rds", paste0(unit, ".rds"))
  say(md5(a) == md5(b), "data-mode rds byte-identical across two runs (", md5(a), ")")
  say(identical(readRDS(a)$clusters$labels, readRDS(b)$clusters$labels), "cluster labels identical")
  say(csv_same(file.path(od, "det1/csv", paste0(unit, ".csv")), file.path(od, "det2/csv", paste0(unit, ".csv")),
               c("seconds", "cluster_s")), "data-mode CSV identical except seconds / cluster_s")
} else stop("Set MODE=regress, repro or determinism.")

save_atomic(c(format(Sys.time(), "%Y-%m-%d %H:%M:%S UTC", tz = "UTC"), lines), file.path(od, paste0(mode, ".txt")), writeLines)
if (fail) { message("04x ", mode, ": FAILED"); quit(status = 1) }
cat("04x", mode, ": all PASS\n")
