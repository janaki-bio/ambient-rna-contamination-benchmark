# 04ze_mm_fastcar_profile_identity.R
# Phase 4b step 7 summary, prediction 1 (docs/decision_log.md, 2026-10-15, recorded
# before 7c + 7d): FastCAR's gene set is identical to the anchor unit by
# unit. 04zd compares the CSV columns (cutoff, outcome, genes_corrected, ...);
# this check compares the gene SET and the per-gene background itself: the
# stored `profile` (= amb[amb > 0], names = genes) of each mm unit's rds vs
# the anchor unit's rds (same variant, seed, sample; anchor c6_f0.10 for
# w0.00 / w0.25 / w0.75 / w1.00, c6_f0.05 for w0.25_f0.05 / w0.75_f0.05).
# Read-only; writes only results/checks/04ze_mm_fastcar_profile/.
#
# Run from the project root (light: 1,008 small rds reads, one process):
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/checks/04ze_mm_fastcar_profile_identity.R
# Exit 1 if any unit is missing or any profile differs (names or values).

if (!file.exists("analysis/sim_helpers.R")) stop("Run this script from the project root")
root <- "data/intermediate/04b_fastcar"
out_dir <- "results/checks/04ze_mm_fastcar_profile"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
files <- list.files(root, pattern = "^sample[0-9]+\\.rds$", recursive = TRUE)
files <- files[grepl("/mm_w", files)]
rows <- lapply(files, function(f) {
  p <- strsplit(f, "/")[[1]]            # variant, seed<k>, scenario, sample<N>.rds
  anc_sc <- paste0("c6_", sub("^.*_c6_", "", p[3]))
  af <- file.path(root, p[1], p[2], anc_sc, p[4])
  x <- readRDS(file.path(root, f))
  a <- if (file.exists(af)) readRDS(af) else NULL
  data.frame(variant = p[1], seed = sub("seed", "", p[2]), scenario = p[3], sample = sub("sample|\\.rds", "", p[4]),
             anchor_present = !is.null(a), outcome = x$outcome, anchor_outcome = if (is.null(a)) NA else a$outcome,
             n_genes = length(x$profile), anchor_n_genes = if (is.null(a)) NA else length(a$profile),
             same_gene_set = !is.null(a) && setequal(names(x$profile), names(a$profile)),
             identical_profile = !is.null(a) && identical(x$profile, a$profile),
             stringsAsFactors = FALSE)
})
res <- do.call(rbind, rows)
write.csv(res, file.path(out_dir, "profile_identity.csv"), row.names = FALSE)
cat(sprintf("mm FastCAR units: %d (expected 504)\n", nrow(res)))
for (v in unique(res$variant)) {
  r <- res[res$variant == v, ]
  cat(sprintf("%s: %d units; anchor present %d; same gene set %d; profile identical() %d; outcomes %s\n",
              v, nrow(r), sum(r$anchor_present), sum(r$same_gene_set), sum(r$identical_profile),
              paste(names(table(r$outcome)), table(r$outcome), sep = " x ", collapse = ", ")))
}
bad <- res[!(res$anchor_present & res$same_gene_set & res$identical_profile), ]
if (nrow(res) != 504 || nrow(bad)) {
  print(bad)
  cat("FAIL\n"); quit(status = 1)
}
cat("ALL 504 IDENTICAL TO THE ANCHOR (gene set and per-gene background)\n")
