# Post hoc, descriptive (no statement): M2 class B false calls split by
# direction (up / down in group B), per correction x mm scenario x seed,
# anchor set and scenario-truth set. Read-only for the project: sources the
# unchanged analysis/04_methods_de.R with RES_DIR in /scratch, then reads
# its in-memory called_store / de_cache. Stops unless the recomputed
# B_FP / B_FP_noHb equal the stored step-8 scores (anchor: mm_anchor; truth:
# mm_truth) for every row. One process per seed (~8.5 min, 2026-10-17);
# combined output results/04b_de/posthoc/m2_direction.csv (docs/decision_log.md,
# 2026-10-17). OUTD = a scratch folder mounted writable; project :ro:
#   docker run --rm --memory=10g --memory-swap=10g --user "$(id -u):$(id -g)" \
#     -e HOME=/tmp -e SEED=1 -e OUTD=/scratch/m2 -v "$PWD":/home/rstudio/project:ro \
#     -v <scratch>:/scratch -w /home/rstudio/project ambient-r:0.4 \
#     Rscript analysis/checks/04zk_m2_direction_posthoc.R
if (!file.exists(".project-root")) stop("Run this script from the project root.")
SEED <- as.integer(Sys.getenv("SEED"))
OUTD <- Sys.getenv("OUTD")
Sys.setenv(RES_DIR = file.path(OUTD, sprintf("de_seed%d", SEED)), CLASSES = "anchor",
           SCENARIOS = "f0,mm_w0.00_c6_f0.10,mm_w0.25_c6_f0.10,mm_w0.75_c6_f0.10,mm_w1.00_c6_f0.10,mm_w0.25_c6_f0.05,mm_w0.75_c6_f0.05",
           METHODS = "none,osca_filter,osca_control,osca_subtract,soupx_auto,soupx_hb,decontx")
source("analysis/04_methods_de.R")
MMS <- setdiff(scenarios, "f0")
rows <- list()
for (set in c("anchor", "truth")) {
  stored <- read.csv(sprintf("results/04b_de/mm_%s/seed%d/scores_by_type.csv", set, SEED), stringsAsFactors = FALSE)
  for (sc in scenarios) for (m in methods) for (ct in SIM$tested) {
    called <- called_store[[paste(sc, m, ct)]]
    if (is.null(called)) next                                     # failed method x scenario
    cl <- if (set == "anchor" || sc == "f0") plan$classes[[ct]] else
      scenario_truth_classes(plan, sh, SIM$scenarios$w_cell[scenario_index(sc)])[[ct]]$cl
    tab <- de_cache[[paste(sc, if (m %in% POST_DE) "none" else m, ct)]]$table
    b <- called & cl$class == "B" & !cl$hb
    up <- tab$logFC > 0
    st <- stored[stored$scenario == sc & stored$method == m & stored$celltype == ct, ]
    if (nrow(st) != 1 || st$B_FP_noHb != sum(b) || st$B_FP != sum(called & cl$class == "B"))
      stop(sprintf("Mismatch with stored %s scores: seed %d %s %s %s (stored %s, recomputed %d)", set, SEED, sc, m, ct,
                   paste(st$B_FP_noHb, collapse = "/"), sum(b)))
    rows[[length(rows) + 1]] <- data.frame(set = set, seed = SEED, scenario = sc, method = m, celltype = ct,
      B_FP_noHb = sum(b), up_in_B = sum(b & up), down_in_B = sum(b & !up),
      median_logFC = if (any(b)) median(tab$logFC[b]) else NA_real_, stringsAsFactors = FALSE)
  }
}
out <- do.call(rbind, rows)
write.csv(out, file.path(OUTD, sprintf("m2_direction_seed%d.csv", SEED)), row.names = FALSE)
cat(sprintf("Seed %d: %d rows; recomputed class B counts equal the stored anchor and truth scores in every row.\n", SEED, nrow(out)))
