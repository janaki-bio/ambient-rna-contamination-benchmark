# 04_sens_sets.R
# Phase 4, Step 4.6: sample subsets for the sensitivity sets "one sample per
# pool" and "without pool 24" (docs/phase4_design.md section 4, deviations
# decided 2026-10-06). Light; one R process, plans and the shared file only.
#
# Both sets are built from each primary seed's split (plans, planted genes
# and per-sample method results unchanged; DE only):
#   no_pool24:    drop 33, 34, 35. Seeds 1 and 3 are 4 vs 4, the others
#                 5 vs 3 or 3 vs 5 (recorded deviation).
#   one_per_pool: keep one pool 24 and one pool 19 sample. The rule fixes
#                 the side: the pool 24 sample from the side opposite sample
#                 16 (E8.0 1 : 1), the pool 19 sample from the side opposite
#                 sample 28 (E8.25 1 : 1). That side holds two pool 24
#                 samples; RNG seed rng_seed(seed, 70) picks one of them
#                 (layer 70 is used nowhere else). The pool 19 sample is
#                 forced (one per side).
#   stage_group:  all 11 samples; only the formula changes (~ stage + group,
#                 7 residual df; added 2026-10-10, Step 4.6 addendum,
#                 model-change check). Recorded here for the same balance /
#                 rank checks; its class side check must show no change.
# Every subset is checked: stage and batch balanced (groups differ by at most
# one sample within each), ~ stage + group full rank with >= 4 residual df.
# Side check (design section 4): the seed's classes are kept; class B and
# the A / C pools are recomputed with q_B and libraries over the subset's
# group B samples (04_sim_plan.R rule) and the changes are counted.
# Outputs: results/04_sens/sets.csv (one row per set x seed, SAMPLES string
# for 04_methods_de.R), class_check.csv, sets.txt.
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.3 Rscript analysis/04_sens_sets.R

source("analysis/sim_helpers.R")
check_root()
out_dir <- "results/04_sens"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
sh <- readRDS(shared_file())
meta <- sh$meta
pool_of <- function(p) meta$sample[meta$pool == p]
pool24 <- pool_of(24); pool19 <- pool_of(19)

balanced <- function(keep, B, key) {
  v <- meta[[key]][match(keep, meta$sample)]
  inB <- keep %in% B
  all(vapply(unique(v), function(x) abs(sum(v == x & inB) - sum(v == x & !inB)) <= 1, TRUE))
}

rows <- list(); cls_rows <- list()
for (seed in seq_len(SIM$n_seeds)) {
  plan <- readRDS(plan_file(seed))
  B <- plan$group_B
  side <- function(s) if (s %in% B) B else plan$group_A
  opp <- function(s) setdiff(SIM$samples, side(s))
  eligible24 <- intersect(pool24, opp(16))
  if (length(eligible24) != 2) stop("Seed ", seed, ": expected two pool 24 samples opposite sample 16")
  set.seed(rng_seed(seed, 70))
  keep24 <- eligible24[sample.int(2, 1)]
  keep19 <- intersect(pool19, opp(28))
  if (length(keep19) != 1) stop("Seed ", seed, ": expected one pool 19 sample opposite sample 28")
  sets <- list(no_pool24 = setdiff(SIM$samples, pool24),
               one_per_pool = setdiff(SIM$samples, c(setdiff(pool24, keep24), setdiff(pool19, keep19))),
               stage_group = SIM$samples)
  for (nm in names(sets)) {
    keep <- sets[[nm]]
    cd <- data.frame(stage = factor(meta$stage[match(keep, meta$sample)]), group = factor(keep %in% B))
    X <- model.matrix(~ stage + group, cd)
    rk <- qr(X)$rank
    rows[[length(rows) + 1]] <- data.frame(
      set = nm, seed = seed, samples = paste(keep, collapse = ","),
      group_B = paste(intersect(B, keep), collapse = ","), group_A = paste(intersect(plan$group_A, keep), collapse = ","),
      n_B = sum(keep %in% B), n_A = sum(!(keep %in% B)),
      pool24_kept = if (nm == "one_per_pool") keep24 else NA, pool24_eligible = if (nm == "one_per_pool") paste(eligible24, collapse = ",") else "",
      pool24_kept_group = if (nm == "one_per_pool") (if (keep24 %in% B) "B" else "A") else "",
      pool19_kept = if (nm == "one_per_pool") keep19 else NA,
      rng_seed = if (nm == "one_per_pool") rng_seed(seed, 70) else NA,
      stage_balanced = balanced(keep, B, "stage"), batch_balanced = balanced(keep, B, "seq_batch"),
      rank_ok = rk == ncol(X), resid_df = nrow(X) - rk, stringsAsFactors = FALSE)
    r <- rows[[length(rows)]]
    if (!r$stage_balanced || !r$batch_balanced || !r$rank_ok || r$resid_df < 4)
      stop("Seed ", seed, ", ", nm, ": subset fails the balance / rank rules")

    # Class side check (04_sim_plan.R rule, subset's group B).
    Bs <- intersect(B, keep)
    q_B <- Reduce(`+`, lapply(as.character(Bs), function(s) {
      sp <- sh$soup_peak[[s]]; (1 - SIM$w) * sp / sum(sp) + SIM$w * sh$e })) / length(Bs)
    for (ct in SIM$tested) {
      ty <- sh$types[[ct]]
      rr <- ifelse(ty$p_T > 0, q_B / ty$p_T, Inf)
      added_ref <- mean(ty$lib[as.character(Bs)]) * SIM$B_ref_f / (1 - SIM$B_ref_f) * q_B
      B_new <- which(rr >= SIM$r_B & added_ref >= SIM$B_min_added)
      cl <- plan$classes[[ct]]
      pl <- plan$planted[plan$planted$celltype == ct, ]
      B_old <- which(cl$class == "B")
      B_new_np <- setdiff(B_new, pl$gene_index)
      pA <- pl$gene_index[pl$class == "A"]; pC <- pl$gene_index[pl$class == "C"]
      cls_rows[[length(cls_rows) + 1]] <- data.frame(
        set = nm, seed = seed, celltype = ct, n_B_seed = length(B_old), n_B_subset = length(B_new_np),
        B_lost = length(setdiff(B_old, B_new_np)), B_gained = length(setdiff(B_new_np, B_old)),
        B_gained_planted = length(intersect(B_new, pl$gene_index)),
        A_planted_r_above_1 = sum(rr[pA] > SIM$r_A_max),
        C_planted_outside_3_10 = sum(rr[pC] < SIM$r_C[1] | rr[pC] >= SIM$r_C[2]), stringsAsFactors = FALSE)
    }
  }
}
sets <- do.call(rbind, rows)
cc <- do.call(rbind, cls_rows)
write.csv(sets, file.path(out_dir, "sets.csv"), row.names = FALSE)
write.csv(cc, file.path(out_dir, "class_check.csv"), row.names = FALSE)
ccs <- aggregate(cbind(n_B_seed, n_B_subset, B_lost, B_gained, B_gained_planted, A_planted_r_above_1,
                       C_planted_outside_3_10) ~ set + seed, cc, sum)
pr <- function(x) capture.output(print(x, row.names = FALSE))
txt <- c(sprintf("# Sensitivity-set subsets (%s UTC)", format(Sys.time(), tz = "UTC")),
         "## Subsets (all stage- and batch-balanced, ~ stage + group full rank)",
         pr(sets[, c("set", "seed", "group_B", "group_A", "n_B", "n_A", "pool24_kept", "pool24_eligible",
                     "pool24_kept_group", "pool19_kept", "rng_seed", "resid_df")]), "",
         "## Class side check: classes recomputed from the subset's group B (totals over the 4 tested types; scoring keeps the seed's classes)",
         pr(ccs), "", "Done.")
writeLines(txt, file.path(out_dir, "sets.txt"))
cat(txt, sep = "\n")
