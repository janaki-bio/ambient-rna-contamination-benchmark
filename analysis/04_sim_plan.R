# 04_sim_plan.R
# Phase 4, Step 4.2 (docs/phase4_design.md v4, sections 3, 6-9): the plan
# for each seed, drawn once and recorded so every scenario can be
# regenerated. Light (no count matrices); one R process for all seeds.
#
# Per seed k (RNG seed rng_seed(k, 99)):
#   - split: the 36 balanced splits are permuted once (seed SIM$base_seed);
#     seed k takes the k-th (different split per seed, without replacement);
#   - group B side, balanced across seeds (design section 3, changed
#     2026-10-03 before any method was run): group B is the 6-sample side
#     in 3 seeds and the 5-sample side in 2. Seed 1 is a 6-sample seed
#     (it was generated before that change); the 2 other 6-sample
#     seeds are drawn from seeds 2-5 with RNG seed SIM$base_seed + 7,
#     recorded in the plan. Each seed's plan stream still consumes the one
#     runif() of the earlier independent side draw (ignored), so all other
#     draws, and seed 1's whole plan, are unchanged. Pool 24 allocation
#     recorded (which group has two of 33/34/35, and whether that is
#     group B);
#   - extra soup per group B sample j: q_j = (1 - w) s_j + w e, with s_j the
#     sample's peak-window soup and e the pooled erythroid profile (w = 0.5);
#   - classes per tested type T, from the native data: q_B = mean q_j over
#     group B; r = q_B / p_T (Inf where p_T = 0);
#       A pool: expressed and r <= 1; C pool: expressed and 3 <= r < 10;
#       B: r >= 10 and mean(T library over group B) * 0.1 / 0.9 * q_B >= 10
#          (never planted); C pool genes not planted: their own null
#          subgroup "Cpool_unplanted"; all other genes: "null";
#   - planted genes per T: 100 from the A pool and min(35, pool) from the C
#     pool; |log2FC| balanced over {0.5, 1, 2}; direction crossed with it
#     (2026-10-04, before any method was run): within each |log2FC| level
#     half up and half down in B, the extra gene of an odd-sized level
#     alternating up, down, ... across levels; thinning probability
#     2^-|log2FC|;
#   - Hb genes (reporting flag): ^Hb[ab]- plus Hbq1a / Hbq1b (2026-10-04);
#   - stops unless e, every p_T and every q_j sums to 1;
#   - k_j for every scenario and group B sample: k = f / (1 - f) * median L /
#     (c * t);
#   - RNG seeds for the planting and scenario layers.
# Writes data/intermediate/04_sim/seed<k>/plan.rds and, readable, in
# results/04_sim/seed<k>/: plan.txt, planted_genes.csv, class_sizes.csv,
# k.csv. Needs data/intermediate/04_base/shared.rds (04_sim_prepare.R).
#
# SEEDS (optional, e.g. "2,3,4,5") limits which seeds are (re)planned;
# PLAN_OUT_ROOT (optional) writes plan.rds under that root instead of
# data/intermediate/04_sim (used to verify a re-plan reproduces a stored
# plan), and skips the results files.
#
# Run from the project root:
#   docker run --rm --name ambient-sim --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.2 Rscript analysis/04_sim_plan.R

source("analysis/sim_helpers.R")
check_root()
if (!file.exists(shared_file())) stop("Missing ", shared_file(), "; run 04_sim_prepare.R first.")
sh <- readRDS(shared_file())
G <- nrow(sh$genes)
hb <- grepl("^Hb[ab]-", sh$genes$symbol) | grepl("^Hbq1[ab]$", sh$genes$symbol)
sums_to_1 <- function(x) abs(sum(x) - 1) < 1e-9
stopifnot(sums_to_1(sh$e), all(vapply(sh$types, function(ty) sums_to_1(ty$p_T), TRUE)))

set.seed(SIM$base_seed)
split_order <- sample(length(sh$splits))
# Balanced group B side: seed 1 plus 2 of seeds 2-5 put group B on the
# 6-sample side; the other 2 on the 5-sample side.
side_rng_seed <- SIM$base_seed + 7L
set.seed(side_rng_seed)
six_seeds <- sort(c(1L, sample(2:SIM$n_seeds, 2)))
seeds_to_plan <- if (nzchar(Sys.getenv("SEEDS"))) as.integer(strsplit(Sys.getenv("SEEDS"), ",")[[1]]) else seq_len(SIM$n_seeds)
out_root <- Sys.getenv("PLAN_OUT_ROOT")

for (seed in seeds_to_plan) {
  set.seed(rng_seed(seed, 99))
  side_y <- sh$splits[[split_order[seed]]]            # one side of the split
  invisible(runif(1))                                 # former independent side draw (ignored)
  side_6 <- if (length(side_y) == 6) side_y else setdiff(SIM$samples, side_y)
  group_B <- if (seed %in% six_seeds) side_6 else setdiff(SIM$samples, side_6)
  group_A <- setdiff(SIM$samples, group_B)
  pool24 <- sh$meta$sample[sh$meta$pool == 24]
  pool24_in_B <- sum(pool24 %in% group_B)

  q_j <- lapply(as.character(group_B), function(s) {
    sp <- sh$soup_peak[[s]]
    (1 - SIM$w) * sp / sum(sp) + SIM$w * sh$e
  })
  names(q_j) <- group_B
  stopifnot(all(vapply(q_j, sums_to_1, TRUE)))
  q_B <- Reduce(`+`, q_j) / length(q_j)

  classes <- list()
  planted <- list()
  for (ct in SIM$tested) {
    ty <- sh$types[[ct]]
    r <- ifelse(ty$p_T > 0, q_B / ty$p_T, Inf)
    added_ref <- mean(ty$lib[as.character(group_B)]) * SIM$B_ref_f / (1 - SIM$B_ref_f) * q_B
    A_pool <- which(ty$expressed & r <= SIM$r_A_max)
    C_pool <- which(ty$expressed & r >= SIM$r_C[1] & r < SIM$r_C[2])
    B_genes <- which(r >= SIM$r_B & added_ref >= SIM$B_min_added)
    pick <- function(pool, k) if (length(pool) <= k) pool else sample(pool, k)
    pa <- pick(A_pool, SIM$n_A)
    pc <- pick(C_pool, SIM$n_C)
    draw <- function(idx, cls) {
      if (!length(idx)) return(NULL)
      lfc <- sample(rep_len(SIM$lfc, length(idx)))
      # Direction crossed with |log2FC|: half up / half down within each
      # level; an odd level's extra gene alternates up, down, ...
      dir <- character(length(idx))
      extra <- "up"
      for (l in SIM$lfc) {
        w <- which(lfc == l)
        if (!length(w)) next
        d <- rep(c("up", "down"), each = length(w) %/% 2)
        if (length(w) %% 2) {
          d <- c(d, extra)
          extra <- if (extra == "up") "down" else "up"
        }
        dir[w] <- sample(d)
      }
      data.frame(celltype = ct, gene_index = idx, ensembl = sh$genes$ensembl[idx],
                 symbol = sh$genes$symbol[idx], class = cls, direction = dir, abs_log2fc = lfc,
                 p_thin = 2^-lfc, r = r[idx], stringsAsFactors = FALSE)
    }
    planted[[ct]] <- rbind(draw(pa, "A"), draw(pc, "C"))
    cls <- rep("null", G)
    cls[B_genes] <- "B"
    cls[setdiff(C_pool, pc)] <- "Cpool_unplanted"
    cls[pa] <- "A"
    cls[pc] <- "C"
    classes[[ct]] <- data.frame(gene_index = seq_len(G), class = cls, r = r, expressed = ty$expressed,
                                hb = hb, stringsAsFactors = FALSE)
    if (any(B_genes %in% c(pa, pc))) stop("A class B gene was planted (", ct, ")")
    bal <- with(planted[[ct]], table(paste(class, abs_log2fc), factor(direction, c("up", "down"))))
    if (any(abs(bal[, "up"] - bal[, "down"]) > 1)) stop("Direction not balanced within |log2FC| (", ct, ")")
  }

  sc <- primary_scenarios()
  sc <- sc[sc$f > 0, ]                       # k only for the Phase 4 grid (Phase 4b rows: own rules)
  k_tab <- do.call(rbind, lapply(seq_len(nrow(sc)), function(i) {
    data.frame(scenario = sc$name[i], c = sc$c[i], f = sc$f[i], sample = group_B,
               t = sh$t[as.character(group_B)], med_L = sh$med_L[as.character(group_B)],
               k = k_for(sc$f[i], sc$c[i], sh$med_L[as.character(group_B)], sh$t[as.character(group_B)]),
               rng_seed = scenario_rng_seed(seed, sc$name[i], group_B))
  }))

  plan <- list(seed = seed, plan_rng_seed = rng_seed(seed, 99), split_index = split_order[seed],
               side_rng_seed = side_rng_seed, six_sample_B_seeds = six_seeds,
               group_A = group_A, group_B = group_B, pool24_in_B = pool24_in_B,
               pool24_two_in = if (pool24_in_B == 2) "B" else "A",
               q_j = q_j, classes = classes, planted = do.call(rbind, planted), k = k_tab,
               planting_rng_seeds = setNames(rng_seed(seed, 0, SIM$samples), SIM$samples))
  pf <- if (nzchar(out_root)) file.path(out_root, sprintf("seed%d", seed), "plan.rds") else plan_file(seed)
  dir.create(dirname(pf), recursive = TRUE, showWarnings = FALSE)
  saveRDS(plan, pf)
  if (nzchar(out_root)) { cat(sprintf("Seed %d plan written to %s\n", seed, pf)); next }

  out <- file.path(SIM$res_dir, sprintf("seed%d", seed))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write.csv(plan$planted, file.path(out, "planted_genes.csv"), row.names = FALSE)
  write.csv(k_tab, file.path(out, "k.csv"), row.names = FALSE)
  cs <- do.call(rbind, lapply(SIM$tested, function(ct) {
    x <- classes[[ct]]
    data.frame(celltype = ct, A = sum(x$class == "A"), C = sum(x$class == "C"), B = sum(x$class == "B"),
               Cpool_unplanted = sum(x$class == "Cpool_unplanted"), null = sum(x$class == "null"),
               B_hb = sum(x$class == "B" & x$hb), B_expressed = sum(x$class == "B" & x$expressed),
               A_pool = sum(x$expressed & x$r <= SIM$r_A_max),
               C_pool = sum(x$expressed & x$r >= SIM$r_C[1] & x$r < SIM$r_C[2]))
  }))
  write.csv(cs, file.path(out, "class_sizes.csv"), row.names = FALSE)
  txt <- c(sprintf("# Plan, seed %d (plan RNG seed %d; split %d of 36)", seed, plan$plan_rng_seed, plan$split_index),
           paste("Group A:", paste(group_A, collapse = ", ")),
           paste("Group B:", paste(group_B, collapse = ", ")),
           sprintf("Group B side: %d-sample side (balanced: seeds %s have B on the 6-sample side; RNG seed %d)",
                   length(group_B), paste(six_seeds, collapse = ", "), side_rng_seed),
           sprintf("Pool 24 (33, 34, 35): %d in group B; two of them in group %s", pool24_in_B, plan$pool24_two_in),
           "", "Class sizes per tested type:", capture.output(print(cs, row.names = FALSE)),
           "", "k per scenario and group B sample:",
           capture.output(print(transform(k_tab, k = round(k, 2)), row.names = FALSE)),
           "", paste("Planting RNG seeds:", paste(names(plan$planting_rng_seeds), plan$planting_rng_seeds,
                                                sep = "=", collapse = ", ")))
  writeLines(txt, file.path(out, "plan.txt"))
  cat(txt, sep = "\n")
  cat("\n")
}
cat("Done.\n")
