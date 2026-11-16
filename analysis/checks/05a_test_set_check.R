# 05a_test_set_check.R
# Phase 5 feasibility checks 3 and 4 (docs/phase5_design.md, DRAFT;
# 2026-10-23; read-only, profiles only: no counts are generated).
#
# 3a. Splits: which of the 36 batch-balanced splits are used (the seeded
#     permutation 04_sim_plan.R / 04_null.R use: positions 1-5 = seeds 1-5,
#     positions 1-10 = the null / eq_null / eqcp_null splits) and which are
#     unused; proposed seeds 6-10 = permutation positions 11-15, group B
#     side balanced as in Phase 4 (6-sample side in 3 of 5 seeds).
# 3b. Lysed-type candidates for unseen family (a): per atlas cell type
#     (excluding the 4 tested types, erythroid 1-3, doublets, stripped
#     nuclei, NA) the cells per sample in the 11 base samples; the pooled
#     profile e_X (sum of the type's cell counts over the 11 samples,
#     normalised, as shared.rds e for erythroid; the same code must
#     reproduce e exactly, else stop); distinctiveness = share of e_X in
#     genes with e_X >= 10 x the pooled profile of all other cells; JSD to
#     e; Hb share; class-B-type load (share of e_X in genes with e_X / p_T
#     >= 10 for each tested type).
# 3c. Exposure JSD (bits; cell-added vs empty-added soup composition, as
#     04s) per sample j for: the threshold tau_j = JSD(q_cell(w 0.25), q_j)
#     (4b erythroid mismatch, the 0.25 level); 4b-type mismatch at other
#     w_cell; family (a) with the proposed lysed type X (A1: empties get
#     0.5 s_j + 0.5 e_X, cells (1 - w) s_j + w e_X; A2 (alternative):
#     empties keep q_j (erythroid), cells get (1 - lambda) q_j + lambda
#     (0.5 s_j + 0.5 e_X)); family (b) cross-sample (empties keep q_j;
#     cells get (1 - lambda) q_j + lambda q_pi(j), q_pi = 0.5 s_pi + 0.5 e,
#     over every partner pi from a different pool; b_far = the proposed rule,
#     pi(j) = the different-pool sample whose normalised peak-window soup is
#     farthest from s_j by JSD). Positive = JSD >= tau_j.
# 4.  Expected test size for the proposed Tier 1 scenario list and the
#     Wilson 95% CI at sensitivity 0.80 (and at specificity 0.90) for the
#     resulting n, also at n = 11 (one unit per physical sample).
# Output: results/checks/05a_test_set/{splits.csv, lysed_candidates.csv,
#   exposure.csv, exposure_summary.csv, test_size.csv, summary.txt}.
#
#   docker run --rm --name ambient-05a --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/checks/05a_test_set_check.R

source("analysis/sim_helpers.R")
check_root()
suppressPackageStartupMessages(library(Matrix))
options(width = 200)
od <- "results/checks/05a_test_set"
dir.create(od, recursive = TRUE, showWarnings = FALSE)
txt <- character()
say <- function(...) { x <- paste0(...); txt <<- c(txt, x); cat(x, "\n") }
show <- function(df) { o <- capture.output(print(df, row.names = FALSE)); txt <<- c(txt, o); cat(o, sep = "\n") }
sh <- readRDS(shared_file())
G <- nrow(sh$genes)

# ---- 3a. Splits --------------------------------------------------------------------
set.seed(SIM$base_seed)
split_order <- sample(length(sh$splits))
for (k in 1:5) if (readRDS(plan_file(k))$split_index != split_order[k]) stop("Seed ", k, " split differs from the permutation")
sp <- data.frame(position = seq_along(split_order), split_index = split_order,
                 side = vapply(split_order, function(i) paste(sort(sh$splits[[i]]), collapse = ","), ""),
                 used_by = ifelse(seq_along(split_order) <= 5, "seeds 1-5 and null splits 1-5",
                                  ifelse(seq_along(split_order) <= 10, "null splits 6-10 (null, eq_null, eqcp_null)", "unused")))
sp$proposed <- ifelse(sp$position %in% 11:15, paste0("seed ", sp$position - 5), "")
write.csv(sp, file.path(od, "splits.csv"), row.names = FALSE)
say("## 3a. Splits (permutation of the 36 batch-balanced splits, set.seed(", SIM$base_seed, "))")
say("Used: positions 1-10; unused: ", sum(sp$used_by == "unused"), " (positions 11-36). Proposed seeds 6-10 = positions 11-15:")
show(sp[sp$position %in% 11:15, c("position", "split_index", "side", "proposed")])
pool_of <- setNames(sh$meta$pool, sh$meta$sample)
for (i in 11:15) {
  y <- sh$splits[[split_order[i]]]; o <- setdiff(SIM$samples, y)
  say(sprintf("  position %d: side %s | other %s | pool 24 (33-35) on side: %d", i,
              paste(sort(y), collapse = ","), paste(sort(o), collapse = ","), sum(c(33, 34, 35) %in% y)))
}

# ---- 3b. Lysed-type candidates ------------------------------------------------------
excl <- c(SIM$tested, SIM$ery, "Doublet", "Stripped", "unlabelled")
per_type <- list(); ncell <- list(); ery_chk <- numeric(G)
for (s in SIM$samples) {
  b <- readRDS(base_file(s))
  ct <- ifelse(is.na(b$cell_meta$celltype), "unlabelled", b$cell_meta$celltype)
  ncell[[as.character(s)]] <- table(ct)
  for (x in unique(ct)) {
    v <- as.vector(b$cells %*% as.numeric(ct == x))
    per_type[[x]] <- if (is.null(per_type[[x]])) v else per_type[[x]] + v
  }
  rm(b); invisible(gc())
}
ery_sum <- Reduce(`+`, per_type[SIM$ery])
if (max(abs(ery_sum / sum(ery_sum) - sh$e)) > 1e-12) stop("Pooled erythroid profile does not reproduce shared.rds e")
all_types <- sort(names(per_type))
n_tab <- sapply(SIM$samples, function(s) { x <- ncell[[as.character(s)]]; v <- as.integer(x[all_types]); v[is.na(v)] <- 0L; v })
dimnames(n_tab) <- list(all_types, SIM$samples)
total <- Reduce(`+`, per_type)
jsd <- function(p, q) { m <- (p + q) / 2; kl <- function(a, b) { i <- a > 0; sum(a[i] * log2(a[i] / b[i])) }; 0.5 * kl(p, m) + 0.5 * kl(q, m) }
hb <- grepl("^Hb[ab]-", sh$genes$symbol)
cand <- setdiff(all_types, excl)
cand <- cand[!grepl("Doublet|Stripped", cand)]
lc <- do.call(rbind, lapply(cand, function(x) {
  ex <- per_type[[x]] / sum(per_type[[x]])
  rest <- (total - per_type[[x]]); rest <- rest / sum(rest)
  spec <- ex >= 10 * rest & ex > 0
  top <- order(-(ex * spec))[1:5]
  bload <- vapply(SIM$tested, function(ct) { pT <- sh$types[[ct]]$p_T; sum(ex[pT > 0 & ex / pT >= SIM$r_B]) }, 0)
  data.frame(type = x, min_cells = min(n_tab[x, ]), median_cells = median(n_tab[x, ]), samples_ge20 = sum(n_tab[x, ] >= 20),
             total_umis = sum(per_type[[x]]), specific_share = sum(ex[spec]), n_specific_genes = sum(spec & ex >= 1e-4),
             top_specific = paste(sh$genes$symbol[top], collapse = " "), jsd_to_ery = jsd(ex, sh$e),
             hb_share = sum(ex[hb]), classB_load_min = min(bload), classB_load_max = max(bload))
}))
lc <- lc[order(-(lc$samples_ge20 == 11), -lc$specific_share), ]
write.csv(lc, file.path(od, "lysed_candidates.csv"), row.names = FALSE)
write.csv(data.frame(type = all_types, n_tab, check.names = FALSE), file.path(od, "cells_per_type_sample.csv"), row.names = FALSE)
say(""); say("## 3b. Lysed-type candidates (present with >= 20 cells in all 11 samples first; by specific share)")
show(head(lc, 15))

# Proposed X: present with >= 20 cells in all 11 samples, highest specific share.
ok <- lc[lc$samples_ge20 == 11, ]
X <- ok$type[1]
say("Proposed lysed type for family (a): ", X)
eX <- per_type[[X]] / sum(per_type[[X]])

# ---- 3c. Exposure JSD ------------------------------------------------------------------
sn <- function(s) { sp <- sh$soup_peak[[as.character(s)]]; sp / sum(sp) }
q_j <- function(s, w = SIM$w, lys = sh$e) (1 - w) * sn(s) + w * lys
ex_rows <- list()
add <- function(...) ex_rows[[length(ex_rows) + 1]] <<- data.frame(...)
W <- c(0, 0.10, 0.15, 0.25, 0.35, 0.40, 0.60, 0.65, 0.75, 0.85, 0.90, 1)
LAM <- c(0.25, 0.5, 0.75, 1)
tau <- setNames(vapply(SIM$samples, function(s) jsd(q_j(s, 0.25), q_j(s)), 0), SIM$samples)
for (s in SIM$samples) {
  for (w in W) {
    add(family = "4b_mismatch", level = w, sample = s, partner = NA, jsd = jsd(q_j(s, w), q_j(s)))
    add(family = "a1_lysed_X", level = w, sample = s, partner = NA, jsd = jsd(q_j(s, w, eX), q_j(s, 0.5, eX)))
  }
  for (l in LAM) {
    add(family = "a2_X_into_cells", level = l, sample = s, partner = NA, jsd = jsd((1 - l) * q_j(s) + l * q_j(s, 0.5, eX), q_j(s)))
    for (pi in SIM$samples[pool_of[as.character(SIM$samples)] != pool_of[as.character(s)]])
      add(family = "b_cross_sample", level = l, sample = s, partner = pi, jsd = jsd((1 - l) * q_j(s) + l * q_j(pi), q_j(s)))
  }
}
far <- setNames(vapply(SIM$samples, function(s) {
  cand <- SIM$samples[pool_of[as.character(SIM$samples)] != pool_of[as.character(s)]]
  cand[which.max(vapply(cand, function(pi) jsd(sn(pi), sn(s)), 0))]
}, 0), SIM$samples)
for (s in SIM$samples) for (l in LAM)
  add(family = "b_far", level = l, sample = s, partner = far[[as.character(s)]],
      jsd = jsd((1 - l) * q_j(s) + l * q_j(far[[as.character(s)]]), q_j(s)))
ex <- do.call(rbind, ex_rows)
ex$tau <- tau[as.character(ex$sample)]
ex$positive <- ex$jsd >= ex$tau
write.csv(ex, file.path(od, "exposure.csv"), row.names = FALSE)
say(""); say("## 3c. Exposure JSD (bits). Threshold tau_j = JSD at 4b w_cell 0.25, per sample:")
show(data.frame(sample = SIM$samples, pool = pool_of[as.character(SIM$samples)], tau = signif(tau, 4)))
es <- do.call(rbind, lapply(split(ex, list(ex$family, ex$level), drop = TRUE), function(d)
  data.frame(family = d$family[1], level = d$level[1], units = nrow(d), jsd_min = min(d$jsd), jsd_median = median(d$jsd),
             jsd_max = max(d$jsd), share_positive = mean(d$positive),
             share_subthreshold = mean(d$jsd > 0 & !d$positive))))
es <- es[order(es$family, es$level), ]
write.csv(es, file.path(od, "exposure_summary.csv"), row.names = FALSE)
say("Per family x level (units = samples, or sample x different-pool partner for family b):")
show(transform(es, jsd_min = signif(jsd_min, 3), jsd_median = signif(jsd_median, 3), jsd_max = signif(jsd_max, 3),
               share_positive = round(share_positive, 3), share_subthreshold = round(share_subthreshold, 3)))

# ---- 4. Expected test size and Wilson CIs ----------------------------------------------
wilson <- function(p, n, z = qnorm(0.975)) {
  ctr <- (p + z^2 / (2 * n)) / (1 + z^2 / n); hw <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(lo = ctr - hw, hi = ctr + hw)
}
# Proposed Tier 1 scenarios (group B per seed: 6 in 3 seeds, 5 in 2 -> 28 over seeds 6-10).
nB <- 28; nAll <- 55
plan_t1 <- data.frame(
  scenario = c("f0 (all samples)", "c6_f0.05 (matched, group B)", "c6_f0.10 (matched, group B)", "eq_c6_f0.05 (heterogeneous soups, both groups)",
               "mm_w0.10_c6_f0.10", "mm_w0.90_c6_f0.10", "mm_w0.10_c6_f0.05", "mm_w0.90_c6_f0.05",
               "mm_w0.40_c6_f0.10 (sub-threshold)", "mm_w0.60_c6_f0.10 (sub-threshold)",
               paste0("a1_", X, "_w0.10_c6_f0.10"), paste0("a1_", X, "_w0.90_c6_f0.10"),
               "b_far_l0.75_c6_f0.10", "b_far_l1.00_c6_f0.10"),
  role = c(rep("negative", 4), rep("positive (4b-type)", 4), rep("excluded from go/no-go", 2),
           rep("positive (family a)", 2), rep("positive (family b)", 2)),
  sample_units = c(nAll, nB, nB, nAll, rep(nB, 10)))
fam_of <- c("4b_mismatch", "4b_mismatch", "4b_mismatch", "4b_mismatch", "4b_mismatch", "4b_mismatch",
            "a1_lysed_X", "a1_lysed_X", "b_far", "b_far")
lev_of <- c(0.10, 0.90, 0.10, 0.90, 0.40, 0.60, 0.10, 0.90, 0.75, 1)
plan_t1$share_ge_tau <- c(rep(NA, 4), mapply(function(f, l) es$share_positive[es$family == f & abs(es$level - l) < 1e-9], fam_of, lev_of))
plan_t1$expected_positive_units <- round(plan_t1$sample_units * ifelse(is.na(plan_t1$share_ge_tau), 0, plan_t1$share_ge_tau))
plan_t1$expected_positive_units[plan_t1$role == "excluded from go/no-go"] <- 0
write.csv(plan_t1, file.path(od, "test_size.csv"), row.names = FALSE)
say(""); say("## 4. Proposed Tier 1 sample units (seeds 6-10) and expected positives (JSD >= tau_j)")
show(plan_t1)
n_pos <- sum(plan_t1$expected_positive_units); n_neg <- sum(plan_t1$sample_units[plan_t1$role == "negative"])
n_fa <- sum(plan_t1$expected_positive_units[plan_t1$role == "positive (family a)"])
n_fb <- sum(plan_t1$expected_positive_units[plan_t1$role == "positive (family b)"])
ci <- rbind(
  data.frame(what = "sensitivity, all positives", n = n_pos, p = 0.80, t(wilson(0.80, n_pos))),
  data.frame(what = "sensitivity, one scenario (28 units)", n = 28, p = 0.80, t(wilson(0.80, 28))),
  data.frame(what = "sensitivity, one physical sample per unit (11)", n = 11, p = 0.80, t(wilson(0.80, 11))),
  data.frame(what = "sensitivity, family a", n = n_fa, p = 0.70, t(wilson(0.70, n_fa))),
  data.frame(what = "sensitivity, family b", n = n_fb, p = 0.70, t(wilson(0.70, n_fb))),
  data.frame(what = "specificity, all negatives", n = n_neg, p = 0.90, t(wilson(0.90, n_neg))))
n_min <- min(which(vapply(1:200, function(n) wilson(0.80, n)[["lo"]] >= 0.60, TRUE)))
say(""); say("Wilson 95% CIs at the criterion values:")
show(transform(ci, lo = round(lo, 3), hi = round(hi, 3)))
say("Smallest n with Wilson lower bound >= 0.60 at observed sensitivity 0.80: ", n_min)
say("Family b partners (farthest different-pool soup): ", paste(names(far), far, sep = "->", collapse = ", "))
say("Units are not independent: the 11 physical samples recur across scenarios and seeds (see summary).")
writeLines(txt, file.path(od, "summary.txt"))
cat("Done.\n")
