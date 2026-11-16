# 05c_candidates.R
# Phase 5 step 3, checkpoint 3c: candidate scores C1-C4 at the sample and
# comparison level (decisions and implementation logged before computing:
# docs/decision_log.md, 2026-10-24, "Checkpoint 3b accepted; 3c decisions").
# Development data only; Tal1 not read; S4 and S5 dropped; no sample- or
# pool-specific rule.
#
# Inputs: results/05_dev/3b/scores.csv (the 3b arm scores), results/05_dev/
#   3a/{sample_units.csv, comparison_units.csv, comparison_samples.csv}.
# Candidates: C1 = s1_bimodal OR b_tools; C2 = s1_bimodal OR s2_resid;
#   C3 = s1_bimodal OR b_tools OR s2_resid (thresholds chosen jointly per
#   training fold: max training sensitivity subject to OR specificity >= 0.90
#   on training contaminated matched negatives); C4 = ridge logistic on
#   s1_bimodal, b_tools, s2_resid, s1_disagree, s3_z + indicators (Hb
#   cells_passing 0, no qualifying set), lambda by inner LOSO log-loss.
# Evaluation: leave-one-physical-sample-out, as 3b. Comparison level: a
#   one-group comparison is flagged if any of its group B units is flagged
#   (each unit's own out-of-fold flag; not-scored units contribute none).
# Outputs: results/05_dev/3c/{oof.csv, folds.csv, overall.csv, by_level.csv,
#   by_side.csv, by_sample.csv, comparison.csv, comparison_units_flags.csv,
#   summary.txt}.
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/05c_candidates.R

source("analysis/sim_helpers.R")
check_root()
options(width = 220, stringsAsFactors = FALSE)
od <- "results/05_dev/3c"
dir.create(od, recursive = TRUE, showWarnings = FALSE)
lines <- character(); fail <- FALSE
say <- function(ok, ...) { l <- paste0(if (ok) "PASS  " else "FAIL  ", ...); lines <<- c(lines, l); cat(l, "\n"); if (!ok) fail <<- TRUE }
note <- function(...) { l <- paste0(...); lines <<- c(lines, l); cat(l, sep = "\n") }
show <- function(x) note(capture.output(print(x, row.names = FALSE)))

sc <- read.csv("results/05_dev/3b/scores.csv")
su <- read.csv("results/05_dev/3a/sample_units.csv")
say(identical(sc$unit, su$unit), "3b scores and 3a units aligned (", nrow(sc), ")")
undef <- su$s1_state != "ok"
scored <- !undef & sc$label != "excluded"
negc <- sc$neg_type %in% "contaminated_matched"; pos <- sc$label == "positive"
samples <- SIM$samples

thr_q <- function(neg, q) { neg <- neg[!is.na(neg)]; cand <- sort(unique(neg[is.finite(neg)]))
  ok <- vapply(cand, function(t) mean(neg <= t) >= q, NA); if (any(ok)) cand[which(ok)[1]] else max(cand) }
fl <- function(s, t) !is.na(s) & s > t

# ---- OR candidates ----------------------------------------------------------------
Q <- seq(0.90, 1, 0.0025)
or_fit <- function(arms, tr) {
  tn <- tr & negc & scored; tp <- tr & pos & scored
  cands <- lapply(arms, function(a) { s <- sc[[a]]
    c(vapply(Q, function(q) thr_q(s[tn], q), 0), off = max(s[tr & is.finite(s)], na.rm = TRUE)) })
  Fm <- lapply(seq_along(arms), function(k) vapply(cands[[k]], function(t) fl(sc[[arms[k]]], t), logical(nrow(sc))))
  best <- NULL
  idx <- expand.grid(lapply(cands, seq_along))
  # evaluate in blocks over the last arm
  last <- length(arms); grid0 <- unique(idx[, -last, drop = FALSE])
  for (g in seq_len(nrow(grid0))) {
    base <- Reduce(`|`, lapply(seq_len(last - 1), function(k) Fm[[k]][, grid0[g, k]]))
    M <- base | Fm[[last]]
    spc <- colMeans(!M[tn, , drop = FALSE]); sns <- colMeans(M[tp, , drop = FALSE])
    r <- data.frame(grid0[rep(g, ncol(M)), , drop = FALSE], last = seq_len(ncol(M)), spec = spc, sens = sns)
    r <- r[r$spec >= 0.90, ]
    if (nrow(r)) best <- rbind(best, r)
  }
  names(best)[seq_len(last)] <- paste0("i", seq_len(last))
  o <- do.call(order, c(list(-best$sens, -best$spec), unname(as.list(best[paste0("i", seq_len(last))]))))
  b <- best[o[1], ]
  list(thr = vapply(seq_len(last), function(k) cands[[k]][[b[[paste0("i", k)]]]], 0),
       q = vapply(seq_len(last), function(k) c(Q, Inf)[b[[paste0("i", k)]]], 0), train_spec = b$spec, train_sens = b$sens)
}
CAND_OR <- list(C1 = c("s1_bimodal", "b_tools"), C2 = c("s1_bimodal", "s2_resid"), C3 = c("s1_bimodal", "b_tools", "s2_resid"))

# ---- C4 ridge logistic ------------------------------------------------------------
C4F <- c("s1_bimodal", "b_tools", "s2_resid", "s1_disagree", "s3_z")
ind <- cbind(hb_zero = as.numeric(su$s1_hb_state == "zero_cells"), none_qualify = as.numeric(su$s1_sets_state == "none_qualify"))
LAMBDA <- 10^seq(-4, 2, 0.5)
design <- function(tr) {
  X <- as.matrix(sc[C4F])
  for (k in seq_along(C4F)) { v <- X[, k]; med <- stats::median(v[tr & is.finite(v)], na.rm = TRUE); X[is.infinite(v), k] <- med }
  X <- cbind(X, ind)
  mu <- colMeans(X[tr, , drop = FALSE], na.rm = TRUE); sdv <- apply(X[tr, , drop = FALSE], 2, stats::sd, na.rm = TRUE)
  sdv[!is.finite(sdv) | sdv == 0] <- Inf
  cbind(1, sweep(sweep(X, 2, mu), 2, sdv, "/"))
}
ridge <- function(X, y, lambda) {
  n <- nrow(X); b <- rep(0, ncol(X)); P <- diag(c(0, rep(lambda, ncol(X) - 1)))
  for (it in 1:200) { eta <- drop(X %*% b); p <- 1 / (1 + exp(-eta)); w <- pmax(p * (1 - p), 1e-10); z <- eta + (y - p) / w
    bn <- drop(solve(crossprod(X, X * w) / n + P, crossprod(X, w * z) / n))
    if (max(abs(bn - b)) < 1e-9) { b <- bn; break }; b <- bn }
  b
}
pr <- function(X, b) 1 / (1 + exp(-drop(X %*% b)))
c4_fit <- function(tr) {
  fitset <- tr & scored & (pos | negc)
  tr_s <- unique(sc$sample[tr])
  ll <- vapply(LAMBDA, function(l) { tot <- 0; n <- 0
    for (j in tr_s) { itr <- fitset & sc$sample != j; ite <- fitset & sc$sample == j
      X <- design(itr); b <- ridge(X[itr, ], as.numeric(pos[itr]), l); p <- pmin(pmax(pr(X[ite, , drop = FALSE], b), 1e-12), 1 - 1e-12)
      y <- as.numeric(pos[ite]); tot <- tot - sum(y * log(p) + (1 - y) * log(1 - p)); n <- n + sum(ite) }
    tot / n }, 0)
  lam <- LAMBDA[which.min(ll)]
  X <- design(tr); b <- ridge(X[fitset, ], as.numeric(pos[fitset]), lam)
  p_all <- pr(X, b); p_all[undef] <- NA
  list(lambda = lam, beta = b, prob = p_all, thr = thr_q(p_all[tr & negc & scored], 0.90))
}

# ---- LOSO --------------------------------------------------------------------------
oof <- list(); folds <- list()
for (j in samples) {
  tr <- sc$sample != j; te <- sc$sample == j
  for (cn in names(CAND_OR)) {
    a <- CAND_OR[[cn]]; f <- or_fit(a, tr)
    F <- Reduce(`|`, lapply(seq_along(a), function(k) fl(sc[[a[k]]], f$thr[k])))
    oof[[length(oof) + 1]] <- data.frame(candidate = cn, unit = sc$unit[te], score = NA_real_, flag = F[te])
    folds[[length(folds) + 1]] <- data.frame(candidate = cn, held_out = j, arms = paste(a, collapse = " | "),
      thresholds = paste(signif(f$thr, 4), collapse = " | "), q = paste(f$q, collapse = " | "), lambda = NA,
      train_spec = round(f$train_spec, 3), train_sens = round(f$train_sens, 3))
  }
  f4 <- c4_fit(tr)
  oof[[length(oof) + 1]] <- data.frame(candidate = "C4", unit = sc$unit[te], score = f4$prob[te], flag = fl(f4$prob, f4$thr)[te])
  folds[[length(folds) + 1]] <- data.frame(candidate = "C4", held_out = j, arms = paste(c(C4F, colnames(ind)), collapse = " + "),
    thresholds = signif(f4$thr, 4), q = NA, lambda = f4$lambda,
    train_spec = round(mean(!fl(f4$prob, f4$thr)[tr & negc & scored]), 3), train_sens = round(mean(fl(f4$prob, f4$thr)[tr & pos & scored]), 3))
  folds[[length(folds)]]$beta <- paste(sprintf("%s=%.3f", c("(int)", C4F, colnames(ind)), f4$beta), collapse = " ")
}
oof <- do.call(rbind, oof)
folds <- do.call(rbind, lapply(folds, function(d) { if (is.null(d$beta)) d$beta <- ""; d }))
oof <- merge(oof, data.frame(unit = sc$unit, sample = sc$sample, seed = sc$seed, scenario = sc$scenario, w_cell = sc$w_cell, label = sc$label,
                             neg_type = sc$neg_type, scored = scored), by = "unit")
oof$flag[!oof$scored & oof$label != "excluded"] <- FALSE   # soup undefined: no flag (nothing substituted)
save_atomic(oof, file.path(od, "oof.csv"), write.csv, row.names = FALSE)
save_atomic(folds, file.path(od, "folds.csv"), write.csv, row.names = FALSE)
say(nrow(oof) == 4 * nrow(sc), "one out-of-fold flag per unit and candidate (", nrow(oof), ")")

# ---- Sample-level metrics --------------------------------------------------------
wilson <- function(x, n, z = 1.959964) { p <- x / n; d <- 1 + z^2 / n
  c((p + z^2 / (2 * n) - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d, (p + z^2 / (2 * n) + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d) }
auroc <- function(p, n) { r <- rank(c(p, n)); (sum(r[seq_along(p)]) - length(p) * (length(p) + 1) / 2) / (length(p) * length(n)) }
set.seed(20261024); boot_idx <- replicate(2000, sample(samples, length(samples), replace = TRUE), simplify = FALSE)
CN <- c(names(CAND_OR), "C4")
ss <- oof[oof$scored, ]
ov <- do.call(rbind, lapply(CN, function(cn) { o <- ss[ss$candidate == cn, ]
  P <- o$label == "positive"; Nc <- o$neg_type %in% "contaminated_matched"; Nf <- o$neg_type %in% "f0"
  ps <- split(o, o$sample)
  bs <- t(vapply(boot_idx, function(ix) { d <- do.call(rbind, ps[as.character(ix)])
    c(sum(d$flag & d$label == "positive") / sum(d$label == "positive"),
      sum(!d$flag & d$neg_type %in% "contaminated_matched") / sum(d$neg_type %in% "contaminated_matched")) }, numeric(2)))
  w <- wilson(sum(o$flag[P]), sum(P))
  data.frame(candidate = cn, n_pos = sum(P), n_neg_contam = sum(Nc), n_neg_f0 = sum(Nf), sensitivity = round(mean(o$flag[P]), 3),
             sens_boot_lo = round(quantile(bs[, 1], 0.025), 3), sens_boot_hi = round(quantile(bs[, 1], 0.975), 3),
             sens_wilson_lo = round(w[1], 3), sens_wilson_hi = round(w[2], 3),
             spec_contam = round(mean(!o$flag[Nc]), 3), spec_boot_lo = round(quantile(bs[, 2], 0.025), 3), spec_boot_hi = round(quantile(bs[, 2], 0.975), 3),
             spec_f0 = round(mean(!o$flag[Nf]), 3), auroc = if (cn == "C4") round(auroc(o$score[P], o$score[Nc]), 3) else NA)
}))
ps_ <- ss[ss$label == "positive", ]
bl <- aggregate(cbind(n = 1, flagged = flag) ~ candidate + scenario, ps_, sum); bl$sensitivity <- round(bl$flagged / bl$n, 3)
bl <- bl[order(bl$candidate, match(bl$scenario, SIM$scenarios$name)), ]
ps_$side <- ifelse(ps_$w_cell < 0.5, "w < 0.5", "w > 0.5")
bsd <- aggregate(cbind(n = 1, flagged = flag) ~ candidate + side, ps_, sum); bsd$sensitivity <- round(bsd$flagged / bsd$n, 3)
bsm <- do.call(rbind, lapply(split(ss, list(ss$candidate, ss$sample), drop = TRUE), function(d) data.frame(candidate = d$candidate[1],
  sample = d$sample[1], sens = round(mean(d$flag[d$label == "positive"]), 3),
  spec_contam = round(mean(!d$flag[d$neg_type %in% "contaminated_matched"]), 3))))
bsm <- bsm[order(bsm$candidate, bsm$sample), ]
save_atomic(ov, file.path(od, "overall.csv"), write.csv, row.names = FALSE)
save_atomic(bl, file.path(od, "by_level.csv"), write.csv, row.names = FALSE)
save_atomic(bsd, file.path(od, "by_side.csv"), write.csv, row.names = FALSE)
save_atomic(bsm, file.path(od, "by_sample.csv"), write.csv, row.names = FALSE)

# ---- Comparison level ------------------------------------------------------------
cu <- read.csv("results/05_dev/3a/comparison_units.csv"); link <- read.csv("results/05_dev/3a/comparison_samples.csv")
lb <- link[link$group == "B", ]
cf <- do.call(rbind, lapply(CN, function(cn) { o <- oof[oof$candidate == cn, c("unit", "flag")]
  fb <- tapply(o$flag[match(lb$unit, o$unit)], lb$comp, any)
  data.frame(candidate = cn, comp = cu$comp, method = cu$method, scenario = cu$scenario, set = cu$set, state = cu$state,
             s2_fails = cu$s2_fails, flagged = unname(fb[cu$comp])) }))
say(!anyNA(cf$flagged), "every comparison unit has a flag")
save_atomic(cf, file.path(od, "comparison_units_flags.csv"), write.csv, row.names = FALSE)
cj <- cf[cf$state == "ok", ]
cmp <- do.call(rbind, lapply(split(cj, list(cj$candidate, cj$method), drop = TRUE), function(d) data.frame(candidate = d$candidate[1], method = d$method[1],
  s2_fails = sum(d$s2_fails), flagged_fails = sum(d$flagged & d$s2_fails), share_fails_flagged = round(mean(d$flagged[d$s2_fails]), 3),
  s2_holds = sum(!d$s2_fails), false_alarms = sum(d$flagged & !d$s2_fails), false_alarm_share = round(mean(d$flagged[!d$s2_fails]), 3))))
cmpall <- do.call(rbind, lapply(split(cj, cj$candidate), function(d) data.frame(candidate = d$candidate[1], method = "all",
  s2_fails = sum(d$s2_fails), flagged_fails = sum(d$flagged & d$s2_fails), share_fails_flagged = round(mean(d$flagged[d$s2_fails]), 3),
  s2_holds = sum(!d$s2_fails), false_alarms = sum(d$flagged & !d$s2_fails), false_alarm_share = round(mean(d$flagged[!d$s2_fails]), 3))))
cmp <- rbind(cmp[order(cmp$candidate, cmp$method), ], cmpall)
save_atomic(cmp, file.path(od, "comparison.csv"), write.csv, row.names = FALSE)

best <- ov[order(-ov$sensitivity, -ov$spec_contam), ][1, ]
note("", "# Phase 5 step 3c: candidate scores (LOSO; 0.90 specificity on contaminated matched negatives in training)", "")
note("## Sample level, overall (CI: cluster bootstrap over 11 samples, 2,000, seed 20261024; Wilson on units)"); show(ov)
note("", "## Sensitivity per mismatch level"); show(reshape(bl[c("candidate", "scenario", "sensitivity")], idvar = "scenario", timevar = "candidate", direction = "wide"))
note("", "## Sensitivity per w side"); show(reshape(bsd[c("candidate", "side", "sensitivity")], idvar = "side", timevar = "candidate", direction = "wide"))
note("", "## Per held-out physical sample: sensitivity, then contaminated-matched specificity")
show(reshape(bsm[c("candidate", "sample", "sens")], idvar = "sample", timevar = "candidate", direction = "wide"))
show(reshape(bsm[c("candidate", "sample", "spec_contam")], idvar = "sample", timevar = "candidate", direction = "wide"))
note("", "## Fold choices"); show(folds[c("candidate", "held_out", "thresholds", "q", "lambda", "train_spec", "train_sens")])
note("", "## Comparison level (judged units, tool failures excluded; flagged if any group B unit is flagged)"); show(cmp)
note("", sprintf("Best candidate (highest out-of-fold sensitivity, ties by specificity): %s, sensitivity %.3f (bootstrap %.3f-%.3f), contaminated specificity %.3f",
                 best$candidate, best$sensitivity, best$sens_boot_lo, best$sens_boot_hi, best$spec_contam))
note(sprintf("Early-stop rule (best < 0.70 -> Phase 5 stops before Tier 1): %s", if (best$sensitivity < 0.70) "TRIGGERED" else "not triggered"))
writeLines(lines, file.path(od, "summary.txt"))
if (fail) { cat("CHECK FAILED\n"); quit(status = 1) }
cat("Done.\n")
