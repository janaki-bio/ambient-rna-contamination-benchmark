# 05c_single_signals.R
# Phase 5 step 3, checkpoint 3b: single-signal baselines at the sample level
# (rules logged before computing: docs/decision_log.md, 2026-10-24, "Checkpoint 3b
# plan" and its clarification). Development data only; Tal1 not read; no
# combined score; comparison level not done here (3c).
#
# Input: results/05_dev/3a/sample_units.csv (v2).
# Baselines (higher = more mismatch-like; flag = score > threshold):
#   s1_disagree  |Hb peak - reference|, reference = median of the available
#                prototype peaks (p1-p3), else SoupX automatic's peak;
#                Hb cells_passing 0 -> +Inf
#   s1_bimodal   SoupX automatic flat-prior peak2_ratio
#   s2_resid     max(Hb residual rho, prototype-set residual rho) after
#                SoupX automatic (available ones); Hb cells_passing 0 -> +Inf
#   s3_z         robust z of the default-range soup JSD to the experiment
#   s4_abs       |log2(SoupX automatic rho / depth-implied rho)|
#   s5_outside   1 - peak window inside the default range
#   b_tools      |SoupX automatic rho - marker-guided rho| (tools, data
#                clusters); marker-guided tool failure -> +Inf
# Soup undefined (S1 not computed): not scored by baselines 1-5 and 7.
# Evaluation: leave-one-physical-sample-out threshold at 0.90 specificity
# on the other samples' contaminated matched negatives; out-of-fold
# sensitivity / specificity (contaminated matched, f0); breakdowns;
# AUROC; cluster bootstrap over the 11 samples (2,000, seed 20261024);
# Wilson alongside.
# Outputs: results/05_dev/3b/{scores.csv, oof.csv, thresholds.csv,
#   overall.csv, by_level.csv, by_side.csv, by_sample.csv, summary.txt}.
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/05c_single_signals.R

source("analysis/sim_helpers.R")
check_root()
options(width = 220, stringsAsFactors = FALSE)
od <- "results/05_dev/3b"
dir.create(od, recursive = TRUE, showWarnings = FALSE)
lines <- character(); fail <- FALSE
say <- function(ok, ...) { l <- paste0(if (ok) "PASS  " else "FAIL  ", ...); lines <<- c(lines, l); cat(l, "\n"); if (!ok) fail <<- TRUE }
note <- function(...) { l <- paste0(...); lines <<- c(lines, l); cat(l, sep = "\n") }
show <- function(x) note(capture.output(print(x, row.names = FALSE)))

su <- read.csv("results/05_dev/3a/sample_units.csv")
say(nrow(su) == 474, "474 sample units (3a v2)")
undef <- su$s1_state != "ok"                 # soup undefined (S1-S4 not computed)
hb0 <- su$s1_hb_state == "zero_cells"

# ---- Scores ------------------------------------------------------------------------
ref <- ifelse(su$s1_proto_state == "ok", apply(su[c("s1_p1_peak", "s1_p2_peak", "s1_p3_peak")], 1, function(v) stats::median(v[!is.na(v)])),
              su$s1_auto_peak)
sc <- data.frame(unit = su$unit)
sc$s1_disagree <- ifelse(hb0, Inf, abs(su$s1_hb_peak - ref))
sc$s1_bimodal <- su$s1_auto_peak2_ratio
s2v <- cbind(su$s2_hb_resid_rho, su$s2_sets_resid_rho)
sc$s2_resid <- ifelse(hb0, Inf, apply(s2v, 1, function(v) if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE)))
sc$s3_z <- su$s3_z
sc$s4_abs <- abs(su$s4_soupx_auto_log2ratio)
sc$s5_outside <- 1 - su$s5_peak_inside
bt <- abs(su$b_auto_minus_hb)
sc$b_tools <- ifelse(su$b_state == "tool_failure" & !undef, Inf, bt)
BASE <- c("s1_disagree", "s1_bimodal", "s2_resid", "s3_z", "s4_abs", "s5_outside", "b_tools")
for (b in setdiff(BASE, "s5_outside")) sc[[b]][undef] <- NA          # not scored (soup undefined)
for (b in BASE) {
  bad <- is.na(sc[[b]]) & !(undef & b != "s5_outside")
  say(!any(bad), b, ": a score for every unit except the soup-undefined ones (", sum(is.na(sc[[b]])), " not scored)")
}
sc <- cbind(su[c("seed", "scenario", "sample", "set", "w_cell", "label", "neg_type")], sc)
save_atomic(sc, file.path(od, "scores.csv"), write.csv, row.names = FALSE)

# ---- LOSO thresholds and out-of-fold flags ----------------------------------------
scored <- sc$label != "excluded"
thr_rule <- function(neg) {
  neg <- neg[!is.na(neg)]
  cand <- sort(unique(neg[is.finite(neg)]))
  ok <- vapply(cand, function(t) mean(neg <= t) >= 0.90, NA)
  if (any(ok)) cand[which(ok)[1]] else if (length(cand)) max(cand) else -Inf
}
samples <- SIM$samples
oof <- list(); thr <- list()
for (b in BASE) for (j in samples) {
  tr <- scored & sc$sample != j & sc$neg_type %in% "contaminated_matched"
  t <- thr_rule(sc[[b]][tr])
  thr[[length(thr) + 1]] <- data.frame(baseline = b, held_out = j, threshold = t,
                                       train_spec = mean(sc[[b]][tr & !is.na(sc[[b]])] <= t))
  te <- which(scored & sc$sample == j & !is.na(sc[[b]]))
  oof[[length(oof) + 1]] <- data.frame(baseline = b, unit = sc$unit[te], sample = j, scenario = sc$scenario[te], w_cell = sc$w_cell[te],
                                       label = sc$label[te], neg_type = sc$neg_type[te], score = sc[[b]][te], threshold = t,
                                       flag = sc[[b]][te] > t)
}
oof <- do.call(rbind, oof); thr <- do.call(rbind, thr)
save_atomic(oof, file.path(od, "oof.csv"), write.csv, row.names = FALSE)
save_atomic(thr, file.path(od, "thresholds.csv"), write.csv, row.names = FALSE)

# ---- Metrics -----------------------------------------------------------------------
wilson <- function(x, n, z = 1.959964) { if (!n) return(c(NA, NA)); p <- x / n; d <- 1 + z^2 / n
  c((p + z^2 / (2 * n) - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d, (p + z^2 / (2 * n) + z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / d) }
auroc <- function(pos, neg) { r <- rank(c(pos, neg)); (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg)) }
set.seed(20261024)
B <- 2000
boot_idx <- replicate(B, sample(samples, length(samples), replace = TRUE), simplify = FALSE)
ov <- list()
for (b in BASE) {
  o <- oof[oof$baseline == b, ]
  P <- o$label == "positive"; Nc <- o$neg_type %in% "contaminated_matched"; Nf <- o$neg_type %in% "f0"
  sens <- mean(o$flag[P]); spc <- mean(!o$flag[Nc]); spf <- mean(!o$flag[Nf])
  ps <- split(o, o$sample)
  bs <- t(vapply(boot_idx, function(ix) { d <- do.call(rbind, ps[as.character(ix)])
    c(sum(d$flag & d$label == "positive") / sum(d$label == "positive"),
      sum(!d$flag & d$neg_type %in% "contaminated_matched") / sum(d$neg_type %in% "contaminated_matched")) }, numeric(2)))
  w <- wilson(sum(o$flag[P]), sum(P))
  ov[[b]] <- data.frame(baseline = b, n_pos = sum(P), n_neg_contam = sum(Nc), n_neg_f0 = sum(Nf),
                        not_scored = sum(is.na(sc[[b]]) & scored),
                        sensitivity = round(sens, 3), sens_boot_lo = round(quantile(bs[, 1], 0.025), 3), sens_boot_hi = round(quantile(bs[, 1], 0.975), 3),
                        sens_wilson_lo = round(w[1], 3), sens_wilson_hi = round(w[2], 3),
                        spec_contam = round(spc, 3), spec_boot_lo = round(quantile(bs[, 2], 0.025), 3), spec_boot_hi = round(quantile(bs[, 2], 0.975), 3),
                        spec_f0 = round(spf, 3), auroc = round(auroc(o$score[P], o$score[Nc]), 3),
                        flagged_inf_pos = sum(is.infinite(o$score[P])), flagged_inf_neg = sum(is.infinite(o$score[Nc | Nf])))
}
ov <- do.call(rbind, ov); rownames(ov) <- NULL
pos <- oof[oof$label == "positive", ]
bl <- aggregate(cbind(n = 1, flagged = flag) ~ baseline + scenario, pos, sum); bl$sensitivity <- round(bl$flagged / bl$n, 3)
bl <- bl[order(match(bl$baseline, BASE), match(bl$scenario, SIM$scenarios$name)), ]
pos$side <- ifelse(pos$w_cell < 0.5, "w < 0.5", "w > 0.5")
bsd <- aggregate(cbind(n = 1, flagged = flag) ~ baseline + side, pos, sum); bsd$sensitivity <- round(bsd$flagged / bsd$n, 3)
bsd <- bsd[order(match(bsd$baseline, BASE)), ]
oo <- oof; oo$P <- oo$label == "positive"; oo$Nc <- oo$neg_type %in% "contaminated_matched"
bsm <- do.call(rbind, lapply(split(oo, list(oo$baseline, oo$sample), drop = TRUE), function(d) data.frame(baseline = d$baseline[1], sample = d$sample[1],
  threshold = signif(d$threshold[1], 4), n_pos = sum(d$P), sens = round(mean(d$flag[d$P]), 3), n_neg_contam = sum(d$Nc), spec_contam = round(mean(!d$flag[d$Nc]), 3))))
bsm <- bsm[order(match(bsm$baseline, BASE), bsm$sample), ]
save_atomic(ov, file.path(od, "overall.csv"), write.csv, row.names = FALSE)
save_atomic(bl, file.path(od, "by_level.csv"), write.csv, row.names = FALSE)
save_atomic(bsd, file.path(od, "by_side.csv"), write.csv, row.names = FALSE)
save_atomic(bsm, file.path(od, "by_sample.csv"), write.csv, row.names = FALSE)

note("", "# Phase 5 step 3b: single-signal baselines, sample level (LOSO, threshold at 0.90 specificity on contaminated matched negatives)", "")
note("## Overall (out-of-fold; CI = cluster bootstrap over the 11 samples, 2,000 resamples, seed 20261024; Wilson on units)"); show(ov)
note("", "## Sensitivity per mismatch level"); show(reshape(bl[c("baseline", "scenario", "sensitivity")], idvar = "scenario", timevar = "baseline", direction = "wide"))
note("", "## Sensitivity per w side"); show(reshape(bsd[c("baseline", "side", "sensitivity")], idvar = "side", timevar = "baseline", direction = "wide"))
note("", "## Per held-out physical sample (sensitivity / contaminated-matched specificity)")
show(reshape(bsm[c("baseline", "sample", "sens")], idvar = "sample", timevar = "baseline", direction = "wide"))
show(reshape(bsm[c("baseline", "sample", "spec_contam")], idvar = "sample", timevar = "baseline", direction = "wide"))
note("", "## LOSO thresholds (min / max over the 11 folds) and training specificity")
show(do.call(rbind, lapply(split(thr, thr$baseline), function(d) data.frame(baseline = d$baseline[1], thr_min = signif(min(d$threshold), 4),
  thr_max = signif(max(d$threshold), 4), train_spec_min = round(min(d$train_spec), 3), train_spec_max = round(max(d$train_spec), 3))))[match(BASE, names(split(thr, thr$baseline))), ])
writeLines(lines, file.path(od, "summary.txt"))
if (fail) { cat("CHECK FAILED\n"); quit(status = 1) }
cat("Done.\n")
