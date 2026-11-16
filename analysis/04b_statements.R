# 04b_statements.R
# Phase 4b step 8.3: the judged statements F1, E1, E2, M1a, M1b, M2, D1 and
# the descriptive F2, F3, D2 (docs/phase4b_design.md F), primary and robust
# versions, from the step-8 DE outputs. Light; one R process. Rules as
# fixed before any score (docs/decision_log.md, 2026-10-16: decisions; scenario-truth
# re-binning; verdict mechanics):
#   per part: holds = seed mean AND >= 3 of n contributing seeds support;
#     fails = seed mean AND >= 3 of n against; otherwise inconclusive;
#     n < 3 not assessable. E1: d = eq_null runs with any call - null_f0
#     runs with any call (40 runs each); d < 3 holds, d >= 3 fails.
#   combining parts: holds iff every part holds; fails if any part fails;
#     otherwise inconclusive; all parts not assessable -> not assessable.
#   S2 support (per seed): excess without Hb <= 10% of None's (same
#     scenario, seed) OR <= 5 genes; seed mean the same on the means.
#   Failed method x scenario x seed: no value (not contributing).
# Robust version: without the seed 4 x mm_w0.25_c6_f0.10 cell (Phase 4b
#   known exception 1).
# Inputs: results/04b_de/<set>/seed<k>/ (fastcar, datacl, eq, mm_anchor,
#   mm_truth), results/04b_null/<scenario>/, and the stored Phase 4
#   results/04_methods/seed<k>/ (atlas clusters, SoupX automatic for F2).
# Outputs: results/04b_de/statements/verdicts.csv, parts.csv,
#   seed_values.csv, descriptive.csv, summary.txt.
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/04b_statements.R

source("analysis/sim_helpers.R")
check_root()
options(width = 220)
SEEDS <- 1:5
out <- "results/04b_de/statements"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
C6 <- c("c6_f0.02", "c6_f0.05", "c6_f0.10", "c6_f0.20")
MM <- c("mm_w0.00_c6_f0.10", "mm_w0.25_c6_f0.10", "mm_w0.75_c6_f0.10", "mm_w1.00_c6_f0.10", "mm_w0.25_c6_f0.05", "mm_w0.75_c6_f0.05")
S2SET <- c("osca_filter", "osca_control", "osca_subtract", "soupx_auto", "soupx_hb", "decontx")
JUDGED_E <- c(S2SET, "fastcar_primary")
EXCLUDE <- data.frame(seed = 4L, scenario = "mm_w0.25_c6_f0.10")

# ---- Per-seed values of one set ---------------------------------------------
read_seed <- function(dir, k, file) {
  f <- file.path(dir, sprintf("seed%d", k), file)
  if (!file.exists(f)) stop("Missing ", f)
  read.csv(f, stringsAsFactors = FALSE)
}
seed_values <- function(dir, set) {
  do.call(rbind, lapply(SEEDS, function(k) {
    bt <- read_seed(dir, k, "scores_by_type.csv")
    pg <- read_seed(dir, k, "planted_genes.csv")
    key <- c("seed", "scenario", "method")
    tot <- aggregate(bt[c("B_FP_noHb_excess", "A_recovered", "A_planted", "C_recovered", "C_planted")], bt[key], sum)
    tot$A_recovery <- tot$A_recovered / tot$A_planted
    tot$C_recovery <- tot$C_recovered / tot$C_planted
    pgc <- pg[pg$class == "C" & pg$kept, ]
    b <- aggregate(cbind(e = pgc$logFC - pgc$planted_log2fc) ~ seed + scenario + method, pgc, median)
    tot$C_lfc_bias <- b$e[match(do.call(paste, tot[key]), do.call(paste, b[key]))]
    cbind(set = set, tot, stringsAsFactors = FALSE)
  }))
}
sv <- rbind(seed_values("results/04_methods", "phase4"),
            do.call(rbind, lapply(c("fastcar", "datacl", "eq", "mm_anchor", "mm_truth"), function(s)
              seed_values(file.path("results/04b_de", s), s))))
fails <- do.call(rbind, unlist(lapply(c("phase4", "fastcar", "datacl", "eq", "mm_anchor", "mm_truth"), function(s) lapply(SEEDS, function(k) {
  x <- read_seed(if (s == "phase4") "results/04_methods" else file.path("results/04b_de", s), k, "failures.csv")
  if (nrow(x)) cbind(set = s, x, stringsAsFactors = FALSE) else NULL })), recursive = FALSE))
if (is.null(fails)) fails <- data.frame(set = character())
save_atomic(sv, file.path(out, "seed_values.csv"), write.csv, row.names = FALSE)

# Value per seed (named by seed; NA = absent, i.e. failed or excluded).
val <- function(d, set, sc, m, col) {
  o <- setNames(rep(NA_real_, length(SEEDS)), SEEDS)
  x <- d[d$set == set & d$scenario == sc & d$method == m, ]
  o[as.character(x$seed)] <- x[[col]]
  o
}
mn <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)

# One part: per-seed support (logical, NA = not contributing) and the
# support of the seed means (computed over the seeds contributing to it).
part <- function(stmt, unit, check, sup_seed, sup_mean, detail) {
  s <- sup_seed[!is.na(sup_seed)]; n <- length(s)
  v <- if (n < 3) "not assessable" else if (isTRUE(sup_mean) && sum(s) >= 3) "holds" else
    if (isFALSE(sup_mean) && sum(!s) >= 3) "fails" else "inconclusive"
  data.frame(statement = stmt, unit = unit, check = check, n = n, seeds_support = sum(s), seeds_against = sum(!s),
             against_seeds = paste(names(s)[!s], collapse = ","), verdict = v, detail = detail, stringsAsFactors = FALSE)
}
combine <- function(v) if (all(v == "not assessable")) "not assessable" else if (any(v == "fails")) "fails" else
  if (all(v == "holds")) "holds" else "inconclusive"

# S2-type part (correction m vs None in the same set and scenario).
s2_part <- function(d, stmt, set, sc, m) {
  x <- val(d, set, sc, m, "B_FP_noHb_excess"); nb <- val(d, set, sc, "none", "B_FP_noHb_excess")
  ok <- !is.na(x) & !is.na(nb); x[!ok] <- NA; nb[!ok] <- NA
  sup <- ifelse(ok, x <= 0.1 * nb | x <= 5, NA)
  part(stmt, m, sc, sup, if (any(ok)) mn(x) <= 0.1 * mn(nb) || mn(x) <= 5 else NA,
       sprintf("excess mean %.1f vs none %.1f", mn(x), mn(nb)))
}

statements <- function(d) {
  P <- list(); add <- function(p) P[[length(P) + 1]] <<- p
  # F1: FastCAR PRIMARY, S2 analogue at every c = 6 f > 0 (fastcar set).
  for (sc in C6) add(s2_part(d, "F1", "fastcar", sc, "fastcar_primary"))
  # E2: recovery in the eq planted version within 0.05 of own f0 (eq set).
  for (m in JUDGED_E) for (cls in c("A", "C")) {
    col <- paste0(cls, "_recovery")
    e <- val(d, "eq", "eq_c6_f0.05", m, col); z <- val(d, "eq", "f0", m, col)
    ok <- !is.na(e) & !is.na(z); e[!ok] <- NA; z[!ok] <- NA
    add(part("E2", m, paste("class", cls), ifelse(ok, abs(e - z) <= 0.05, NA), if (any(ok)) abs(mn(e) - mn(z)) <= 0.05 else NA,
             sprintf("eq %.3f vs f0 %.3f", mn(e), mn(z))))
  }
  # M1a: SoupX marker-guided class B excess (without Hb) rises 0.5 -> 0.25 -> 0
  # (scenario truth; w = 0.5 is c6_f0.10, whose truth classes are the plan's).
  steps_a <- list(c("c6_f0.10", "mm_w0.25_c6_f0.10"), c("mm_w0.25_c6_f0.10", "mm_w0.00_c6_f0.10"))
  for (st in steps_a) {
    a <- val(d, "mm_truth", st[1], "soupx_hb", "B_FP_noHb_excess"); b <- val(d, "mm_truth", st[2], "soupx_hb", "B_FP_noHb_excess")
    ok <- !is.na(a) & !is.na(b); a[!ok] <- NA; b[!ok] <- NA
    add(part("M1a", "soupx_hb", paste(st, collapse = " -> "), ifelse(ok, b > a, NA), if (any(ok)) mn(b) > mn(a) else NA,
             sprintf("excess mean %.1f -> %.1f", mn(a), mn(b))))
  }
  # M1b: class C fold-change bias more negative 0.5 -> 0.75 -> 1 (scenario truth).
  steps_b <- list(c("c6_f0.10", "mm_w0.75_c6_f0.10"), c("mm_w0.75_c6_f0.10", "mm_w1.00_c6_f0.10"))
  for (st in steps_b) {
    a <- val(d, "mm_truth", st[1], "soupx_hb", "C_lfc_bias"); b <- val(d, "mm_truth", st[2], "soupx_hb", "C_lfc_bias")
    ok <- !is.na(a) & !is.na(b); a[!ok] <- NA; b[!ok] <- NA
    add(part("M1b", "soupx_hb", paste(st, collapse = " -> "), ifelse(ok, b < a, NA), if (any(ok)) mn(b) < mn(a) else NA,
             sprintf("bias mean %.3f -> %.3f", mn(a), mn(b))))
  }
  # M2: anchor set, S2 per correction at every mm scenario.
  for (m in S2SET) for (sc in MM) add(s2_part(d, "M2", "mm_anchor", sc, m))
  # D1: S2 for SoupX automatic and DecontX with data clusters at c = 6.
  for (m in c("soupx_auto", "decontx")) for (sc in C6) add(s2_part(d, "D1", "datacl", sc, m))
  do.call(rbind, P)
}

# E1 (no seeds): 40-run rule from the null outputs.
nr <- function(sc) read.csv(file.path("results/04b_null", sc, "runs.csv"), stringsAsFactors = FALSE)
nf <- function(sc) read.csv(file.path("results/04b_null", sc, "failures.csv"), stringsAsFactors = FALSE)
r0 <- nr("null_f0"); r1 <- nr("eq_null_c6_f0.05"); f0n <- nf("null_f0"); f1n <- nf("eq_null_c6_f0.05")
ALLM <- c("none", S2SET, "fastcar_primary", "fastcar_secondary", "fastcar_recommended")
e1 <- do.call(rbind, lapply(ALLM, function(m) {
  a <- r0[r0$method == m, ]; b <- r1[r1$method == m, ]
  ok <- nrow(a) == 40 && nrow(b) == 40
  any0 <- if (nrow(a)) sum(a$n_calls > 0) else NA; any1 <- if (nrow(b)) sum(b$n_calls > 0) else NA
  d <- if (ok) any1 - any0 else NA
  data.frame(method = m, judged = m %in% JUDGED_E, f0_runs_with_call = any0, eq_runs_with_call = any1, d = d,
             eq_calls = if (nrow(b)) sum(b$n_calls) else NA, eq_calls_up_in_pool24_heavy = if (nrow(b)) sum(b$calls_up_in_pool24_heavy) else NA,
             eq_runs_with_call_heavy_B = if (nrow(b)) sum(b$n_calls > 0 & b$pool24_heavy_is_B) else NA,
             eq_runs_with_call_heavy_A = if (nrow(b)) sum(b$n_calls > 0 & !b$pool24_heavy_is_B) else NA,
             failed = paste(c(if (m %in% f0n$method) "null_f0", if (m %in% f1n$method) "eq_null"), collapse = ","),
             verdict = if (!ok) "not assessable" else if (d < 3) "holds" else "fails", stringsAsFactors = FALSE)
}))
e1_parts <- data.frame(statement = "E1", unit = e1$method[e1$judged], check = "40 runs", n = NA, seeds_support = NA,
                       seeds_against = NA, against_seeds = "", verdict = e1$verdict[e1$judged],
                       detail = sprintf("d = %s (eq %s vs f0 %s)", e1$d[e1$judged], e1$eq_runs_with_call[e1$judged], e1$f0_runs_with_call[e1$judged]),
                       stringsAsFactors = FALSE)

summarise_verdicts <- function(parts) {
  per_unit <- aggregate(verdict ~ statement + unit, parts, combine)
  per_stmt <- aggregate(verdict ~ statement, per_unit, combine)
  list(per_unit = per_unit, per_stmt = per_stmt)
}
robust_sv <- sv[!(sv$seed %in% EXCLUDE$seed & sv$scenario %in% EXCLUDE$scenario), ]
pp <- rbind(statements(sv), e1_parts); pr_ <- rbind(statements(robust_sv), e1_parts)
vp <- summarise_verdicts(pp); vr <- summarise_verdicts(pr_)
ORDER <- c("F1", "E1", "E2", "M1a", "M1b", "M2", "D1")
verd <- merge(vp$per_stmt, vr$per_stmt, by = "statement", suffixes = c("_primary", "_robust"))
verd <- verd[order(match(verd$statement, ORDER)), ]
units <- merge(vp$per_unit, vr$per_unit, by = c("statement", "unit"), suffixes = c("_primary", "_robust"))
units <- units[order(match(units$statement, ORDER)), ]
parts_all <- merge(pp, pr_[c("statement", "unit", "check", "n", "seeds_support", "verdict", "detail")],
                   by = c("statement", "unit", "check"), suffixes = c("", "_robust"), sort = FALSE)
parts_all <- parts_all[order(match(parts_all$statement, ORDER)), ]
save_atomic(verd, file.path(out, "verdicts.csv"), write.csv, row.names = FALSE)
save_atomic(parts_all, file.path(out, "parts.csv"), write.csv, row.names = FALSE)
save_atomic(e1, file.path(out, "e1_null.csv"), write.csv, row.names = FALSE)

# ---- Descriptive: F2, F3, D2; FastCAR secondary / recommended -----------------
fmt <- function(v, dg = 3) if (all(is.na(v))) "NA" else sprintf("%s [%s, %s] (n %d)", formatC(mn(v), format = "f", digits = dg),
  formatC(min(v, na.rm = TRUE), format = "f", digits = dg), formatC(max(v, na.rm = TRUE), format = "f", digits = dg), sum(!is.na(v)))
desc <- list()
for (sc in c("c6_f0.10", "c6_f0.20")) {
  fc <- val(sv, "fastcar", sc, "fastcar_primary", "C_recovery"); sa <- val(sv, "phase4", sc, "soupx_auto", "C_recovery")
  no <- val(sv, "phase4", sc, "none", "C_recovery")
  desc[[length(desc) + 1]] <- data.frame(item = "F2", scenario = sc, what = "class C recovery: FastCAR primary / SoupX auto / None",
    value = sprintf("%s / %s / %s; seeds FastCAR > SoupX auto %d of %d, > None %d of %d", fmt(fc), fmt(sa), fmt(no),
                    sum(fc > sa, na.rm = TRUE), sum(!is.na(fc - sa)), sum(fc > no, na.rm = TRUE), sum(!is.na(fc - no))))
}
for (sc in C6) {
  b <- val(sv, "fastcar", sc, "fastcar_primary", "C_lfc_bias")
  desc[[length(desc) + 1]] <- data.frame(item = "F3", scenario = sc, what = "FastCAR primary class C log2FC bias",
    value = sprintf("%s; < 0 in %d of %d seeds", fmt(b), sum(b < 0, na.rm = TRUE), sum(!is.na(b))))
}
for (m in c("soupx_auto", "soupx_hb", "decontx")) for (sc in c("f0", C6)) {
  a <- val(sv, "datacl", sc, m, "C_recovery"); z <- val(sv, "phase4", sc, m, "C_recovery")
  desc[[length(desc) + 1]] <- data.frame(item = "D2", scenario = sc, what = paste(m, "class C recovery, data - atlas clusters"),
    value = sprintf("%s (data %s, atlas %s)", fmt(a - z), fmt(a), fmt(z)))
}
for (m in c("fastcar_secondary", "fastcar_recommended")) for (sc in C6) {
  x <- val(sv, "fastcar", sc, m, "B_FP_noHb_excess"); nb <- val(sv, "fastcar", sc, "none", "B_FP_noHb_excess")
  desc[[length(desc) + 1]] <- data.frame(item = "F1 alongside (not judged)", scenario = sc, what = paste(m, "class B excess vs None"),
    value = sprintf("%s vs none %s", fmt(x, 1), fmt(nb, 1)))
}
desc <- do.call(rbind, desc)
save_atomic(desc, file.path(out, "descriptive.csv"), write.csv, row.names = FALSE)

pr <- function(x) capture.output(print(x, row.names = FALSE))
fl4 <- fails[fails$set != "phase4", ]
txt <- c(sprintf("# Phase 4b judged statements (%s UTC)", format(Sys.time(), tz = "UTC")),
         "Rules: docs/decision_log.md, 2026-10-16 (fixed before any step-8 score). Robust = without seed 4 x mm_w0.25_c6_f0.10.", "",
         "## Verdicts (design order)", pr(verd), "",
         "## Per unit (correction / tool)", pr(units), "",
         "## Parts (per check; n = contributing seeds; robust columns at right)",
         pr(parts_all[c("statement", "unit", "check", "n", "seeds_support", "seeds_against", "against_seeds", "verdict", "detail",
                        "n_robust", "verdict_robust")]), "",
         "## E1 detail (40 runs per null version; judged rows marked)", pr(e1), "",
         "## Tool failures in the step-8 sets (method x scenario x seed; no scores)", if (nrow(fl4)) pr(fl4) else "  none", "",
         "## Descriptive (F2, F3, D2; FastCAR secondary / recommended alongside F1)", pr(desc), "", "Done.")
save_atomic(txt, file.path(out, "summary.txt"), writeLines)
cat(txt, sep = "\n")
