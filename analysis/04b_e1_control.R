# 04b_e1_control.R
# Phase 4b step 8, common-profile control (docs/phase4b_design.md B; run
# because E1 failed, docs/decision_log.md, 2026-10-16 decision 4 and 2026-10-17):
# the E1 table of 8.3 for the control null version eqcp_null_c6_f0.05
# against the same null_f0, next to the eq_null values of 8.3. Light; one
# R process.
#   Per method: runs with any call (of 40) in null_f0, eq_null, eqcp_null;
#   d_eq = eq_null - null_f0 (as 8.3), d_cp = eqcp_null - null_f0; calls,
#   calls up in the pool-24-heavy group, runs with a call by which group
#   holds the pool-24-heavy side; failures. The E1 rule (d < 3 holds,
#   d >= 3 fails; not assessable unless 40 runs in both) is applied to d_cp
#   and labelled "control (E1 rule, not a judged statement)": the frozen
#   design judges E1 on eq_null only.
# Regression: the eq_null columns are recomputed with 04b_statements.R's
#   code and must equal the stored results/04b_de/statements/e1_null.csv
#   (stop otherwise).
# Outputs: results/04b_de/statements/e1_control.csv, e1_control_summary.txt
# (04b_statements.R's outputs are not touched).
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/04b_e1_control.R

source("analysis/sim_helpers.R")
check_root()
options(width = 220)
out <- "results/04b_de/statements"
S2SET <- c("osca_filter", "osca_control", "osca_subtract", "soupx_auto", "soupx_hb", "decontx")
JUDGED_E <- c(S2SET, "fastcar_primary")
ALLM <- c("none", S2SET, "fastcar_primary", "fastcar_secondary", "fastcar_recommended")
nr <- function(sc) read.csv(file.path("results/04b_null", sc, "runs.csv"), stringsAsFactors = FALSE)
nf <- function(sc) read.csv(file.path("results/04b_null", sc, "failures.csv"), stringsAsFactors = FALSE)
r0 <- nr("null_f0"); f0n <- nf("null_f0")

# Same code as 04b_statements.R's E1 block, for one null version.
e1_table <- function(sc, lab) {
  r1 <- nr(sc); f1n <- nf(sc)
  do.call(rbind, lapply(ALLM, function(m) {
    a <- r0[r0$method == m, ]; b <- r1[r1$method == m, ]
    ok <- nrow(a) == 40 && nrow(b) == 40
    any0 <- if (nrow(a)) sum(a$n_calls > 0) else NA; any1 <- if (nrow(b)) sum(b$n_calls > 0) else NA
    d <- if (ok) any1 - any0 else NA
    x <- data.frame(method = m, judged = m %in% JUDGED_E, f0_runs_with_call = any0, eq_runs_with_call = any1, d = d,
                    eq_calls = if (nrow(b)) sum(b$n_calls) else NA, eq_calls_up_in_pool24_heavy = if (nrow(b)) sum(b$calls_up_in_pool24_heavy) else NA,
                    eq_runs_with_call_heavy_B = if (nrow(b)) sum(b$n_calls > 0 & b$pool24_heavy_is_B) else NA,
                    eq_runs_with_call_heavy_A = if (nrow(b)) sum(b$n_calls > 0 & !b$pool24_heavy_is_B) else NA,
                    failed = paste(c(if (m %in% f0n$method) "null_f0", if (m %in% f1n$method) lab), collapse = ","),
                    verdict = if (!ok) "not assessable" else if (d < 3) "holds" else "fails", stringsAsFactors = FALSE)
    x
  }))
}
eq <- e1_table("eq_null_c6_f0.05", "eq_null")
stored <- read.csv(file.path(out, "e1_null.csv"), stringsAsFactors = FALSE)
if (!isTRUE(all.equal(eq, stored, check.attributes = FALSE)))
  stop("Regression: recomputed eq_null E1 table differs from the stored e1_null.csv")
cp <- e1_table("eqcp_null_c6_f0.05", "eqcp_null")

res <- data.frame(method = eq$method, judged_in_E1 = eq$judged, f0_runs_with_call = eq$f0_runs_with_call,
                  eq_runs_with_call = eq$eq_runs_with_call, d_eq = eq$d, E1_verdict_8.3 = eq$verdict,
                  cp_runs_with_call = cp$eq_runs_with_call, d_cp = cp$d,
                  control_rule = ifelse(cp$verdict == "not assessable", cp$verdict, paste(cp$verdict, "(control; not judged)")),
                  cp_calls = cp$eq_calls, cp_calls_up_in_pool24_heavy = cp$eq_calls_up_in_pool24_heavy,
                  cp_runs_with_call_heavy_B = cp$eq_runs_with_call_heavy_B, cp_runs_with_call_heavy_A = cp$eq_runs_with_call_heavy_A,
                  eq_calls = eq$eq_calls, eq_calls_up_in_pool24_heavy = eq$eq_calls_up_in_pool24_heavy,
                  failed = mapply(function(x, y) paste(unique(setdiff(c(strsplit(x, ",")[[1]], strsplit(y, ",")[[1]]), "")), collapse = ","),
                                  eq$failed, cp$failed), stringsAsFactors = FALSE, check.names = FALSE)
save_atomic(res, file.path(out, "e1_control.csv"), write.csv, row.names = FALSE)
pr <- function(x) capture.output(print(x, row.names = FALSE))
txt <- c(sprintf("# E1 table with the common-profile control (%s UTC)", format(Sys.time(), tz = "UTC")),
         "Runs with any call of 40 (10 null splits x 4 types); d = version - null_f0; eq columns recomputed = stored e1_null.csv.",
         "control_rule: E1's d rule applied to the control, descriptive (the frozen design judges E1 on eq_null only).", "",
         pr(res[, 1:13]), "", "Done.")
save_atomic(txt, file.path(out, "e1_control_summary.txt"), writeLines)
cat(txt, sep = "\n")
