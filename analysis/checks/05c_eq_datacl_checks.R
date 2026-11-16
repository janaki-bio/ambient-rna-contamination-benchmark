# 05c_eq_datacl_checks.R
# Phase 5 step 3 (docs/decision_log.md, 2026-10-24, uniform feature availability):
# identity checks for the data-cluster method runs on the 55 eq_c6_f0.05
# units (04_methods_sample.R CLUSTERS=data S2_OUT=1 RECORD_TOOL_FAILURES=1).
# Per unit:
#   - cluster-independent parts identical to the stored atlas-cluster run
#     (data/intermediate/04_methods): seed, scenario, sample, group,
#     ambient_osca, soup_range, pb$none;
#   - data clusters identical to those the step-2 signal unit computed
#     (data/intermediate/05_dev/signals, same function and rng_seed(seed, 63, s));
#   - SoupX automatic rhoEst = the signal unit's S1 rhoEst, and the s2
#     per-cluster pseudo-bulks identical to the signal unit's S2 re-run;
#   - the CSV row exists; tool failures listed (recorded, not stopping).
# Output: results/checks/05c_eq_datacl/summary.txt, units.csv.
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/checks/05c_eq_datacl_checks.R

source("analysis/sim_helpers.R")
check_root()
suppressPackageStartupMessages(library(Matrix))
options(width = 200)
K <- "results/checks/05c_eq_datacl"
dir.create(K, recursive = TRUE, showWarnings = FALSE)
lines <- character(); fail <- FALSE
say <- function(ok, ...) { l <- paste0(if (ok) "PASS  " else "FAIL  ", ...); lines <<- c(lines, l); cat(l, "\n"); if (!ok) fail <<- TRUE }
note <- function(...) { l <- paste0(...); lines <<- c(lines, l); cat(l, sep = "\n") }
sc <- "eq_c6_f0.05"
rows <- list()
for (k in 1:5) for (s in SIM$samples) {
  u <- file.path(sprintf("seed%d", k), sc, sprintf("sample%d", s))
  d <- readRDS(file.path("data/intermediate/04b_datacl", paste0(u, ".rds")))
  a <- readRDS(file.path("data/intermediate/04_methods", paste0(u, ".rds")))
  g <- readRDS(file.path("data/intermediate/05_dev/signals", paste0(u, ".rds")))
  csv <- read.csv(file.path("results/04b_datacl", paste0(u, ".csv")))
  ind <- c("seed", "scenario", "sample", "group", "ambient_osca", "soup_range")
  rows[[length(rows) + 1]] <- data.frame(unit = u,
    indep_identical = identical(d[ind], a[ind]) && identical(d$pb$none, a$pb$none),
    clusters_identical = identical(d$clusters$labels, g$clusters$labels),
    rhoEst_identical = isTRUE(d$soupx$ok) && identical(d$soupx$rhoEst, g$s1$rhoEst),
    s2_identical = identical(d$s2, g$s2),
    soupx_hb_ok = csv$soupx_hb_ok, soupx_hb_rho = csv$soupx_hb_rho, soupx_hb_error = csv$soupx_hb_error,
    decontx_ok = csv$decontx_ok, decontx_rho = csv$decontx_rho, decontx_error = csv$decontx_error)
}
x <- do.call(rbind, rows)
write.csv(x, file.path(K, "units.csv"), row.names = FALSE)
note("# eq_c6_f0.05 data-cluster method runs: identity checks (", format(Sys.time(), tz = "UTC"), " UTC)")
say(nrow(x) == 55, "55 / 55 units have rds and CSV")
say(all(x$indep_identical), "cluster-independent parts (ids, ambient_osca, soup_range, pb$none) identical to the atlas run: ", sum(x$indep_identical), " / 55")
say(all(x$clusters_identical), "data clusters identical to the step-2 signal units: ", sum(x$clusters_identical), " / 55")
say(all(x$rhoEst_identical), "SoupX automatic rhoEst identical to the signal units' S1: ", sum(x$rhoEst_identical), " / 55")
say(all(x$s2_identical), "s2 pseudo-bulks identical to the signal units' S2 re-run: ", sum(x$s2_identical), " / 55")
note(sprintf("SoupX marker-guided failures: %d; DecontX failures: %d", sum(!x$soupx_hb_ok), sum(!x$decontx_ok)))
if (any(!x$soupx_hb_ok | !x$decontx_ok)) note(capture.output(print(x[!x$soupx_hb_ok | !x$decontx_ok, c("unit", "soupx_hb_error", "decontx_error")], row.names = FALSE)))
note(sprintf("soupx_hb rho %.3f-%.3f; decontx rho %.3f-%.3f", min(x$soupx_hb_rho, na.rm = TRUE), max(x$soupx_hb_rho, na.rm = TRUE),
             min(x$decontx_rho, na.rm = TRUE), max(x$decontx_rho, na.rm = TRUE)))
writeLines(lines, file.path(K, "summary.txt"))
if (fail) { cat("CHECK FAILED\n"); quit(status = 1) }
cat("Done.\n")
