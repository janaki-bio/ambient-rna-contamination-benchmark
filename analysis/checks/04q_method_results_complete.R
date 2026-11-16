# 04q_method_results_complete.R
# Phase 4, Step 4.5: pre-flight completeness check for the grid DE run
# (added 2026-10-05, after the first grid DE run stopped on seed 1's
# missing method results; docs/decision_log.md, 2026-10-05). Runs before any scoring.
#
# From each seed's plan, lists every expected per-sample method result of
# analysis/04_methods_sample.R:
#   f0 for all 11 samples, and each of the 7 scenarios with f > 0 for the
#   seed's group B samples (group A at f > 0 reuses its f0 result, design
#   section 9, so it is not expected);
# and checks that each data/intermediate/04_methods/seed<k>/<scenario>/
# sample<N>.rds exists. Lists every missing file and exits 1 if any is
# missing; exits 0 otherwise. Existence only: tool failures recorded inside
# a result are handled by 04_methods_de.R.
#
# SEEDS (default "1,2,3,4,5").
#
#   docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.3 Rscript analysis/checks/04q_method_results_complete.R

source("analysis/sim_helpers.R")
check_root()
seeds <- as.integer(strsplit(Sys.getenv("SEEDS", "1,2,3,4,5"), ",")[[1]])
SCEN <- c("c1_f0.02", "c1_f0.05", "c1_f0.10", "c6_f0.02", "c6_f0.05", "c6_f0.10", "c6_f0.20")
invisible(lapply(c("f0", SCEN), scenario_index))
path <- function(k, sc, s) file.path("data/intermediate/04_methods", sprintf("seed%d", k), sc, sprintf("sample%d.rds", s))
exp_rows <- do.call(rbind, lapply(seeds, function(k) {
  plan <- readRDS(plan_file(k))
  rbind(data.frame(seed = k, scenario = "f0", sample = SIM$samples),
        expand.grid(seed = k, scenario = SCEN, sample = plan$group_B, stringsAsFactors = FALSE))
}))
exp_rows$file <- with(exp_rows, path(seed, scenario, sample))
exp_rows$exists <- file.exists(exp_rows$file)
cat(sprintf("Expected method results: %d (seeds %s); present %d; missing %d\n",
            nrow(exp_rows), paste(seeds, collapse = ","), sum(exp_rows$exists), sum(!exp_rows$exists)))
per <- aggregate(cbind(expected = 1, missing = !exists) ~ seed, exp_rows, sum)
print(per, row.names = FALSE)
miss <- exp_rows[!exp_rows$exists, c("seed", "scenario", "sample", "file")]
if (nrow(miss)) {
  cat("\nMISSING:\n")
  print(miss[order(miss$seed, match(miss$scenario, c("f0", SCEN)), miss$sample), ], row.names = FALSE)
  cat("FAIL: method results missing; no scoring.\n")
  quit(save = "no", status = 1)
}
cat("PASS: all expected method results present.\nDone.\n")
