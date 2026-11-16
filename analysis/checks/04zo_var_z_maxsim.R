# 04zo_var_z_maxsim.R
# Phase 4 review follow-up (2026-10-21; read-only, post hoc): probability
# of max |var_z| >= 4.28 over the 196 group B variance tests of 04k
# (Phase 4 known exception 1: seed 3, c1_f0.02, sample 36, var_z 4.28), by
# simulating the actual statistic rather than its normal approximation.
#
# The 04k statistic (04k_sim_checks.R): per group B sample x scenario x
# seed row, A_c = added counts of the row's n cells, drawn rpois(n, mu)
# with one mu for all cells; var_z = (var(A_c) / mean(A_c) - 1) / se_var,
# se_var = sqrt(2 / (n - 1) + 1 / (n mu)); stored rounded to 2 decimals.
# The 196 (n, mu) pairs are read from results/checks/04k_sim_checks/
# seed*/*.csv (group B rows with var_z). Each replicate redraws all 196
# rows independently and records max |var_z| and max var_z (unrounded);
# exceedance of 4.28 is counted as unrounded >= 4.275 (rounds to >= 4.28).
#
# MODE=sim CHUNK=<i> REPS=<r>  -> results/checks/04zo_var_z_maxsim/chunk<i>.rds
#   (RNG seed 20261021 + i)
# MODE=summary                 -> summary.txt: simulated P(max |z| >= 4.28),
#   P(max z >= 4.28) with binomial 95% CIs; the normal approximation
#   1 - (1 - 2 (1 - pnorm(4.275)))^196 (and one-sided); the per-row
#   chi-square approximation ((n - 1) var / mean ~ chi2(n - 1)) for
#   comparison; the observed max and the pre-specified sum(var_z^2) check.
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp -e MODE=sim -e CHUNK=1 -e REPS=5000 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/checks/04zo_var_z_maxsim.R

if (!file.exists(".project-root")) stop("Run this script from the project root.")
out_dir <- "results/checks/04zo_var_z_maxsim"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
f <- Sys.glob("results/checks/04k_sim_checks/seed*/*.csv")
rows <- do.call(rbind, lapply(f, function(x) {
  r <- read.csv(x, stringsAsFactors = FALSE)
  if (!all(c("var_z", "group") %in% names(r))) return(NULL)
  r <- r[r$group == "B" & !is.na(r$var_z), c("seed", "layer", "sample", "n_cells", "mu", "var_z")]
  if (nrow(r)) r else NULL
}))
if (nrow(rows) != 196) stop("Expected 196 group B var_z rows, found ", nrow(rows))
THR <- 4.275
mode <- Sys.getenv("MODE")

if (mode == "sim") {
  i <- as.integer(Sys.getenv("CHUNK")); reps <- as.integer(Sys.getenv("REPS"))
  set.seed(20261021 + i)
  n <- rows$n_cells; mu <- rows$mu; se <- sqrt(2 / (n - 1) + 1 / (n * mu))
  t0 <- Sys.time()
  res <- t(vapply(seq_len(reps), function(b) {
    z <- vapply(seq_along(n), function(j) { a <- rpois(n[j], mu[j]); (var(a) / mean(a) - 1) / se[j] }, numeric(1))
    c(max_abs = max(abs(z)), max = max(z), sum_z2 = sum(z^2))
  }, numeric(3)))
  saveRDS(list(chunk = i, reps = reps, seed = 20261021 + i, res = res), file.path(out_dir, sprintf("chunk%d.rds", i)))
  cat(sprintf("chunk %d: %d reps in %.0f s; max|z| >= 4.28 in %d\n", i, reps,
              as.numeric(difftime(Sys.time(), t0, units = "secs")), sum(res[, "max_abs"] >= THR)))
} else if (mode == "summary") {
  ch <- lapply(Sys.glob(file.path(out_dir, "chunk*.rds")), readRDS)
  res <- do.call(rbind, lapply(ch, `[[`, "res"))
  N <- nrow(res)
  ci <- function(k) sprintf("%.4f (%d / %d; 95%% CI %.4f-%.4f)", k / N, k, N, binom.test(k, N)$conf.int[1], binom.test(k, N)$conf.int[2])
  k_abs <- sum(res[, "max_abs"] >= THR); k_up <- sum(res[, "max"] >= THR)
  p1 <- 2 * pnorm(-THR); p1u <- pnorm(-THR)
  # chi-square approximation per row: (n - 1) R ~ chi2(n - 1), R = var / mean; z >= THR <=> R >= 1 + THR se.
  n <- rows$n_cells; mu <- rows$mu; se <- sqrt(2 / (n - 1) + 1 / (n * mu))
  pu <- pchisq((n - 1) * (1 + THR * se), n - 1, lower.tail = FALSE)
  pl <- pchisq((n - 1) * (1 - THR * se), n - 1)
  txt <- c(sprintf("# Max |var_z| over the 196 group B variance tests of 04k (%s UTC)", format(Sys.time(), tz = "UTC")),
           sprintf("Rows: %d (seeds %s); n cells %d-%d; mu %.1f-%.1f. Observed max |var_z| %.2f (seed 3, c1_f0.02, sample 36); observed sum(var_z^2) %.1f.",
                   nrow(rows), paste(sort(unique(rows$seed)), collapse = ","), min(n), max(n), min(mu), max(mu),
                   max(abs(rows$var_z)), sum(rows$var_z^2)),
           sprintf("Simulation: %d replicates in %d chunks (RNG seeds %s); exceedance = unrounded >= %.3f.", N, length(ch),
                   paste(sapply(ch, `[[`, "seed"), collapse = ", "), THR),
           "", "P(max |var_z| >= 4.28 over 196 tests):",
           sprintf("  simulated (actual statistic): %s", ci(k_abs)),
           sprintf("  normal approximation: %.4f", 1 - (1 - p1)^196),
           sprintf("  chi-square approximation per row: %.4f", 1 - prod(1 - (pu + pl))),
           "", "P(max var_z >= 4.28, upper tail only):",
           sprintf("  simulated: %s", ci(k_up)),
           sprintf("  normal approximation: %.4f", 1 - (1 - p1u)^196),
           sprintf("  chi-square approximation per row: %.4f", 1 - prod(1 - pu)),
           "", sprintf("Simulated max |var_z|: median %.2f; 95th / 99th percentile %.2f / %.2f.",
                       median(res[, "max_abs"]), quantile(res[, "max_abs"], 0.95), quantile(res[, "max_abs"], 0.99)),
           sprintf("Pre-specified rule check: P(sum(var_z^2) >= observed %.1f) simulated %s; chi-square(196) p = %.3f.",
                   sum(rows$var_z^2), ci(sum(res[, "sum_z2"] >= sum(rows$var_z^2))),
                   pchisq(sum(rows$var_z^2), 196, lower.tail = FALSE)),
           "", "Done.")
  writeLines(txt, file.path(out_dir, "summary.txt")); cat(txt, sep = "\n")
} else stop("MODE must be sim or summary.")
