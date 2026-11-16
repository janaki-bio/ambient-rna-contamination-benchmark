# verify_base_checks.R
# Final step of scripts/reproduce_seed.sh. 04_sim_prepare.R compares the base
# data with check 04e (empty-droplet window, t and median library per
# sample) and check 04c (balanced splits) only when those reference files
# exist, and prints nothing when the comparison passes. This script repeats
# both comparisons on the finished base data, with the same rules, and
# fails if a reference file is missing or any value differs.
# Run in the container from the project root (run_steps.sh does this).

source("analysis/sim_helpers.R")
check_root()

# 04e: window, t and median library per sample (04_sim_prepare.R, per sample).
bad <- character()
for (s in SIM$samples) {
  c04e <- sprintf("results/checks/04e_empty_droplet_rho/atlas_sample%d.csv", s)
  if (!file.exists(c04e)) stop("Missing ", c04e, ": the 04e comparison cannot have run.")
  ref <- read.csv(c04e)
  m <- readRDS(vectors_file(s))$meta
  if (!isTRUE(all.equal(c(m$win_lo, m$win_hi, m$t, m$med_L), c(ref$win_lo, ref$win_hi, ref$t_typical, ref$lib_median))))
    bad <- c(bad, as.character(s))
}
if (length(bad)) stop("Window / t / median library differ from check 04e for sample(s) ", paste(bad, collapse = ", "))
cat(sprintf("04e comparison: %d of %d samples match (window, t, median library).\n",
            length(SIM$samples), length(SIM$samples)))

# 04c: balanced splits (04_sim_prepare.R, SAMPLE=shared).
c04 <- "results/checks/04c_design_rank/splits_primary.csv"
if (!file.exists(c04)) stop("Missing ", c04, ": the 04c comparison cannot have run.")
splits <- readRDS(shared_file())$splits
if (length(splits) != 36) stop("Expected 36 balanced splits, found ", length(splits))
sp <- read.csv(c04, stringsAsFactors = FALSE)
sp <- sp[sp$batch_balanced, ]
key <- function(x) paste(sort(as.integer(x)), collapse = ",")
ours <- sort(vapply(splits, key, ""))
theirs <- sort(c(vapply(strsplit(sp$group_A, ","), key, ""), vapply(strsplit(sp$group_B, ","), key, "")))
if (!all(ours %in% theirs)) stop("Splits differ from check 04c.")
cat(sprintf("04c comparison: %d of %d balanced splits found in check 04c.\n", length(ours), length(ours)))
cat("Done.\n")
