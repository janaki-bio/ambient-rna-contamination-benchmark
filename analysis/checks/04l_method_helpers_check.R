# 04l_method_helpers_check.R
# Phase 4, Step 4.4: the one-pass profiles in analysis/04_method_helpers.R,
# computed from cells and non-cell droplets without binding them, equal the
# stock computations on the bound raw matrix:
#   soup_profile_split()  vs soup_profile(cbind(cells, noncell))
#                         (soupx_helpers.R; identical to SoupX's
#                         estimateSoup(), check 03a), counts and nDropUMIs;
#   ambient_empty_split() vs DropletUtils::ambientProfileEmpty(
#                         cbind(cells, noncell), good.turing = FALSE,
#                         round = FALSE) (Phase 2 call).
# SEED, SCENARIO, SAMPLE as in 04_methods_sample.R (one sample per
# process). Run on seed 1: f0 sample 37 (native droplets) and c6_f0.10
# sample 33 (a group B scenario file with added soup).
# Output: results/checks/04l_method_helpers/seed<k>_<scenario>_sample<N>.csv
#
#   docker run --rm --name ambient-chk --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp -e SEED=1 -e SCENARIO=f0 -e SAMPLE=37 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.2 Rscript analysis/checks/04l_method_helpers_check.R

source("analysis/sim_helpers.R")
source("analysis/04_de_helpers.R")
source("analysis/04_method_helpers.R")
check_root()
seed <- as.integer(Sys.getenv("SEED"))
scenario <- Sys.getenv("SCENARIO")
s <- as.integer(Sys.getenv("SAMPLE"))
out_dir <- "results/checks/04l_method_helpers"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
genes <- readRDS(shared_file())$genes
d <- load_sim_sample(seed, scenario, s)
rownames(d$cells) <- rownames(d$noncell) <- genes$ensembl

sx_split <- soup_profile_split(d$cells, d$noncell)
os_split <- ambient_empty_split(d$cells, d$noncell)
raw <- cbind(d$cells, d$noncell)
rm(d)
invisible(gc())
sx_stock <- soup_profile(raw)
os_stock <- DropletUtils::ambientProfileEmpty(raw, good.turing = FALSE, round = FALSE)

res <- data.frame(
  seed = seed, scenario = scenario, sample = s, droplets = ncol(raw),
  soupx_counts_identical = identical(sx_split$profile$counts, sx_stock$profile$counts),
  soupx_est_identical = identical(sx_split$profile$est, sx_stock$profile$est),
  soupx_ndrop_identical = identical(unname(sx_split$nDropUMIs), unname(sx_stock$nDropUMIs)),
  soupx_umis = sum(sx_split$profile$counts),
  osca_identical = identical(os_split, unname(as.numeric(os_stock))),
  osca_max_abs_diff = max(abs(os_split - as.numeric(os_stock))),
  osca_umis = sum(os_split))
res$pass <- res$soupx_counts_identical && res$soupx_est_identical && res$soupx_ndrop_identical &&
  res$osca_max_abs_diff == 0
write.csv(res, file.path(out_dir, sprintf("seed%d_%s_sample%d.csv", seed, scenario, s)), row.names = FALSE)
print(res, row.names = FALSE)
if (!res$pass) quit(save = "no", status = 1)
cat("Done.\n")
