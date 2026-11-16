# 04o_pool24_hb_soup_check.R
# Phase 4, Step 4.4: does SoupX's default-range soup carry a lower Hb share
# than the empty-droplet peak window in pool 24 (samples 33, 34, 35), which
# would inflate SoupX marker-guided rho there (seed 1, c6_f0.10: 0.31 for
# 33 / 34 vs 0.11-0.12 for the other group B samples)? Reads existing
# files only (load_sim_sample()); no simulation.
# Per sample: Hb (^Hb[ab]-, the marker set) share of
#   - the SoupX default-range soup (droplets with 0 < UMIs < 100, cells and
#     non-cell droplets, as soup_profile_split());
#   - the peak-window soup: non-cell droplets in the 04e window
#     [ceil(mode / 2), floor(2 mode)], recomputed with empty_window() on the
#     loaded droplets (at f > 0 the peak moves by about 1 + k).
# SEED, SCENARIO, SAMPLE; one sample per process. Reference samples 24
# and 37 (not pool 24) are run alongside.
# Output: results/checks/04o_pool24_hb_soup/seed<k>_<scenario>_sample<N>.csv
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp -e SEED=1 -e SCENARIO=f0 -e SAMPLE=33 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.3 Rscript analysis/checks/04o_pool24_hb_soup_check.R

source("analysis/sim_helpers.R")
source("analysis/04_de_helpers.R")
source("analysis/04_method_helpers.R")
check_root()
seed <- as.integer(Sys.getenv("SEED"))
scenario <- Sys.getenv("SCENARIO")
s <- as.integer(Sys.getenv("SAMPLE"))
out_dir <- "results/checks/04o_pool24_hb_soup"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
genes <- readRDS(shared_file())$genes
hb <- as.numeric(seq_len(nrow(genes)) %in% hb_marker_index(genes$symbol))
plan <- readRDS(plan_file(seed))
d <- load_sim_sample(seed, scenario, s)

soup <- soup_profile_split(d$cells, d$noncell)
n_nc <- Matrix::colSums(d$noncell)
win <- empty_window(n_nc)
peak <- as.vector(d$noncell %*% as.numeric(win$in_window))
meth <- file.path("results/04_methods", sprintf("seed%d", seed), scenario, sprintf("sample%d.csv", s))
m <- if (file.exists(meth)) read.csv(meth) else NULL
res <- data.frame(seed = seed, scenario = scenario, sample = s, group = if (s %in% plan$group_B) "B" else "A",
                  pool = readRDS(shared_file())$meta$pool[readRDS(shared_file())$meta$sample == s],
                  default_umis = sum(soup$profile$counts),
                  default_hb_share = sum(soup$profile$counts * hb) / sum(soup$profile$counts),
                  window_lo = win$lo, window_hi = win$hi, window_bc = sum(win$in_window), window_umis = sum(peak),
                  window_hb_share = sum(peak * hb) / sum(peak),
                  soupx_hb_rho = if (is.null(m)) NA else m$soupx_hb_rho,
                  soupx_auto_rho = if (is.null(m)) NA else m$soupx_rho)
res$ratio_default_to_window <- res$default_hb_share / res$window_hb_share
write.csv(res, file.path(out_dir, sprintf("seed%d_%s_sample%d.csv", seed, scenario, s)), row.names = FALSE)
print(res, row.names = FALSE)
cat("Done.\n")
