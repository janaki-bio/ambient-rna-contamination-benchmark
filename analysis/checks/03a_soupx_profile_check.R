# 03a_soupx_profile_check.R
# Phase 3 check: our one-pass soup profile (analysis/soupx_helpers.R) gives
# the same SoupChannel as stock SoupX (SoupChannel(calcSoupProfile = TRUE)),
# and the same downstream rho and corrected counts. Stock SoupX cannot run on
# a full 679k-droplet sample under the 10 GiB cap, so the comparison uses a
# seeded random subset of 100,000 of sample 1's non-empty droplets.
# Evidence for the decision to use soupx_helpers.R in 02_soupx_comparison.R.
#
# Needs data/intermediate/03_soupx/sample1_filtered.rds from
# analysis/02a_split_samples.R. Run from the project root:
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.2 Rscript analysis/checks/03a_soupx_profile_check.R
#
# Output: results/checks/03a_soupx_profile_check.txt

if (!file.exists(".project-root")) {
  stop("Run this script from the project root.")
}
if (!nzchar(Sys.getenv("EXPERIMENT_HUB_CACHE"))) {
  stop("Set EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache ",
       "(see the docker run command at the top of this script).")
}
out_dir <- file.path("results", "checks")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
con <- file(file.path(out_dir, "03a_soupx_profile_check.txt"), open = "wt")
sink(con, split = TRUE)
cat("SoupX soup profile check:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n\n")

suppressPackageStartupMessages({
  library(MouseGastrulationData); library(scuttle); library(SoupX); library(Matrix)
})
source(file.path("analysis", "soupx_helpers.R"))
int_dir <- file.path("data", "intermediate", "03_soupx")
cat("SoupX", as.character(packageVersion("SoupX")), "\n")
f <- readRDS(file.path(int_dir, "sample1_filtered.rds")); toc <- f$toc; meta <- f$meta; rm(f)

raw <- Tal1ChimeraData(type = "raw", samples = 1)[[1]]
raw_names <- uniquifyFeatureNames(rowData(raw)$ENSEMBL, rowData(raw)$SYMBOL)
stopifnot(identical(raw_names, rownames(toc)))
tod <- counts(raw); rownames(tod) <- raw_names; rm(raw); cat("tod class:", class(tod), "\n")
n_umi <- colSums(tod); tod <- tod[, n_umi > 0]; rm(n_umi)

set.seed(20260927)
keep <- sort(sample(ncol(tod), 100000))
tod_sub <- tod[, keep]; rm(tod); invisible(gc())
nd <- colSums(tod_sub)
cat(sprintf("Subset: %d droplets, %d with 0 < UMIs < 100, %d cells in subset\n",
            ncol(tod_sub), sum(nd > 0 & nd < 100), sum(colnames(toc) %in% colnames(tod_sub))))

sc_stock <- SoupChannel(tod_sub, toc, calcSoupProfile = TRUE)
sc_ours  <- soupx_channel(toc, soup_profile(tod_sub))

p1 <- sc_stock$soupProfile; p2 <- sc_ours$soupProfile
cat("\nSoup profile, stock vs ours\n")
cat("  identical(profile):      ", identical(p1, p2), "\n")
cat("  same gene order:         ", identical(rownames(p1), rownames(p2)), "\n")
cat("  max |diff| counts:       ", max(abs(p1$counts - p2$counts)), "\n")
cat("  max |diff| est:          ", max(abs(p1$est - p2$est)), "\n")
cat("  max relative diff est:   ", max(abs(p1$est - p2$est) / pmax(p1$est, 1e-300)), "\n")
cat("  total soup UMIs:         ", sum(p1$counts), "vs", sum(p2$counts), "\n")
cat("  identical(nDropUMIs):    ", identical(sc_stock$nDropUMIs, sc_ours$nDropUMIs), "\n")
cat("  object element names:    ", paste(names(sc_stock), collapse = ","), "|", paste(names(sc_ours), collapse = ","), "\n")
cat("  identical(whole object): ", identical(sc_stock, sc_ours), "\n")
cat("  top 5 soup genes (stock):", paste(head(rownames(p1)[order(-p1$est)], 5), collapse = ", "), "\n")

rm(tod_sub, nd, p1, p2)
invisible(gc())

# Downstream, one object at a time (adjustCounts needs ~5 GiB for sample 1's
# cells): run stock, save its corrected matrix to a temp file, free it, then
# run ours and compare.
cl <- setNames(as.character(meta$celltype.mapped), colnames(toc))
cat("\nDownstream (autoEstCont + adjustCounts, same seed)\n")
a1 <- autoEstCont(setClusters(sc_stock, cl), doPlot = FALSE, verbose = FALSE)
rm(sc_stock)
rho1 <- unique(a1$metaData$rho)
set.seed(1); o1 <- adjustCounts(a1, roundToInt = TRUE, verbose = 0)
rm(a1)
tmp_o1 <- tempfile(fileext = ".rds")
saveRDS(o1, tmp_o1)
rm(o1)
invisible(gc())

a2 <- autoEstCont(setClusters(sc_ours, cl), doPlot = FALSE, verbose = FALSE)
rm(sc_ours)
rho2 <- unique(a2$metaData$rho)
set.seed(1); o2 <- adjustCounts(a2, roundToInt = TRUE, verbose = 0)
rm(a2)
invisible(gc())
o1 <- readRDS(tmp_o1)
cat("  rho stock / ours:        ", rho1, "/", rho2, "\n")
cat("  identical(adjusted):     ", identical(o1, o2), "\n")

cat("\n")
print(sessionInfo())
sink()
close(con)
