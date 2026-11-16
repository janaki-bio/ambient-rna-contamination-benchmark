# 03c_soupx_soup_hb_spread_check.R
# Phase 3 check: are low-RNA red blood cells counted as soup, inflating the
# soup hemoglobin (Hb) fraction and pushing the Hb-guided rho down (the KO
# samples' rho is ~10x below the auto estimate; see 03b)?
# 1. How concentrated soup Hb is: share of soup Hb UMIs from the top 1% and
#    top 10% of soup droplets (0 < UMIs < 100) ranked by Hb fraction, and from
#    "RBC-like" droplets (>= 5 Hb UMIs and Hb >= 50% of the droplet). Soup
#    droplets have few UMIs, so most have zero Hb even if Hb were spread
#    evenly; each observed share is compared with a null where every
#    droplet's Hb is Binomial(droplet UMIs, soup Hb fraction), seeded.
# 2. Soup Hb fraction and Hb-guided rho with the default soup range (0-100
#    UMIs) and a narrower one (0-10 UMIs), each run through the same SoupX
#    calls as 02_soupx_comparison.R, plus rho with the default run's cells
#    held fixed (so only the soup profile changes).
#
# Needs data/intermediate/03_soupx/sample<N>_filtered.rds. Run from the
# project root:
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.2 Rscript analysis/checks/03c_soupx_soup_hb_spread_check.R
#
# Output: results/checks/03c_soupx_soup_hb_spread_check.txt and
# results/checks/03c_soup_hb_spread.csv, results/checks/03c_soup_range_rho.csv

if (!file.exists(".project-root")) {
  stop("Run this script from the project root.")
}
if (!nzchar(Sys.getenv("EXPERIMENT_HUB_CACHE"))) {
  stop("Set EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache ",
       "(see the docker run command at the top of this script).")
}
int_dir <- file.path("data", "intermediate", "03_soupx")
out_dir <- file.path("results", "checks")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
con <- file(file.path(out_dir, "03c_soupx_soup_hb_spread_check.txt"), open = "wt")
sink(con, split = TRUE)
cat("Soup hemoglobin spread check:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n\n")

suppressPackageStartupMessages({
  library(MouseGastrulationData)
  library(scuttle)
  library(SoupX)
  library(Matrix)
})
source(file.path("analysis", "soupx_helpers.R"))
options(width = 200)
seed <- 20260927

# Share of total Hb UMIs from the top `q` fraction of droplets ranked by Hb
# fraction (ties broken by Hb UMIs, then by droplet order).
top_share <- function(hb, n, q) {
  o <- order(-(hb / n), -hb)
  k <- ceiling(q * length(hb))
  sum(hb[o[seq_len(k)]]) / sum(hb)
}
rbc_like <- function(hb, n) hb >= 5 & hb / n >= 0.5

spread <- list()
ranges <- list()
for (s in 1:4) {
  f <- readRDS(file.path(int_dir, sprintf("sample%d_filtered.rds", s)))
  toc <- f$toc
  meta <- f$meta
  rm(f)
  hb.genes <- grep("^Hb[ab]-", rownames(toc), value = TRUE)
  tomato <- unique(meta$tomato)

  raw <- Tal1ChimeraData(type = "raw", samples = s)[[1]]
  raw_names <- uniquifyFeatureNames(rowData(raw)$ENSEMBL, rowData(raw)$SYMBOL)
  stopifnot(identical(raw_names, rownames(toc)))
  tod <- counts(raw)
  rownames(tod) <- raw_names
  rm(raw, raw_names)
  tod <- tod[, Matrix::colSums(tod) > 0]

  # ---- 1. Spread of Hb across soup droplets ----
  n_all <- Matrix::colSums(tod)
  hb_all <- Matrix::colSums(tod[hb.genes, , drop = FALSE])
  soup_w <- n_all > 0 & n_all < 100
  n <- n_all[soup_w]
  hb <- hb_all[soup_w]
  p_soup <- sum(hb) / sum(n)
  set.seed(seed + s)
  hb_null <- rbinom(length(n), n, p_soup)
  rbc <- rbc_like(hb, n)
  rbc_null <- rbc_like(hb_null, n)
  spread[[s]] <- data.frame(
    sample = s, tomato = tomato,
    soup_droplets = length(n), soup_umis = sum(n), soup_hb_umis = sum(hb),
    soup_hb_frac = p_soup,
    droplets_with_hb = sum(hb > 0), droplets_with_hb_null = sum(hb_null > 0),
    top1pct_share = top_share(hb, n, 0.01),
    top1pct_share_null = top_share(hb_null, n, 0.01),
    top10pct_share = top_share(hb, n, 0.10),
    top10pct_share_null = top_share(hb_null, n, 0.10),
    rbc_like_droplets = sum(rbc), rbc_like_droplets_null = sum(rbc_null),
    rbc_like_hb_share = sum(hb[rbc]) / sum(hb),
    rbc_like_hb_share_null = sum(hb_null[rbc_null]) / sum(hb_null),
    rbc_like_median_umis = if (any(rbc)) median(n[rbc]) else NA,
    soup_lt10_droplets = sum(n < 10),
    soup_lt10_hb_frac = sum(hb[n < 10]) / sum(n[n < 10]))
  rm(n_all, hb_all, soup_w, n, hb, hb_null, rbc, rbc_null)

  # ---- 2. Hb-guided rho, soup range 0-100 vs 0-10 ----
  clusters <- setNames(as.character(meta$celltype.mapped), colnames(toc))
  soups <- list(`0-100` = soup_profile(tod, c(0, 100)),
                `0-10` = soup_profile(tod, c(0, 10)))
  rm(tod)
  invisible(gc())
  used_default <- NULL
  for (r in names(soups)) {
    sc <- setClusters(soupx_channel(toc, soups[[r]]), clusters)
    use <- estimateNonExpressingCells(sc, nonExpressedGeneList = list(HB = hb.genes),
                                      clusters = clusters)
    sc.hb <- calculateContaminationFraction(sc, list(HB = hb.genes),
                                            useToEst = use, verbose = FALSE)
    used <- rownames(use)[use[, "HB"]]
    if (is.null(used_default)) used_default <- used
    soup_frac <- sum(sc$soupProfile[hb.genes, "est"])
    hb_used_default <- sum(toc[hb.genes, used_default])
    ranges[[length(ranges) + 1]] <- data.frame(
      sample = s, tomato = tomato, soup_range = r,
      soup_droplets = sum(soups[[r]]$nDropUMIs > as.numeric(sub("-.*", "", r)) &
                          soups[[r]]$nDropUMIs < as.numeric(sub(".*-", "", r))),
      soup_umis = sum(sc$soupProfile$counts),
      soup_hb_frac = soup_frac,
      cells_used = length(used),
      rho_hb = unique(sc.hb$metaData$rho),
      rho_low = unique(sc.hb$metaData$rhoLow),
      rho_high = unique(sc.hb$metaData$rhoHigh),
      rho_hb_default_cells = hb_used_default /
        sum(sc$metaData[used_default, "nUMIs"] * soup_frac),
      clusters_excluded = paste(sort(unique(clusters[!use[, "HB"]])), collapse = "; "))
    rm(sc, sc.hb, use)
  }
  rm(soups, toc, meta)
  invisible(gc())
  cat("Sample", s, "done\n")
}
spread <- do.call(rbind, spread)
ranges <- do.call(rbind, ranges)
write.csv(spread, file.path(out_dir, "03c_soup_hb_spread.csv"), row.names = FALSE)
write.csv(ranges, file.path(out_dir, "03c_soup_range_rho.csv"), row.names = FALSE)

cat("\n## 1. Spread of Hb across soup droplets (0 < UMIs < 100); *_null = Binomial null\n")
print(t(spread))
cat("\n## 2. Hb-guided rho by soup range\n")
print(ranges[, setdiff(names(ranges), "clusters_excluded")], row.names = FALSE)
cat("\nClusters excluded:\n")
print(ranges[, c("sample", "soup_range", "clusters_excluded")], row.names = FALSE)

cat("\n")
print(sessionInfo())
sink()
close(con)
