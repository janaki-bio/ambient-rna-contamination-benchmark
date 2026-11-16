# 04zl_soupx_prior_check.R
# Phase 4 review follow-up (2026-10-21; read-only, post hoc): sensitivity of
# SoupX automatic (autoEstCont) rho to its prior, on the 4 Tal1 samples
# (Phase 3) and on the 11 Phase 4 samples at f0 (seed 1) and on the base
# data (null_f0). Same soup profile route and clusters as the original runs
# (02_soupx_comparison.R: celltype.mapped; 04_methods_sample.R: atlas cell
# types, NA -> "unlabelled"). Only rho is estimated; no adjustCounts.
#
# SoupX 1.6.2 autoEstCont: the prior is Gamma(k, theta) with mode priorRho
# (default 0.05) and k, theta set from priorRhoStdDev (default 0.10); each
# marker-cluster estimate gets the posterior Gamma(k + obs, theta / (1 +
# theta exp)); rhoEst = argmax over rho in [0.01, 0.8] of the mean
# posterior. As priorRhoStdDev grows, k -> 1 and theta -> Inf, so the
# prior becomes flat (sd 10: k - 1 = 2.5e-9). Runs autoEstCont at
# priorRhoStdDev 0.10 (default; must equal the stored rho, else stop),
# 0.30, 1 and 10, and computes the exact flat-prior limit from the same fit
# table (mean over estimates of Gamma(1 + obs, 1 / exp) density, same rho
# grid and contaminationRange).
#
# MODE=tal1 SAMPLE=<1-4>   (needs the cache; loads the Tal1 raw droplets)
# MODE=sim SCENARIO=<f0 | null_f0> SEED=<k | 0> SAMPLE=<s>
# Output: results/checks/04zl_soupx_prior/<tag>.csv
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache \
#     -e MODE=tal1 -e SAMPLE=1 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/checks/04zl_soupx_prior_check.R

if (!file.exists(".project-root")) stop("Run this script from the project root.")
suppressPackageStartupMessages({ library(SoupX); library(Matrix) })
mode <- Sys.getenv("MODE"); s <- as.integer(Sys.getenv("SAMPLE"))
out_dir <- "results/checks/04zl_soupx_prior"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
SDS <- c(0.10, 0.30, 1, 10)

if (mode == "tal1") {
  suppressPackageStartupMessages({ library(MouseGastrulationData); library(scuttle) })
  source("analysis/soupx_helpers.R")
  f <- readRDS(sprintf("data/intermediate/03_soupx/sample%d_filtered.rds", s))
  toc <- f$toc; meta <- f$meta; rm(f)
  raw <- Tal1ChimeraData(type = "raw", samples = s)[[1]]
  raw_names <- uniquifyFeatureNames(rowData(raw)$ENSEMBL, rowData(raw)$SYMBOL)
  stopifnot(identical(raw_names, rownames(toc)), all(colnames(toc) %in% colnames(raw)))
  tod <- counts(raw); rownames(tod) <- raw_names; rm(raw, raw_names)
  n_umi <- Matrix::colSums(tod); tod <- tod[, n_umi > 0]; rm(n_umi)
  soup <- soup_profile(tod); rm(tod); invisible(gc())
  sc <- soupx_channel(toc, soup); rm(soup)
  sc <- setClusters(sc, setNames(as.character(meta$celltype.mapped), colnames(toc)))
  st <- read.csv("results/03_soupx/contamination_fraction.csv")
  stored <- st$rho[st$sample == s & st$method == "soupx_auto"]
  tag <- sprintf("tal1_sample%d", s); scenario <- "tal1"; seed <- NA
} else if (mode == "sim") {
  source("analysis/sim_helpers.R"); source("analysis/04_de_helpers.R"); source("analysis/04_method_helpers.R")
  check_root()
  scenario <- Sys.getenv("SCENARIO"); seed <- as.integer(Sys.getenv("SEED"))
  genes <- readRDS(shared_file())$genes
  d <- load_sim_sample(if (seed == 0) NA else seed, scenario, s)
  cells <- d$cells; noncell <- d$noncell; cell_meta <- d$cell_meta; rm(d)
  rownames(cells) <- rownames(noncell) <- genes$ensembl
  soup <- soup_profile_split(cells, noncell); rm(noncell); invisible(gc())
  clusters <- ifelse(is.na(cell_meta$celltype), "unlabelled", cell_meta$celltype)
  sc <- soupx_channel(cells, soup); rm(soup)
  sc <- setClusters(sc, setNames(clusters, colnames(cells)))
  stored <- read.csv(sprintf("results/04_methods/seed%d/%s/sample%d.csv", seed, scenario, s))$soupx_rho
  tag <- sprintf("%s_seed%d_sample%d", scenario, seed, s)
} else stop("MODE must be tal1 or sim.")

rows <- list(); fit_dd <- NULL
for (sd in SDS) {
  a <- tryCatch(autoEstCont(sc, priorRhoStdDev = sd, doPlot = FALSE, verbose = FALSE, forceAccept = TRUE),
                error = function(e) e)
  if (inherits(a, "error")) {
    rows[[length(rows) + 1]] <- data.frame(prior = sprintf("sd %g", sd), rhoEst = NA, fwhm_lo = NA, fwhm_hi = NA,
                                           error = conditionMessage(a))
    next
  }
  if (sd == 0.10) {
    if (!isTRUE(all.equal(a$fit$rhoEst, stored))) stop("Default-prior rho ", a$fit$rhoEst, " differs from stored ", stored)
    fit_dd <- a$fit$dd
  }
  rows[[length(rows) + 1]] <- data.frame(prior = sprintf("sd %g", sd), rhoEst = a$fit$rhoEst,
                                         fwhm_lo = a$fit$rhoFWHM[1], fwhm_hi = a$fit$rhoFWHM[2], error = "")
}
# Flat-prior limit from the default fit's table (marker selection does not depend on the prior).
probes <- seq(0, 1, 0.001)
use <- fit_dd[fit_dd$useEst, ]
post <- sapply(probes, function(e) mean(dgamma(e, 1 + use$obsCnt, scale = 1 / use$expCnt)))
w <- which(probes >= 0.01 & probes <= 0.8)
rows[[length(rows) + 1]] <- data.frame(prior = "flat (limit)", rhoEst = probes[w][which.max(post[w])],
                                       fwhm_lo = min(probes[w][post[w] >= max(post[w]) / 2]),
                                       fwhm_hi = max(probes[w][post[w] >= max(post[w]) / 2]), error = "")
# Same, unrestricted to [0, 1] (contaminationRange not applied).
rows[[length(rows) + 1]] <- data.frame(prior = "flat, rho in [0, 1]", rhoEst = probes[which.max(post)],
                                       fwhm_lo = NA, fwhm_hi = NA, error = "")
out <- cbind(data.frame(mode = mode, scenario = scenario, seed = seed, sample = s, stored_rho = stored,
                        n_estimates_used = nrow(use)), do.call(rbind, rows))
write.csv(out, file.path(out_dir, paste0(tag, ".csv")), row.names = FALSE)
print(out)
cat("Done.\n")
