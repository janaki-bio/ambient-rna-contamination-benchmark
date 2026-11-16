# 04zp_tal1_posterior_peaks.R
# Phase 4 review follow-up, part 2 (2026-10-21; read-only, post hoc): shape
# of SoupX automatic's flat-prior posterior over rho in [0, 1] for the four
# Tal1 samples (1, 2 = KO; 3, 4 = WT). Same soup profile route, clusters
# and settings as 04zl_soupx_prior_check.R (MODE=tal1).
#
# SoupX 1.6.2 autoEstCont's posterior is the mean over the marker-cluster
# estimates (fit$dd rows with useEst) of Gamma(k + obs, theta / (1 + theta
# exp)) densities on rhoProbes = seq(0, 1, 0.001). Flat prior = the limit
# k -> 1, theta -> Inf: mean of Gamma(1 + obs, scale 1 / exp). The default
# prior (priorRho 0.05, priorRhoStdDev 0.10) is evaluated too, for the
# plot only. autoEstCont itself restricts the argmax to contaminationRange
# [0.01, 0.8]; here the whole of [0, 1] is reported.
#
# Per sample: every local peak of the flat posterior (grid points higher
# than both neighbours; the end points count if higher than their one
# neighbour), its location and height; the highest peak below 0.01 and the
# highest at or above 0.01, and their height ratio; posterior mass below
# 0.01 and at or above 0.01 (trapezoid on the grid, normalised to 1 over
# [0, 1]). The default-prior autoEstCont rho must equal the stored Phase 3
# value, else stop.
#
# SAMPLE=<1-4>  -> results/checks/04zp_tal1_posterior/sample<s>_{peaks.csv,
#                  mass.csv, posterior.csv, posterior.png}
# SAMPLE=summary -> summary.txt over the four samples.
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache -e SAMPLE=1 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/checks/04zp_tal1_posterior_peaks.R

if (!file.exists(".project-root")) stop("Run this script from the project root.")
out_dir <- "results/checks/04zp_tal1_posterior"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
arg <- Sys.getenv("SAMPLE")

if (arg == "summary") {
  pk <- do.call(rbind, lapply(1:4, function(s) read.csv(file.path(out_dir, sprintf("sample%d_peaks.csv", s)))))
  ms <- do.call(rbind, lapply(1:4, function(s) read.csv(file.path(out_dir, sprintf("sample%d_mass.csv", s)))))
  options(width = 200)
  txt <- c(sprintf("# SoupX automatic, flat-prior posterior over rho in [0, 1], Tal1 samples 1-4 (%s UTC)", format(Sys.time(), tz = "UTC")),
           "", "## Local peaks (all)", capture.output(print(pk, row.names = FALSE)),
           "", "## Below vs at/above 0.01", capture.output(print(ms, row.names = FALSE)), "", "Done.")
  writeLines(txt, file.path(out_dir, "summary.txt")); cat(txt, sep = "\n")
  quit(save = "no")
}

s <- as.integer(arg)
if (!s %in% 1:4) stop("SAMPLE must be 1-4 or summary.")
suppressPackageStartupMessages({ library(SoupX); library(Matrix); library(MouseGastrulationData); library(scuttle) })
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
a <- autoEstCont(sc, doPlot = FALSE, verbose = FALSE)
st <- read.csv("results/03_soupx/contamination_fraction.csv")
stored <- st$rho[st$sample == s & st$method == "soupx_auto"]
if (!isTRUE(all.equal(a$fit$rhoEst, stored))) stop("Default rho ", a$fit$rhoEst, " differs from stored ", stored)
geno <- if (s %in% 1:2) "KO" else "WT"

use <- a$fit$dd[a$fit$dd$useEst, ]
p <- seq(0, 1, 0.001)
flat <- sapply(p, function(e) mean(dgamma(e, 1 + use$obsCnt, scale = 1 / use$expCnt)))
v2 <- (0.10 / 0.05)^2; k <- 1 + v2^-2 / 2 * (1 + sqrt(1 + 4 * v2)); th <- 0.05 / (k - 1)
dflt <- sapply(p, function(e) mean(dgamma(e, k + use$obsCnt, scale = th / (1 + th * use$expCnt))))
stopifnot(isTRUE(all.equal(dflt, a$fit$posterior)))   # same formula as SoupX's own
trap <- function(x, y) sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
Z <- trap(p, flat)
nb <- length(p)
is_pk <- c(flat[1] > flat[2], flat[2:(nb - 1)] > flat[1:(nb - 2)] & flat[2:(nb - 1)] > flat[3:nb], flat[nb] > flat[nb - 1])
pk <- data.frame(sample = s, genotype = geno, rho = p[is_pk], height = flat[is_pk], height_rel_max = flat[is_pk] / max(flat))
lo <- p < 0.01
m_lo <- trap(p[p <= 0.01], flat[p <= 0.01]) / Z
best_lo <- if (any(is_pk & lo)) which(is_pk & lo)[which.max(flat[is_pk & lo])] else NA
best_hi <- which(is_pk & !lo)[which.max(flat[is_pk & !lo])]
ms <- data.frame(sample = s, genotype = geno, n_estimates = nrow(use), stored_rho = stored,
                 peak_below_rho = if (is.na(best_lo)) NA else p[best_lo], peak_below_height = if (is.na(best_lo)) NA else flat[best_lo],
                 peak_inrange_rho = p[best_hi], peak_inrange_height = flat[best_hi],
                 ratio_below_over_inrange = if (is.na(best_lo)) NA else flat[best_lo] / flat[best_hi],
                 higher = if (is.na(best_lo)) "in-range (no peak below 0.01)" else if (flat[best_lo] > flat[best_hi]) "below 0.01" else "in-range",
                 mass_below_0.01 = m_lo, mass_at_or_above_0.01 = 1 - m_lo,
                 global_max_rho = p[which.max(flat)])
write.csv(pk, file.path(out_dir, sprintf("sample%d_peaks.csv", s)), row.names = FALSE)
write.csv(ms, file.path(out_dir, sprintf("sample%d_mass.csv", s)), row.names = FALSE)
write.csv(data.frame(rho = p, flat = flat, flat_normalised = flat / Z, default_prior = dflt),
          file.path(out_dir, sprintf("sample%d_posterior.csv", s)), row.names = FALSE)

png(file.path(out_dir, sprintf("sample%d_posterior.png", s)), width = 1600, height = 700, res = 150)
par(mfrow = c(1, 2), mar = c(4.2, 4.2, 3, 1))
for (xl in list(c(0, 1), c(0, 0.15))) {
  w <- p >= xl[1] & p <= xl[2]
  plot(p[w], flat[w], type = "l", lwd = 2, xlab = "rho", ylab = "posterior (mean density)",
       ylim = c(0, max(c(flat[w], dflt[w]))),
       main = sprintf("Tal1 sample %d (%s), rho in [%g, %g]", s, geno, xl[1], xl[2]))
  lines(p[w], dflt[w], lty = 2, col = "grey40")
  abline(v = 0.01, col = "grey60", lty = 3)
  points(p[is_pk & w], flat[is_pk & w], col = "red", pch = 19)
  legend("topright", bty = "n", cex = 0.8, legend = c("flat prior", "default prior (0.05 +/- 0.10)", "contaminationRange floor 0.01", "local peaks"),
         lty = c(1, 2, 3, NA), pch = c(NA, NA, NA, 19), col = c("black", "grey40", "grey60", "red"))
}
invisible(dev.off())
options(width = 200)
print(pk, row.names = FALSE); print(ms, row.names = FALSE)
cat("Done.\n")
