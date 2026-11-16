# 05a_s1_posterior_check.R
# Phase 5 feasibility check 2 (docs/phase5_design.md, DRAFT; 2026-10-23;
# read-only prototype). Signal S1 (contamination estimates across marker
# sets, full-range posterior) on one matched sample, seed 1 f0, with the
# stored Phase 4b data-derived clusters (04b_datacl, design D settings).
# Purpose: implementation check and runtime / memory only. It does NOT
# look at whether S1 separates anything (that is development).
#
# 1. Implementation check. autoEstCont() (SoupX 1.6.2, default arguments,
#    same soup route and data clusters as the stored 04b_datacl run) must
#    give the stored data-cluster rho, else stop. From its fit table
#    (fit$dd rows with useEst) the posterior is recomputed on rho = 0, 0.001,
#    ..., 1 with
#      default prior: mean of Gamma(k + obs, theta / (1 + theta exp)) - must
#        equal fit$posterior and its argmax on [0.01, 0.8] must equal
#        fit$rhoEst exactly, else stop;
#      flat prior (k -> 1, theta -> Inf): mean of Gamma(1 + obs, 1 / exp) -
#        its argmax on [0.01, 0.8] is compared with fit$rhoEst and the
#        difference recorded (04zl: up to 0.003 with atlas clusters; not a
#        stop), with its global argmax on [0, 1], local peaks and mass below
#        0.01 (the S1 features; written, not interpreted here).
# 2. Data-derived "absent gene" sets (prototype rule, for runtime only):
#    SoupX::quickMarkers(toc, data clusters, N = 10); markers with tfidf >
#    1 and soup expression >= the soup's 0.9 quantile (autoEstCont's
#    filters), Hb genes removed; per cluster its top 5 such markers; the 3
#    clusters with the most such markers (ties: larger summed soup
#    expression) give sets D1-D3. Plus the user-supplied Hb set (^Hb[ab]-).
#    Per set: estimateNonExpressingCells(set, data clusters,
#    maximumContamination = 0.8); per data cluster passing it, obs = summed
#    counts of the set's genes in the cluster's passing cells and exp =
#    summed soup fraction of the set x their UMIs; flat-prior posterior =
#    mean over clusters of Gamma(1 + obs, 1 / exp) on [0, 1]; plus
#    calculateContaminationFraction()'s point estimate (reference).
# Timing per part; memory by scripts/poll_container_memory.sh.
#
# SAMPLE=<s> (seed 1, f0) -> results/checks/05a_s1_posterior/sample<s>_{check,
#   sets, features, posterior}.csv
#
#   docker run --rm --name ambient-05a --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp -e SAMPLE=29 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/checks/05a_s1_posterior_check.R

source("analysis/sim_helpers.R")
source("analysis/04_de_helpers.R")
source("analysis/04_method_helpers.R")
check_root()
suppressPackageStartupMessages({ library(SoupX); library(Matrix) })
options(width = 200)
seed <- 1L; scenario <- "f0"
s <- as.integer(Sys.getenv("SAMPLE"))
if (!s %in% SIM$samples) stop("Set SAMPLE to one of the 11 samples.")
od <- "results/checks/05a_s1_posterior"
dir.create(od, recursive = TRUE, showWarnings = FALSE)
tm <- list(); t_all <- Sys.time()
tick <- function(name, t0) tm[[name]] <<- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)

t0 <- Sys.time()
genes <- readRDS(shared_file())$genes
d <- load_sim_sample(seed, scenario, s)
cells <- d$cells; noncell <- d$noncell; rm(d)
rownames(cells) <- rownames(noncell) <- genes$ensembl
soup <- soup_profile_split(cells, noncell); rm(noncell); invisible(gc())
dc <- readRDS(sprintf("data/intermediate/04b_datacl/seed%d/%s/sample%d.rds", seed, scenario, s))$clusters
if (length(dc$labels) != ncol(cells)) stop("Stored data-cluster labels do not match the cells")
labels <- setNames(dc$labels, colnames(cells))
stored <- read.csv(sprintf("results/04b_datacl/seed%d/%s/sample%d.csv", seed, scenario, s))
tick("load_and_soup", t0)

# ---- 1. Implementation check ----------------------------------------------------
t0 <- Sys.time()
sc <- soupx_channel(cells, soup)
sc <- setClusters(sc, labels)
a <- autoEstCont(sc, doPlot = FALSE, verbose = FALSE)
tick("autoEstCont", t0)
if (!isTRUE(all.equal(a$fit$rhoEst, stored$soupx_rhoEst))) stop("autoEstCont rho ", a$fit$rhoEst, " differs from stored ", stored$soupx_rhoEst)
t0 <- Sys.time()
p <- seq(0, 1, 0.001); inr <- p >= 0.01 & p <= 0.8
use <- a$fit$dd[a$fit$dd$useEst, ]
v2 <- (0.10 / 0.05)^2; k <- 1 + v2^-2 / 2 * (1 + sqrt(1 + 4 * v2)); th <- 0.05 / (k - 1)
dflt <- sapply(p, function(e) mean(dgamma(e, k + use$obsCnt, scale = th / (1 + th * use$expCnt))))
flat <- sapply(p, function(e) mean(dgamma(e, 1 + use$obsCnt, scale = 1 / use$expCnt)))
same_curve <- identical(dflt, a$fit$posterior)
dflt_inrange <- p[inr][which.max(dflt[inr])]
if (!same_curve) stop("Recomputed default-prior posterior differs from fit$posterior (max abs diff ",
                      max(abs(dflt - a$fit$posterior)), ")")
if (dflt_inrange != a$fit$rhoEst) stop("Default-prior in-range argmax ", dflt_inrange, " != rhoEst ", a$fit$rhoEst)
flat_inrange <- p[inr][which.max(flat[inr])]
features <- function(post) {
  trap <- function(x, y) sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
  nb <- length(p)
  is_pk <- c(post[1] > post[2], post[2:(nb - 1)] > post[1:(nb - 2)] & post[2:(nb - 1)] > post[3:nb], post[nb] > post[nb - 1])
  ord <- order(-post[is_pk])
  pk_rho <- p[is_pk][ord]; pk_h <- post[is_pk][ord]
  data.frame(global_max_rho = p[which.max(post)], inrange_max_rho = p[inr][which.max(post[inr])],
             n_local_peaks = sum(is_pk), peak2_rho = if (length(pk_rho) > 1) pk_rho[2] else NA,
             peak2_over_peak1 = if (length(pk_h) > 1) pk_h[2] / pk_h[1] else NA,
             mass_below_0.01 = trap(p[p <= 0.01], post[p <= 0.01]) / trap(p, post))
}
check <- data.frame(seed = seed, scenario = scenario, sample = s, n_cells = ncol(cells), n_clusters = dc$n,
                    stored_rho = stored$soupx_rhoEst, autoEstCont_rho = a$fit$rhoEst, n_estimates = nrow(use),
                    default_curve_identical = same_curve, default_inrange_argmax = dflt_inrange,
                    default_equals_soupx = dflt_inrange == a$fit$rhoEst,
                    flat_inrange_argmax = flat_inrange, flat_minus_soupx = flat_inrange - a$fit$rhoEst)
tick("posterior_auto", t0)

# ---- 2. Data-derived absent-gene sets --------------------------------------------
t0 <- Sys.time()
mk <- quickMarkers(sc$toc, labels, N = 10)
soup_est <- sc$soupProfile$est; names(soup_est) <- rownames(sc$soupProfile)
hb <- genes$ensembl[hb_marker_index(genes$symbol)]
mk <- mk[mk$tfidf > 1 & soup_est[mk$gene] >= quantile(soup_est, 0.9) & !(mk$gene %in% hb), ]
mk <- mk[order(mk$cluster, -mk$tfidf), ]
top <- lapply(split(mk$gene, mk$cluster), head, 5)
score <- data.frame(cluster = names(top), n = lengths(top), soup = vapply(top, function(g) sum(soup_est[g]), 0))
score <- score[order(-score$n, -score$soup), ]
pick <- head(score$cluster, 3)
sets <- c(list(Hb = hb), setNames(top[pick], paste0("D", seq_along(pick), "_cl", pick)))
tick("marker_sets", t0)

t0 <- Sys.time()
nUMI <- Matrix::colSums(sc$toc)
set_rows <- list(); feat_rows <- list(data.frame(signal = "SoupX automatic (fit$dd)", features(flat)))
post_out <- data.frame(rho = p, auto_default = dflt, auto_flat = flat)
for (nm in names(sets)) {
  g <- intersect(sets[[nm]], rownames(sc$toc))
  ut <- estimateNonExpressingCells(sc, nonExpressedGeneList = setNames(list(g), nm), clusters = labels,
                                   maximumContamination = 0.8)
  ok <- ut[, 1]
  cl_ok <- unique(labels[ok])
  obs <- vapply(cl_ok, function(cl) sum(sc$toc[g, ok & labels == cl, drop = FALSE]), 0)
  ex <- vapply(cl_ok, function(cl) sum(soup_est[g]) * sum(nUMI[ok & labels == cl]), 0)
  cf <- tryCatch(unique(calculateContaminationFraction(sc, setNames(list(g), nm), useToEst = ut, verbose = FALSE)$metaData$rho),
                 error = function(e) NA_real_)
  post <- if (length(cl_ok)) sapply(p, function(e) mean(dgamma(e, 1 + obs, scale = 1 / ex))) else rep(NA_real_, length(p))
  set_rows[[nm]] <- data.frame(set = nm, n_genes = length(g), genes = paste(genes$symbol[match(g, genes$ensembl)], collapse = " "),
                               cells_passing = sum(ok), clusters_passing = length(cl_ok), calcContFrac_rho = cf)
  if (length(cl_ok)) feat_rows[[nm]] <- data.frame(signal = nm, features(post))
  post_out[[paste0("flat_", nm)]] <- post
}
tick("set_posteriors", t0)
tm$total <- round(as.numeric(difftime(Sys.time(), t_all, units = "secs")), 1)
check <- cbind(check, as.data.frame(tm))
sets_df <- do.call(rbind, set_rows); feat_df <- do.call(rbind, feat_rows)
write.csv(check, file.path(od, sprintf("sample%d_check.csv", s)), row.names = FALSE)
write.csv(sets_df, file.path(od, sprintf("sample%d_sets.csv", s)), row.names = FALSE)
write.csv(feat_df, file.path(od, sprintf("sample%d_features.csv", s)), row.names = FALSE)
write.csv(post_out, file.path(od, sprintf("sample%d_posterior.csv", s)), row.names = FALSE)
print(check, row.names = FALSE); print(sets_df[, -3], row.names = FALSE)
cat("Done.\n")
