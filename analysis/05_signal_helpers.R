# 05_signal_helpers.R
# Phase 5 (docs/phase5_design.md, AGREED 2026-10-23), step 2: helpers for
# the development signal inputs. Sourced by analysis/05_signals_sample.R and,
# for the S2 output only, by analysis/04_methods_sample.R (S2_OUT=1).
# Signals use only real-data-computable inputs (design section 3): the
# droplets, data-derived clusters, the Hb marker set; never atlas labels or
# planted truth.

RHO_GRID <- seq(0, 1, 0.001)       # SoupX autoEstCont's rhoProbes
SOUPX_CONT_RANGE <- c(0.01, 0.8)   # autoEstCont's contaminationRange (default)

# ---- S2: pseudo-bulks per data cluster ---------------------------------------
# Genes x clusters sums of `m` (cells x genes columns) over the cells of each
# data cluster (sparse, columns in sorted cluster order). Used for the raw
# cells ("none") and SoupX automatic's corrected counts.
cluster_pb <- function(m, clusters) {
  f <- factor(clusters, levels = sort(unique(clusters)))
  ind <- Matrix::sparseMatrix(i = seq_along(f), j = as.integer(f), x = 1,
                              dims = c(length(f), nlevels(f)), dimnames = list(NULL, levels(f)))
  out <- methods::as(m %*% ind, "CsparseMatrix")
  rownames(out) <- rownames(m)
  out
}
s2_output <- function(cells, corrected, clusters) {
  list(clusters = sort(unique(clusters)), n_cells = as.vector(table(factor(clusters, levels = sort(unique(clusters))))),
       pb_none = cluster_pb(cells, clusters), pb_soupx_auto = cluster_pb(corrected, clusters))
}

# ---- S1: posteriors -------------------------------------------------------------
# SoupX 1.6.2 default prior (priorRho 0.05, priorRhoStdDev 0.10) as in
# autoEstCont: Gamma(k, theta) with mode 0.05.
soupx_prior_k_theta <- function(prior_rho = 0.05, prior_sd = 0.10) {
  v2 <- (prior_sd / prior_rho)^2
  k <- 1 + v2^-2 / 2 * (1 + sqrt(1 + 4 * v2))
  c(k = k, theta = prior_rho / (k - 1))
}
post_default <- function(obs, ex) {
  kt <- soupx_prior_k_theta()
  sapply(RHO_GRID, function(e) mean(stats::dgamma(e, kt[["k"]] + obs, scale = kt[["theta"]] / (1 + kt[["theta"]] * ex))))
}
post_flat <- function(obs, ex) sapply(RHO_GRID, function(e) mean(stats::dgamma(e, 1 + obs, scale = 1 / ex)))

# Features of a posterior on RHO_GRID: global and in-range maximum, local
# peaks (grid points above both neighbours; end points above their one
# neighbour), second-highest peak and its height ratio, mass below 0.01
# (trapezoid, normalised over [0, 1]).
post_features <- function(post) {
  p <- RHO_GRID; nb <- length(p)
  inr <- p >= SOUPX_CONT_RANGE[1] & p <= SOUPX_CONT_RANGE[2]
  trap <- function(x, y) sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)
  is_pk <- c(post[1] > post[2], post[2:(nb - 1)] > post[1:(nb - 2)] & post[2:(nb - 1)] > post[3:nb], post[nb] > post[nb - 1])
  ord <- order(-post[is_pk]); pk_rho <- p[is_pk][ord]; pk_h <- post[is_pk][ord]
  data.frame(global_max_rho = p[which.max(post)], inrange_max_rho = p[inr][which.max(post[inr])],
             n_local_peaks = sum(is_pk), peak2_rho = if (length(pk_rho) > 1) pk_rho[2] else NA_real_,
             peak2_over_peak1 = if (length(pk_h) > 1) pk_h[2] / pk_h[1] else NA_real_,
             mass_below_0.01 = trap(p[p <= 0.01], post[p <= 0.01]) / trap(p, post))
}

# SoupX automatic's own fit: rerun autoEstCont (default arguments) and check
# the default-prior recomputation from fit$dd against SoupX exactly (design
# OPEN 1): curve identical to fit$posterior, in-range argmax = rhoEst.
# Returns list(ok, error, rhoEst, rhoFWHM, dd (useEst rows), default, flat,
# check). An autoEstCont error is a tool failure (ok FALSE); a failed exact
# check stops the script.
s1_auto <- function(sc) {
  a <- tryCatch(SoupX::autoEstCont(sc, doPlot = FALSE, verbose = FALSE), error = function(e) e)
  if (inherits(a, "error")) return(list(ok = FALSE, error = conditionMessage(a)))
  use <- a$fit$dd[a$fit$dd$useEst, c("gene", "obsCnt", "expCnt")]   # fit$dd has no cluster column
  dflt <- post_default(use$obsCnt, use$expCnt)
  inr <- RHO_GRID >= SOUPX_CONT_RANGE[1] & RHO_GRID <= SOUPX_CONT_RANGE[2]
  same_curve <- identical(dflt, a$fit$posterior)
  dflt_arg <- RHO_GRID[inr][which.max(dflt[inr])]
  if (!same_curve) stop("S1 exact check FAILED: default-prior curve differs from fit$posterior (max abs diff ",
                        max(abs(dflt - a$fit$posterior)), ")")
  if (dflt_arg != a$fit$rhoEst) stop("S1 exact check FAILED: in-range argmax ", dflt_arg, " != rhoEst ", a$fit$rhoEst)
  flat <- post_flat(use$obsCnt, use$expCnt)
  list(ok = TRUE, error = "", rhoEst = a$fit$rhoEst, rhoFWHM = a$fit$rhoFWHM, dd = use, default = dflt, flat = flat,
       check = c(default_curve_identical = same_curve, default_argmax = dflt_arg,
                 flat_inrange_argmax = RHO_GRID[inr][which.max(flat[inr])]))
}

# Marker-set estimates (Hb and data-derived sets): per set,
# estimateNonExpressingCells (data clusters, maximumContamination 0.8); per
# passing cluster obs = summed counts of the set's genes in its passing
# cells, exp = summed soup fraction of the set x their UMIs. Returns one row
# per set x passing cluster (obs, exp), so any set rule can be applied in
# development without re-running; plus per set the calculateContaminationFraction
# point estimate (reference; NA on error).
s1_set_table <- function(sc, sets, clusters) {
  soup_est <- setNames(sc$soupProfile$est, rownames(sc$soupProfile))
  nUMI <- Matrix::colSums(sc$toc)
  rows <- list(); ref <- list()
  for (nm in names(sets)) {
    g <- intersect(sets[[nm]], rownames(sc$toc))
    if (!length(g)) next
    ut <- tryCatch(SoupX::estimateNonExpressingCells(sc, nonExpressedGeneList = setNames(list(g), nm), clusters = clusters,
                                                     maximumContamination = SOUPX_CONT_RANGE[2]), error = function(e) NULL)
    if (is.null(ut)) { ref[[nm]] <- data.frame(set = nm, n_genes = length(g), cells_passing = NA, calc_rho = NA); next }
    ok <- ut[, 1]
    cl_ok <- sort(unique(clusters[ok]))
    for (cl in cl_ok) {
      w <- ok & clusters == cl
      rows[[length(rows) + 1]] <- data.frame(set = nm, cluster = cl, cells = sum(w),
                                             obs = sum(sc$toc[g, w, drop = FALSE]), exp = sum(soup_est[g]) * sum(nUMI[w]))
    }
    cf <- tryCatch(unique(SoupX::calculateContaminationFraction(sc, setNames(list(g), nm), useToEst = ut, verbose = FALSE)$metaData$rho),
                   error = function(e) NA_real_)
    ref[[nm]] <- data.frame(set = nm, n_genes = length(g), cells_passing = sum(ok), calc_rho = cf)
  }
  list(table = if (length(rows)) do.call(rbind, rows) else NULL, ref = do.call(rbind, ref))
}

# Candidate data-derived "absent gene" sets: quickMarkers on the data
# clusters; markers with tfidf > 1 and soup expression >= the soup's 0.9
# quantile (autoEstCont's filters), Hb genes removed; per cluster its top 5
# by tfidf. All clusters' sets are returned (development picks the rule);
# the 05a prototype rule (3 clusters with the most markers, ties by summed
# soup expression) is recorded as `prototype`.
# If no marker passes the filters (seen at the heaviest contamination,
# c6_f0.20; docs/decision_log.md, 2026-10-24) the result is zero sets with state
# SETS_NONE - a recorded state, not an error.
SETS_NONE <- "no data-derived set qualifies"
s1_candidate_sets <- function(sc, clusters, hb) {
  mk <- SoupX::quickMarkers(sc$toc, clusters, N = 10)
  soup_est <- setNames(sc$soupProfile$est, rownames(sc$soupProfile))
  mk <- mk[mk$tfidf > 1 & soup_est[mk$gene] >= stats::quantile(soup_est, 0.9) & !(mk$gene %in% hb), ]
  if (!nrow(mk)) return(list(sets = list(), prototype = character(0), markers = mk, state = SETS_NONE))
  mk <- mk[order(mk$cluster, -mk$tfidf), ]
  top <- lapply(split(mk$gene, mk$cluster), head, 5)
  score <- data.frame(cluster = names(top), n = lengths(top), soup = vapply(top, function(g) sum(soup_est[g]), 0))
  score <- score[order(-score$n, -score$soup), ]
  list(sets = setNames(top, paste0("cl", names(top))), prototype = paste0("cl", head(score$cluster, 3)), markers = mk)
}

# ---- S3-S5: empty-droplet features ---------------------------------------------
# From the non-cell droplets' UMI totals: the 04e peak window (empty_window(),
# sim_helpers.R), its depth t, the window's soup profile (counts), and
# whether the peak window lies inside SoupX's default soup range (0, 100).
empty_features <- function(noncell) {
  n <- Matrix::colSums(noncell)
  ew <- tryCatch(empty_window(n), error = function(e) NULL)
  feat <- data.frame(noncell_barcodes = sum(n > 0), noncell_umis = sum(n), noncell_median_umis = stats::median(n[n > 0]),
                     peak_mode = NA_real_, peak_lo = NA_real_, peak_hi = NA_real_, peak_t = NA_real_, peak_n = NA_real_,
                     peak_inside_default_range = NA)
  prof <- NULL
  if (!is.null(ew)) {
    feat$peak_mode <- ew$mode; feat$peak_lo <- ew$lo; feat$peak_hi <- ew$hi; feat$peak_t <- ew$t
    feat$peak_n <- sum(ew$in_window); feat$peak_inside_default_range <- ew$hi < 100
    prof <- as.vector(noncell %*% as.numeric(ew$in_window))
  }
  list(features = feat, peak_profile = prof)
}
