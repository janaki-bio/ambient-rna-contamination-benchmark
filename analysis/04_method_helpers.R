# 04_method_helpers.R
# Phase 4, Step 4.4: ambient-RNA methods on the simulated data
# (docs/phase4_design.md v4, sections 7, 9, 11). Sourced after
# analysis/sim_helpers.R and analysis/04_de_helpers.R.
#
# The simulated data keep cells and non-cell droplets as two matrices
# (load_sim_sample()); the profiles below are computed from both in one
# pass each, without binding them (a group B non-cell matrix at c = 1,
# f = 0.10 has up to ~170M non-zeros). analysis/checks/04l_method_helpers_check.R
# shows they equal the stock functions applied to the bound raw matrix.
#
# Methods in the first pass (design section 9, step 4):
#   none:          the cell counts as they are;
#   osca_filter:   OSCA 10% filter (Phase 2): ambientProfileEmpty() profile
#                  per sample (droplets with <= 100 UMIs, good.turing =
#                  FALSE, round = FALSE), ambientContribMaximum(mode =
#                  "proportion") on the type's pseudo-bulk, mean over samples
#                  (na.rm = TRUE) <= 0.10 kept. As in Phase 2 and the OSCA
#                  book, DE is the "none" DE and failing genes are removed
#                  afterwards (FDR not recomputed); removed genes count as
#                  "not called (filtered)";
#   soupx_auto:    SoupX 1.6.2 autoEstCont() + adjustCounts(roundToInt =
#                  TRUE) per sample (Phase 3), soup profile from droplets with
#                  0 < UMIs < 100 in one pass (soupx_helpers.R route), atlas
#                  cell types as clusters.
# Added 2026-10-04 (bottom of this file): osca_control (ambientContribNegative,
# ^Hb[ab]- controls), osca_subtract (controlAmbience + subtraction), soupx_hb
# (SoupX marker-guided, ^Hb[ab]-), decontx (celda 1.28.0, ambient-r:0.3).
# Default-range failure (design section 7): a method fails on a sample if
# its profile is undefined (no UMIs in its range) or the tool errors; a
# failure on any sample fails the whole method x scenario x seed.

source("analysis/soupx_helpers.R")

OSCA_LOWER <- 100          # ambientProfileEmpty(lower = 100): totals <= 100
SOUPX_RANGE <- c(0, 100)   # SoupX estimateSoup() default: 0 < UMIs < 100
OSCA_MAX_PROP <- 0.10      # OSCA 10% filter

# SoupX soup profile (as SoupX::estimateSoup(), via soup_profile()) from
# cells and non-cell droplets without binding them. Returns list(profile =
# data.frame(est, counts), nDropUMIs), like soup_profile().
soup_profile_split <- function(cells, noncell, soupRange = SOUPX_RANGE) {
  n_c <- Matrix::colSums(cells)
  n_n <- Matrix::colSums(noncell)
  in_c <- as.numeric(n_c > soupRange[1] & n_c < soupRange[2])
  in_n <- as.numeric(n_n > soupRange[1] & n_n < soupRange[2])
  counts <- as.vector(cells %*% in_c) + as.vector(noncell %*% in_n)
  list(profile = data.frame(row.names = rownames(cells), est = counts / sum(counts), counts = counts),
       nDropUMIs = c(n_c, n_n))
}

# OSCA ambient profile, as ambientProfileEmpty(m, good.turing = FALSE,
# round = FALSE) on the bound raw matrix (row sums over droplets with
# total <= lower; zero-count droplets add nothing and are not stored).
ambient_empty_split <- function(cells, noncell, lower = OSCA_LOWER) {
  in_c <- as.numeric(Matrix::colSums(cells) <= lower)
  in_n <- as.numeric(Matrix::colSums(noncell) <= lower)
  as.vector(cells %*% in_c) + as.vector(noncell %*% in_n)
}

# SoupX automatic correction for one sample. `cells` with gene row names;
# `clusters` one label per cell. Returns list(ok, error, rho, rhoEst,
# rhoFWHM, warnings, corrected) where corrected is the adjusted count
# matrix (NULL on failure). `rng` seeds the stochastic rounding.
soupx_auto_sample <- function(cells, soup, clusters, rng) {
  if (!is.finite(sum(soup$profile$est)) || sum(soup$profile$counts) == 0) {
    return(list(ok = FALSE, error = "undefined soup profile (no UMIs in 0 < UMIs < 100)",
                rho = NA_real_, rhoEst = NA_real_, rhoFWHM = c(NA_real_, NA_real_),
                warnings = character(), corrected = NULL))
  }
  warns <- character()
  res <- withCallingHandlers(tryCatch({
    sc <- soupx_channel(cells, soup)
    sc <- SoupX::setClusters(sc, setNames(clusters, colnames(cells)))
    sc <- SoupX::autoEstCont(sc, doPlot = FALSE, verbose = FALSE)
    set.seed(rng)
    out <- SoupX::adjustCounts(sc, roundToInt = TRUE, verbose = 0)
    list(ok = TRUE, error = "", rho = unique(sc$metaData$rho), rhoEst = sc$fit$rhoEst,
         rhoFWHM = sc$fit$rhoFWHM, corrected = out)
  }, error = function(e) list(ok = FALSE, error = conditionMessage(e), rho = NA_real_, rhoEst = NA_real_,
                              rhoFWHM = c(NA_real_, NA_real_), corrected = NULL)),
  warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  res$warnings <- unique(warns)
  res
}

# OSCA 10% filter for one tested type: keep genes whose mean (over
# samples, na.rm) maximum ambient proportion is <= 0.10. `pb` genes x
# samples, `ambient` genes x samples (same columns). Returns logical keep
# (NA proportions -> not kept, as which() in Phase 2) and the mean.
osca_filter_keep <- function(pb, ambient) {
  rownames(pb) <- rownames(ambient) <- as.character(seq_len(nrow(pb)))
  prop <- DropletUtils::ambientContribMaximum(pb, ambient, mode = "proportion")
  contamination <- rowMeans(prop, na.rm = TRUE)
  list(keep = (contamination <= OSCA_MAX_PROP) %in% TRUE, contamination = unname(contamination))
}

# ---- Remaining methods (Step 4.4, added 2026-10-04) --------------------------
# Hb marker / control genes given to the marker-guided methods: ^Hb[ab]-
# (8 genes), as in Phase 3, not the wider reporting flag (design section 11).
HB_MARKERS <- "^Hb[ab]-"
hb_marker_index <- function(symbols) which(grepl(HB_MARKERS, symbols))

# OSCA control-gene estimate (Phase 2): ambientContribNegative(features =
# Hb, mode = "proportion"), mean over samples (na.rm) <= 0.10 kept; applied
# after the "none" DE like the maximum filter.
osca_control_keep <- function(pb, ambient, hb_idx) {
  rownames(pb) <- rownames(ambient) <- as.character(seq_len(nrow(pb)))
  prop <- DropletUtils::ambientContribNegative(pb, ambient, features = hb_idx, mode = "proportion")
  contamination <- rowMeans(prop, na.rm = TRUE)
  list(keep = (contamination <= OSCA_MAX_PROP) %in% TRUE, contamination = unname(contamination))
}

# OSCA subtraction (Phase 2): scale each sample's ambient profile to its Hb
# counts (controlAmbience(mode = "profile")), subtract from the pseudo-bulk,
# round, clip negatives to 0. The result is tested with the shared DE.
osca_subtract <- function(pb, ambient, hb_idx) {
  rownames(pb) <- rownames(ambient) <- as.character(seq_len(nrow(pb)))
  scaled <- DropletUtils::controlAmbience(pb, ambient, features = hb_idx, mode = "profile")
  out <- round(pb - scaled)
  out[out < 0] <- 0
  dimnames(out) <- NULL
  out
}

# SoupX marker-guided (Phase 3): estimateNonExpressingCells(Hb, clusters)
# -> calculateContaminationFraction -> adjustCounts(roundToInt = TRUE).
soupx_hb_sample <- function(cells, soup, clusters, hb_genes, rng) {
  if (!is.finite(sum(soup$profile$est)) || sum(soup$profile$counts) == 0) {
    return(list(ok = FALSE, error = "undefined soup profile (no UMIs in 0 < UMIs < 100)", rho = NA_real_,
                cells_used = NA_integer_, excluded = "", warnings = character(), corrected = NULL))
  }
  warns <- character()
  cl <- setNames(clusters, colnames(cells))
  res <- withCallingHandlers(tryCatch({
    sc <- soupx_channel(cells, soup)
    sc <- SoupX::setClusters(sc, cl)
    use <- SoupX::estimateNonExpressingCells(sc, nonExpressedGeneList = list(HB = hb_genes), clusters = cl)
    sc <- SoupX::calculateContaminationFraction(sc, list(HB = hb_genes), useToEst = use, verbose = FALSE)
    set.seed(rng)
    out <- SoupX::adjustCounts(sc, roundToInt = TRUE, verbose = 0)
    list(ok = TRUE, error = "", rho = unique(sc$metaData$rho), cells_used = sum(use[, "HB"]),
         excluded = paste(sort(unique(cl[!use[, "HB"]])), collapse = "; "), corrected = out)
  }, error = function(e) list(ok = FALSE, error = conditionMessage(e), rho = NA_real_, cells_used = NA_integer_,
                              excluded = "", corrected = NULL)),
  warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  res$warnings <- unique(warns)
  res
}

# DecontX (celda 1.28.0; image ambient-r:0.3): z = atlas cell types,
# background = all stored non-cell droplets (UMIs > 0; DecontX takes their
# row sums as the background profile, no UMI range), seed `rng`, other
# arguments default. rho = mean contamination over all cells (design
# section 11; clean-cell mean also returned). Corrected counts are
# non-integer; the pseudo-bulk of them is rounded (04_methods_sample.R).
decontx_sample <- function(cells, noncell, clusters, rng) {
  warns <- character()
  res <- withCallingHandlers(tryCatch({
    r <- celda::decontX(cells, z = clusters, background = noncell, seed = rng, verbose = FALSE)
    list(ok = TRUE, error = "", contamination = r$contamination, corrected = r$decontXcounts)
  }, error = function(e) list(ok = FALSE, error = conditionMessage(e), contamination = NULL, corrected = NULL)),
  warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  res$warnings <- unique(warns)
  res
}

# ---- Per-sample method result for a scenario (full grid, 2026-10-04) ------
# Path of a sample's 04_methods_sample.R result for (scenario, sample).
# Group A at f > 0 reuses its f0 result when the scenario file does not
# exist (design section 9: same data at every f, scenario-independent
# seeds; verified on seed 1). Group membership comes from the plan
# (`group_B`), never from which files exist, as in load_sim_sample():
#   - the scenario's own file exists -> that file;
#   - f0 missing -> stop;
#   - group B sample missing at f > 0 -> stop (no fallback);
#   - group A sample missing at f > 0 -> its f0 file (stop if that is
#     missing too), only for scenarios with groups "B"; with groups "both"
#     (Phase 4b B, both groups contaminated) a missing group A result stops.
# Returns list(path, reused). Tested by analysis/checks/04p_method_file_guard_check.R.
method_file <- function(in_dir, scenario, s, group_B) {
  i <- scenario_index(scenario)
  f <- file.path(in_dir, scenario, sprintf("sample%d.rds", s))
  if (file.exists(f)) return(list(path = f, reused = FALSE))
  if (scenario == "f0") stop("Missing f0 method result for sample ", s, ": ", f)
  if (s %in% group_B) stop("Missing method result for group B sample ", s, " (", scenario, "): ", f)
  if (SIM$scenarios$groups[i] == "both")
    stop("Missing method result for group A sample ", s, " (", scenario, "; both groups contaminated, no f0 reuse): ", f)
  f0 <- file.path(in_dir, "f0", sprintf("sample%d.rds", s))
  if (!file.exists(f0)) stop("Missing f0 method result for group A sample ", s, ": ", f0)
  list(path = f0, reused = TRUE)
}

# ---- Data-derived clusters (Phase 4b step 4, docs/phase4b_design.md D) ------
# Seurat clusters of all colData cells with the fixed settings of check 04t
# (same code; gene names = make.unique(symbols), cell names = barcodes, as
# in 04t): NormalizeData (LogNormalize, 1e4); FindVariableFeatures (vst,
# 2,000); ScaleData; RunPCA (30 PCs, seed.use = rng); FindNeighbors (dims
# 1:30, k 20); FindClusters (Louvain, algorithm 1, resolution 0.8,
# random.seed = rng). Needs library(Seurat) attached (as in 04t). Returns
# list(labels (character, one per cell), n, sizes, ari_all, ari_clean vs
# the atlas labels (NA -> "unlabelled"), rng, seconds, seurat version).
data_clusters <- function(cells, symbols, cell_meta, rng) {
  t0 <- Sys.time()
  m <- cells
  rownames(m) <- make.unique(symbols)
  colnames(m) <- cell_meta$barcode
  so <- CreateSeuratObject(m)
  rm(m)
  so <- NormalizeData(so, normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)
  so <- FindVariableFeatures(so, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  so <- ScaleData(so, verbose = FALSE)
  so <- RunPCA(so, npcs = 30, seed.use = rng, verbose = FALSE)
  so <- FindNeighbors(so, dims = 1:30, k.param = 20, verbose = FALSE)
  so <- FindClusters(so, resolution = 0.8, algorithm = 1, random.seed = rng, verbose = FALSE)
  cl <- as.character(Idents(so))
  rm(so)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  labels <- ifelse(is.na(cell_meta$celltype), "unlabelled", cell_meta$celltype)
  ari <- function(a, b) bluster::pairwiseRand(a, b, mode = "index", adjusted = TRUE)
  clean <- cell_meta$clean
  list(labels = cl, n = length(unique(cl)), sizes = table(cl), ari_all = ari(labels, cl),
       ari_clean = ari(labels[clean], cl[clean]), rng = rng, seconds = round(secs),
       seurat = as.character(packageVersion("Seurat")))
}

# ---- Scenario-truth classes (Phase 4b step 8, design C; docs/decision_log.md, 2026-10-16) --
# The plan's class rule (04_sim_plan.R) with q_B replaced by the group B
# mean of q_cell,j = (1 - w_cell) s_j / sum(s_j) + w_cell e, for every gene
# (as check 04s). Non-planted genes: B (r >= r_B and the f = 0.10 added
# reference >= B_min_added), Cpool_unplanted (expressed, r_C band), null.
# Planted genes keep their planted status (always real changes) but are
# re-binned by their truth r: "A" (r <= r_A_max), "C" (r_C[1] <= r <
# r_C[2]), "planted_other" otherwise. Returns, per tested type, list(cl =
# data.frame like plan$classes[[ct]] with truth class and r, pl = the plan's
# planted rows with `class` re-binned). At w_cell = 0.5 the result must
# equal the plan's classes and planted classes (stops otherwise).
scenario_truth_classes <- function(plan, sh, w_cell) {
  B <- plan$group_B
  q_of <- function(s) { sp <- sh$soup_peak[[as.character(s)]]; (1 - w_cell) * sp / sum(sp) + w_cell * sh$e }
  qB <- Reduce(`+`, lapply(B, q_of)) / length(B)
  out <- list()
  for (ct in SIM$tested) {
    ty <- sh$types[[ct]]
    anc <- plan$classes[[ct]]
    pl <- plan$planted[plan$planted$celltype == ct, ]
    r <- ifelse(ty$p_T > 0, qB / ty$p_T, Inf)
    added_ref <- mean(ty$lib[as.character(B)]) * SIM$B_ref_f / (1 - SIM$B_ref_f) * qB
    cls <- rep("null", length(r))
    cls[which(r >= SIM$r_B & added_ref >= SIM$B_min_added)] <- "B"
    cls[which(ty$expressed & r >= SIM$r_C[1] & r < SIM$r_C[2])] <- "Cpool_unplanted"
    rp <- r[pl$gene_index]
    pcls <- ifelse(rp <= SIM$r_A_max, "A", ifelse(rp >= SIM$r_C[1] & rp < SIM$r_C[2], "C", "planted_other"))
    cls[pl$gene_index] <- pcls
    cl <- anc; cl$class <- cls; cl$r <- r
    pl$class <- pcls
    if (w_cell == SIM$w) {
      fin <- is.finite(r)
      if (!identical(cl$class, anc$class) || !identical(fin, is.finite(anc$r)) || max(abs(r[fin] - anc$r[fin])) > 1e-9 ||
          !identical(pl$class, plan$planted$class[plan$planted$celltype == ct]))
        stop("scenario_truth_classes: w_cell = 0.5 differs from the plan (", ct, ")")
    }
    out[[ct]] <- list(cl = cl, pl = pl)
  }
  out
}
