# sim_helpers.R
# Shared constants and functions for the Phase 4 simulation
# (docs/phase4_design.md, v4). Sourced by analysis/04_sim_*.R and
# analysis/checks/04k_sim_checks.R.
#
# Layout on disk (data/ is git-ignored):
#   data/intermediate/04_base/sample<N>.rds     native cells + non-cell droplets
#   data/intermediate/04_base/sample<N>_vectors.rds  small per-sample vectors
#   data/intermediate/04_base/shared.rds        pooled profiles, classes inputs, splits
#   data/intermediate/04_sim/seed<k>/plan.rds   the seed's plan (also as CSV in results/)
#   data/intermediate/04_sim/seed<k>/planted/sample<N>.rds   cells after thinning
#   data/intermediate/04_sim/seed<k>/<scenario>/sample<N>.rds group B samples only:
#       cells and non-cell droplets after added soup
#   data/intermediate/04_sim/eq_c6_f0.05/added_sample<N>.rds  Phase 4b B: the
#       sample's equal-contamination added layer (one draw per sample)
#   data/intermediate/04_sim/eqcp_c6_f0.05/added_sample<N>.rds  Phase 4b B
#       common-profile control: the sample's added layer (common q)
#   data/intermediate/04_sim/null/<scenario>/sample<N>.rds  Phase 4b B: null
#       version (base cells + added layer; no seed, no plan)
# A scenario's data for sample N: the scenario file if N is in group B and
# f > 0, otherwise the planted cells and the base non-cell droplets
# (load_sim_sample()). The null scenario is the base data. Scenarios with
# groups "both" (Phase 4b B) have a scenario file for every sample.

SIM <- list(
  samples = c(16, 33, 34, 35, 24, 25, 28, 17, 29, 36, 37),
  stages = c("E8.0", "E8.25", "E8.5"),
  tested = c("Paraxial mesoderm", "Surface ectoderm", "Mesenchyme", "Pharyngeal mesoderm"),
  ery = c("Erythroid1", "Erythroid2", "Erythroid3"),
  w = 0.5,                                  # lysed (erythroid) weight in the extra soup
  n_A = 100, n_C = 35,                      # planted genes per tested type
  lfc = c(0.5, 1, 2),                       # |log2FC| levels, drawn equally
  r_A_max = 1, r_C = c(3, 10), r_B = 10,    # class thresholds on r = q_B / p_T
  B_min_added = 10, B_ref_f = 0.10,         # class B: >= 10 added counts at f = 0.10
  cpm_min = 10,                             # "expressed": mean CPM >= 10 (+ filterByExpr)
  n_seeds = 5,
  base_seed = 20261003L,
  soup_fail_bc = 1e4, soup_fail_umis = 1e5, # empty default soup range rule
  block_counts = 2e7,                       # added counts per block in add_multinom_blocks()
  base_dir = "data/intermediate/04_base",
  sim_dir = "data/intermediate/04_sim",
  res_dir = "results/04_sim",
  # Rows 1-8: the Phase 4 grid (family "primary"). Rows 9-16 added in
  # Phase 4b step 5 (docs/phase4b_design.md B and C; existing rows unchanged):
  #   groups   "B": only group B samples get added soup (group A uses its
  #            planted cells; f0 method results reused); "both": every
  #            sample has a scenario file (no f0 reuse)
  #   source   "planted": the seed's planted cells; "base": native cells,
  #            no seed (null version)
  #   family   primary / eq (equal contamination, B) / mm (mismatch, C)
  #   rng_layer  RNG layer of the scenario's draws (rng_seed()): 1-8 = row
  #            index as before; 9 = the equal-contamination draw (seed slot
  #            0, shared by eq and eq_null); 10-15 = mismatch cell
  #            composition, one per mm scenario (design: pinned layers);
  #            16 = the common-profile control's draw (seed slot 0)
  #   w_cell, anchor  mismatch only: cells' erythroid weight and the primary
  #            scenario whose non-cell matrix and A_c it reuses
  # Row 17 null_f0 (family "null"): the uncontaminated null run for every
  # method (base cells, no planted DE, no added soup; design B "f = 0 null
  # for every method"); no draws (rng_layer NA), no file (the base data).
  # Phase 4's "null" name (04_null.R) loads the same data and is kept.
  # Row 18 eqcp_null_c6_f0.05 (Phase 4b B common-profile control, run
  # because E1 failed; docs/decision_log.md, 2026-10-16/17): null version only (base
  # cells, both groups), every sample's added soup from the same
  # q = (1 - w) s-bar + w e (s-bar = mean over the 11 samples of s_j /
  # sum(s_j)), same k_j as eq, its own draw: family "eq" (seed slot 0),
  # RNG layer 16.
  scenarios = data.frame(
    name = c("f0", "c1_f0.02", "c1_f0.05", "c1_f0.10", "c6_f0.02", "c6_f0.05", "c6_f0.10", "c6_f0.20",
             "eq_c6_f0.05", "eq_null_c6_f0.05",
             "mm_w0.00_c6_f0.10", "mm_w0.25_c6_f0.10", "mm_w0.75_c6_f0.10", "mm_w1.00_c6_f0.10",
             "mm_w0.25_c6_f0.05", "mm_w0.75_c6_f0.05", "null_f0", "eqcp_null_c6_f0.05"),
    c = c(NA, 1, 1, 1, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, 6, NA, 6),
    f = c(0, 0.02, 0.05, 0.10, 0.02, 0.05, 0.10, 0.20, 0.05, 0.05, 0.10, 0.10, 0.10, 0.10, 0.05, 0.05, 0, 0.05),
    groups = c(rep("B", 8), "both", "both", rep("B", 6), "both", "both"),
    source = c(rep("planted", 9), "base", rep("planted", 6), "base", "base"),
    family = c(rep("primary", 8), "eq", "eq", rep("mm", 6), "null", "eq"),
    rng_layer = c(1:8, 9L, 9L, 10:15, NA, 16L),
    w_cell = c(rep(NA, 10), 0, 0.25, 0.75, 1, 0.25, 0.75, NA, NA),
    anchor = c(rep(NA, 10), rep("c6_f0.10", 4), rep("c6_f0.05", 2), NA, NA),
    stringsAsFactors = FALSE)
)

check_root <- function() {
  if (!file.exists(".project-root")) stop("Run this script from the project root.")
}

# ---- Atomic writes (Phase 4b, step 2, 2026-10-11) -----------------------------
# save_atomic(x, path, writer = saveRDS, ...): writer(x, tmp, ...) writes to a
# temporary file in the target's own folder (same file system; the name keeps
# the extension, so devices chosen by extension still work), which is then
# renamed onto `path`. A killed or failed step leaves either the old file or
# the new one, never a partial file. Writers: saveRDS (default), write.csv,
# writeLines (x = text), or a function(x, file) wrapper (e.g. for ggsave).
save_atomic <- function(x, path, writer = saveRDS, ...) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- file.path(dirname(path), sprintf(".tmp%d_%s", Sys.getpid(), basename(path)))
  ok <- FALSE
  on.exit(if (!ok && file.exists(tmp)) unlink(tmp), add = TRUE)
  writer(x, tmp, ...)
  if (!file.rename(tmp, path)) stop("save_atomic: could not rename ", tmp, " to ", path)
  ok <- TRUE
  invisible(path)
}

# ---- Data access (cached files only) ---------------------------------------
atlas_hub_get <- function(file) {
  if (!exists(".atlas_hub", envir = globalenv())) {
    eh <- suppressMessages(ExperimentHub::ExperimentHub(localHub = TRUE))
    assign(".atlas_hub", list(eh = eh, q = AnnotationHub::query(eh, c("MouseGastrulationData", "atlas"))),
           envir = globalenv())
  }
  h <- get(".atlas_hub", envir = globalenv())
  hit <- names(h$q)[h$q$rdatapath == paste0("MouseGastrulationData/atlas/1.0.0/", file)]
  if (length(hit) != 1) stop(file, " is not cached; this step does not download.")
  h$eh[[hit]]
}

base_file <- function(s) file.path(SIM$base_dir, sprintf("sample%d.rds", s))
vectors_file <- function(s) file.path(SIM$base_dir, sprintf("sample%d_vectors.rds", s))
shared_file <- function() file.path(SIM$base_dir, "shared.rds")
plan_file <- function(seed) file.path(SIM$sim_dir, sprintf("seed%d", seed), "plan.rds")
layer_file <- function(seed, layer, s) file.path(SIM$sim_dir, sprintf("seed%d", seed), layer, sprintf("sample%d.rds", s))
eq_added_file <- function(s) file.path(SIM$sim_dir, "eq_c6_f0.05", sprintf("added_sample%d.rds", s))
eqcp_added_file <- function(s) file.path(SIM$sim_dir, "eqcp_c6_f0.05", sprintf("added_sample%d.rds", s))
# Common soup profile of the control: s-bar = mean over the 11 samples of
# s_j / sum(s_j) (shared.rds soup_peak); returns q = (1 - w) s-bar + w e.
eqcp_q <- function(sh) {
  sbar <- Reduce(`+`, lapply(SIM$samples, function(j) { sp <- sh$soup_peak[[as.character(j)]]; sp / sum(sp) })) / length(SIM$samples)
  (1 - SIM$w) * sbar + SIM$w * sh$e
}
null_file <- function(scenario, s) file.path(SIM$sim_dir, "null", scenario, sprintf("sample%d.rds", s))

# ---- RNG seeds ----------------------------------------------------------------
# One integer per (seed, layer, sample): layer 0 = planting, 1-8 = Phase 4
# scenarios, 9-16 = Phase 4b scenarios (SIM$scenarios$rng_layer), 60-63
# method / clustering seeds, 70 one-per-pool pick, 99 = plan. Recorded in
# the plan.
rng_seed <- function(seed, layer, sample = 0L) {
  as.integer(SIM$base_seed + 100000L * seed + 1000L * layer + sample)
}
scenario_index <- function(name) {
  i <- match(name, SIM$scenarios$name)
  if (is.na(i)) stop("Unknown scenario ", name)
  i
}
# RNG seed of a scenario's draws for one sample (vectorised over s): its
# rng_layer; family "eq" uses seed slot 0 (one draw per sample, independent
# of seed, split and group; design B). For the Phase 4 rows this equals
# rng_seed(seed, row index, s), as before the refactor.
scenario_rng_seed <- function(seed, name, s) {
  i <- scenario_index(name)
  if (is.na(SIM$scenarios$rng_layer[i])) stop("Scenario ", name, " has no random draws (no RNG layer)")
  rng_seed(if (SIM$scenarios$family[i] == "eq") 0L else seed, SIM$scenarios$rng_layer[i], s)
}
# The 8 Phase 4 scenarios (the primary grid).
primary_scenarios <- function() SIM$scenarios[SIM$scenarios$family == "primary", ]

# ---- Empty-droplet peak (04e rule) -----------------------------------------
# n: UMI totals of non-cell barcodes. Mode of a kernel density (bw 0.05) of
# log10(n) over 10 <= n < 1000; window [ceil(mode/2), floor(2*mode)];
# t = median n in the window.
empty_window <- function(n) {
  le <- log10(n[n >= 10 & n < 1000])
  d <- stats::density(le, bw = 0.05)
  mode_umis <- 10^d$x[which.max(d$y)]
  win <- c(ceiling(mode_umis / 2), floor(mode_umis * 2))
  in_win <- n >= win[1] & n <= win[2]
  list(mode = mode_umis, lo = win[1], hi = win[2], in_window = in_win, t = stats::median(n[in_win]))
}

# ---- Splits (design section 3) -----------------------------------------------
# All 5-vs-6 splits of the 11 samples balanced on stage, on each multi-sample
# pool (split across groups) and on sequencing batch (per level the groups
# differ by <= 1). The first sample is always in group "X" so each unordered
# split appears once; the plan then draws which side is group B.
balanced_splits <- function(meta) {
  n <- nrow(meta)
  bal <- function(v, in_b) {
    lv <- unique(v)
    all(abs(table(factor(v[in_b], lv)) - table(factor(v[!in_b], lv))) <= 1)
  }
  multi <- names(which(table(meta$pool) > 1))
  out <- list()
  for (m in 0:(2^(n - 1) - 1)) {
    in_y <- c(FALSE, as.logical(bitwAnd(m, 2^(0:(n - 2))) > 0))
    if (!(sum(in_y) %in% c(5, 6))) next
    if (!bal(meta$stage, in_y) || !bal(as.character(meta$seq_batch), in_y)) next
    if (!all(vapply(multi, function(p) bal(rep(p, sum(meta$pool == p)), in_y[meta$pool == p]), TRUE))) next
    out[[length(out) + 1]] <- meta$sample[in_y]
  }
  out
}

# ---- k and truth ---------------------------------------------------------------
# k_j so that the median clean cell (native library med_L) reaches extra
# fraction f, given native cell ambient c * t (design section 7).
k_for <- function(f, c, med_L, t) f / (1 - f) * med_L / (c * t)

# ---- Random draws ---------------------------------------------------------------
# M + draws, where column j of the draws ~ Multinomial(totals[j], prob).
# Built block by block (2026-10-03, Step 4.2): contiguous column blocks of
# about SIM$block_counts counts each; per block, gene indices are drawn by
# sample.int() (one uniform per draw), aggregated into a sparse block, added
# to M's block and kept; the blocks are bound at the end. Peak memory is
# about M + 2 x result, instead of several full-size copies (the earlier
# all-at-once version, and a block version that joined blocks with cbind,
# were both killed at the 10 GiB cap for sample 28 at c1_f0.10). Draws are consumed in column order, as before, so results are
# the same as the earlier version for the same RNG state.
add_multinom_blocks <- function(M, totals, prob, block_counts = SIM$block_counts) {
  G <- length(prob)
  n <- ncol(M)
  if (length(totals) != n || nrow(M) != G) stop("add_multinom_blocks: dimension mismatch")
  totals <- as.numeric(totals)
  start_cum <- cumsum(totals) - totals                  # counts before each column
  blk <- floor(start_cum / block_counts)                # contiguous blocks
  out <- vector("list", length(unique(blk)))
  for (b in seq_along(out)) {
    cols <- which(blk == unique(blk)[b])
    m <- totals[cols]
    Mb <- M[, cols, drop = FALSE]
    if (sum(m) > 0) {
      genes <- sample.int(G, sum(m), replace = TRUE, prob = prob)
      Mb <- Mb + Matrix::sparseMatrix(i = genes, j = rep(seq_along(cols), m), x = 1,
                                      dims = c(G, length(cols)))
      rm(genes)
    }
    out[[b]] <- Mb
  }
  # Direct assembly of the result's dgCMatrix slots (do.call(cbind, ...)
  # over ~40 blocks made several full-size copies and was killed at the
  # 10 GiB cap). Blocks are column-contiguous with sorted row indices, so
  # concatenating their slots gives the same matrix; each block is freed
  # as soon as it is copied. validObject() confirms sorted row indices and
  # valid column pointers.
  nnz_b <- vapply(out, function(m) length(m@x), 0)
  total <- sum(nnz_b)
  if (total > .Machine$integer.max) stop("add_multinom_blocks: too many non-zeros for a dgCMatrix")
  i_all <- integer(total)
  x_all <- numeric(total)
  p_all <- integer(n + 1)
  pos <- 0L
  colpos <- 0L
  for (b in seq_along(out)) {
    m <- out[[b]]
    out[b] <- list(NULL)
    k <- length(m@x)
    if (k > 0) {
      idx <- pos + seq_len(k)
      i_all[idx] <- m@i
      x_all[idx] <- m@x
    }
    nc <- ncol(m)
    p_all[colpos + 1L + seq_len(nc)] <- pos + m@p[-1]
    pos <- pos + as.integer(k)
    colpos <- colpos + nc
    rm(m)
  }
  res <- new("dgCMatrix", i = i_all, p = p_all, x = x_all, Dim = c(as.integer(G), as.integer(n)),
             Dimnames = dimnames(M))
  rm(i_all, x_all, p_all)
  methods::validObject(res, complete = TRUE)
  res
}

# Binomial thinning in place on a dgCMatrix: entries in rows with a
# probability in p_gene (named by row index; others untouched) and in
# columns `cols` become Binomial(x, p_gene[row]).
thin_entries <- function(M, p_gene, cols) {
  rows <- as.integer(names(p_gene))
  col_of <- rep(seq_len(ncol(M)), diff(M@p))
  sel <- which((M@i + 1L) %in% rows & col_of %in% cols)
  if (length(sel)) {
    p <- p_gene[as.character(M@i[sel] + 1L)]
    M@x[sel] <- as.numeric(stats::rbinom(length(sel), M@x[sel], p))
  }
  Matrix::drop0(M)
}

# ---- Loading a simulated sample ---------------------------------------------
# Returns list(cells, noncell, cell_meta, n_noncell_native, scenario_meta)
# for (seed, scenario, sample); scenario "null" = base data.
# Group membership comes from the seed's plan, never from which files exist
# (2026-10-04): a group B sample in a scenario with f > 0 must have its
# scenario file (stop if missing, instead of silently returning f = 0
# data), and a group A sample must not have one (stop: a stale file).
# Phase 4b step 5: groups "both" -> every sample must have its scenario file
# (stop if missing; no f0 data for group A); source "base" (null version of
# a "both" scenario) -> seed must be NA, and the sample's null file (base
# cells + added layer) must exist; null_f0 (source "base", f = 0) -> seed
# must be NA, the base data (no file), as "null". Groups "B" is unchanged.
load_sim_sample <- function(seed, scenario, s) {
  base <- readRDS(base_file(s))
  if (scenario == "null") return(c(base[c("cells", "noncell", "cell_meta")], list(scenario_meta = NULL)))
  i <- scenario_index(scenario)
  if (SIM$scenarios$source[i] == "base") {
    if (!is.na(seed)) stop("Scenario ", scenario, " is a null version (base data): call with seed = NA")
    if (SIM$scenarios$f[i] == 0) return(c(base[c("cells", "noncell", "cell_meta")], list(scenario_meta = NULL)))
    f <- null_file(scenario, s)
    if (!file.exists(f)) stop("Missing null scenario file for sample ", s, ": ", f)
    sc <- readRDS(f)
    return(list(cells = sc$cells, noncell = sc$noncell, cell_meta = cbind(base$cell_meta, sc$cell_added),
                scenario_meta = sc$meta))
  }
  in_B <- s %in% readRDS(plan_file(seed))$group_B
  planted <- readRDS(layer_file(seed, "planted", s))
  out <- list(cells = planted$cells, noncell = base$noncell, cell_meta = base$cell_meta, scenario_meta = NULL)
  if (SIM$scenarios$f[i] > 0) {
    f <- layer_file(seed, scenario, s)
    both <- SIM$scenarios$groups[i] == "both"
    if (both && !file.exists(f))
      stop("Missing scenario file for sample ", s, " (group ", if (in_B) "B" else "A", "; both groups contaminated): ", f)
    if (!both && in_B && !file.exists(f)) stop("Missing scenario file for group B sample ", s, ": ", f)
    if (!both && !in_B && file.exists(f)) stop("Unexpected scenario file for group A sample ", s, ": ", f)
    if (in_B || both) {
      sc <- readRDS(f)
      out$cells <- sc$cells
      out$noncell <- sc$noncell
      out$cell_meta <- cbind(base$cell_meta, sc$cell_added)
      out$scenario_meta <- sc$meta
    }
  }
  out
}

# Barcodes / UMIs in the tools' default soup ranges (design section 7):
# SoupX 0 < n < 100; OSCA ambientProfileEmpty n <= 100 (zero-count adds nothing).
soup_range_counts <- function(n) {
  sx <- n > 0 & n < 100
  os <- n > 0 & n <= 100
  c(soupx_bc = sum(sx), soupx_umis = sum(n[sx]), osca_bc = sum(os), osca_umis = sum(n[os]))
}
# Flag per design section 7: "empty" if either default range has fewer than
# 10,000 barcodes or 100,000 UMIs; "degenerate" if only barcodes with native
# n = 1 remain in the SoupX range (max_native_n_left = largest native count
# still inside it); else "ok".
soup_range_flag <- function(cnt, max_native_n_left) {
  empty <- cnt[["soupx_bc"]] < SIM$soup_fail_bc || cnt[["soupx_umis"]] < SIM$soup_fail_umis ||
    cnt[["osca_bc"]] < SIM$soup_fail_bc || cnt[["osca_umis"]] < SIM$soup_fail_umis
  if (empty) "empty" else if (max_native_n_left <= 1) "degenerate" else "ok"
}
