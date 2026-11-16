# 04_sim_generate.R
# Phase 4, Step 4.2 (docs/phase4_design.md v4, sections 6-7): generate one
# simulated sample for one seed and layer. One sample per R process.
#
# LAYER=planted: binomial thinning of the native counts (section 6). For
#   each tested type T and planted gene g: in group A samples, thin T's
#   clean cells for "up in B" genes; in group B samples, thin them for
#   "down in B" genes; count ~ Binomial(count, 2^-|log2FC|). Nothing else
#   changes (other genes, other cells, empty droplets). RNG seed
#   rng_seed(seed, 0, sample), so all scenarios of a seed share it.
#   Writes data/intermediate/04_sim/seed<k>/planted/sample<N>.rds (cells).
# LAYER=<scenario> (f > 0; group B samples only, others exit with a note):
#   added soup from q_j on top of the planted cells and the native non-cell
#   droplets (section 7):
#     every non-cell barcode with n UMIs gets Multinomial(round(k n), q_j);
#     every cell (all colData cells) gets A_c ~ Poisson(k c t), then
#     Multinomial(A_c, q_j);
#   k from the plan. RNG seed rng_seed(seed, scenario index, sample).
#   Records per cell: A_c, expected total k c t, f_c = k c t / (L + k c t),
#   rho_c = c t / L (native, by construction); per sample: planted rho gap
#   (mean over clean cells of f_c (1 - rho_c)), soup-range counts after the
#   addition and the empty / degenerate flag.
#   Writes data/intermediate/04_sim/seed<k>/<scenario>/sample<N>.rds
#   (cells, noncell, cell_added, meta) and a one-line CSV in
#   results/04_sim/seed<k>/<scenario>/sample<N>.csv.
#
# Phase 4b B, equal contamination (step 5 code; run in step 6), c = 6,
# f = 0.05, both groups:
# LAYER=eq_added (SAMPLE only; no seed, no plan): the sample's added layer,
#   ONE draw per sample with RNG scenario_rng_seed(., "eq_c6_f0.05", sample)
#   = rng_seed(0, 9, sample) (independent of seed, split and group), by the
#   existing rule: q_j = (1 - w) s_j / sum(s_j) + w e (shared.rds: own
#   peak-window soup + pooled erythroid; the plan's formula),
#   k_j = k_for(0.05, 6, med_L_j, t_j); non-cell barcodes get
#   Multinomial(round(k n), q_j), cells A_c ~ Poisson(k c t), then
#   Multinomial(A_c, q_j), drawn in the same order as a Phase 4 scenario
#   but onto zero matrices, so only the additions are stored. The added
#   counts do not depend on the cells' own counts, so the same layer adds
#   to base or planted cells. Writes
#   data/intermediate/04_sim/eq_c6_f0.05/added_sample<N>.rds (noncell_added,
#   cells_added, cell_added, meta) and results/04_sim/eq_c6_f0.05/
#   added_sample<N>.csv.
# LAYER=eq_c6_f0.05 (SEED, SAMPLE; every sample, both groups): the seed's
#   planted cells + cells_added, base non-cell droplets + noncell_added ->
#   data/intermediate/04_sim/seed<k>/eq_c6_f0.05/sample<N>.rds (cells,
#   noncell, cell_added, meta) and results/04_sim/seed<k>/eq_c6_f0.05/
#   sample<N>.csv.
# LAYER=eq_null_c6_f0.05 (SAMPLE only): base cells + cells_added, base
#   non-cell + noncell_added -> data/intermediate/04_sim/null/
#   eq_null_c6_f0.05/sample<N>.rds and results/04_sim/null/
#   eq_null_c6_f0.05/sample<N>.csv.
# Common-profile control (design B; run because E1 failed, docs/decision_log.md,
# 2026-10-17), null version only:
# LAYER=eqcp_added (SAMPLE only): as eq_added, but q = eqcp_q() (the same
#   q = (1 - w) s-bar + w e for every sample, s-bar = mean over the 11
#   samples of s_j / sum(s_j)), the same k_j, RNG scenario_rng_seed(.,
#   "eqcp_null_c6_f0.05", sample) = rng_seed(0, 16, sample). Writes
#   data/intermediate/04_sim/eqcp_c6_f0.05/added_sample<N>.rds and
#   results/04_sim/eqcp_c6_f0.05/added_sample<N>.csv.
# LAYER=eqcp_null_c6_f0.05 (SAMPLE only): as eq_null_c6_f0.05 from that
#   layer -> data/intermediate/04_sim/null/eqcp_null_c6_f0.05/
#   sample<N>.rds and results/04_sim/null/eqcp_null_c6_f0.05/sample<N>.csv.
# Both scenario files carry the added layer's meta (incl. its RNG seed), the
# md5 of the added-layer file they were built from, and the realised median
# added fraction of clean cells on their own libraries
# (f_median_clean_realised_own_L; k_j uses base libraries, see design B).
# Phase 4b C, composition mismatch (step 7; docs/phase4b_design.md C):
# LAYER=mm_<w>_c6_f<f> (SEED, SAMPLE; group B only, group A exits with a
#   note): the anchor scenario's (SIM$scenarios$anchor: c6_f0.10 or
#   c6_f0.05) non-cell matrix and per-cell added totals A_c are reused
#   unchanged; only the cells' added composition is drawn again, from
#   q_cell,j = (1 - w_cell) s_j / sum(s_j) + w_cell e (the plan's formula with
#   w_cell; stops unless w = 0.5 gives the plan's q_j): Multinomial(A_c,
#   q_cell,j) onto a zero matrix (RNG scenario_rng_seed(seed, layer, sample),
#   layers 10-15), added to the planted cells. Writes data/intermediate/
#   04_sim/seed<k>/<layer>/sample<N>.rds (cells = planted + cells_added,
#   noncell = the anchor's, cell_added = the anchor's per-cell totals table
#   unchanged, cells_added = the new per-cell additions, meta) and
#   results/04_sim/seed<k>/<layer>/sample<N>.csv. meta = the anchor's meta
#   with scenario and rng_seed replaced, plus w_cell, anchor,
#   anchor_rng_seed, anchor_file_md5 and the exposure of q_cell,j vs q_j
#   (cosine, Jensen-Shannon divergence in bits, top-100 overlap).
#
# OUT_FILE=<path> (optional) writes the sample's .rds there instead and
# skips the results CSV; used by check 04k to regenerate a file and compare.
# Every draw is seeded by rng_seed(seed, layer, sample) only (layer 0 =
# planting; SIM$scenarios$rng_layer for a scenario), never by run order, so
# re-running one sample reproduces its file exactly.
#
# Run from the project root (planted for all 11 samples first):
#   docker run --rm --name ambient-sim --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e SEED=1 -e LAYER=planted -e SAMPLE=16 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.2 Rscript analysis/04_sim_generate.R

source("analysis/sim_helpers.R")
check_root()
suppressPackageStartupMessages(library(Matrix))
seed <- as.integer(Sys.getenv("SEED"))
out_override <- Sys.getenv("OUT_FILE")
out_path <- function(lyr) if (nzchar(out_override)) out_override else layer_file(seed, lyr, s)
layer <- Sys.getenv("LAYER")
s <- as.integer(Sys.getenv("SAMPLE"))
no_seed <- layer %in% c("eq_added", "eq_null_c6_f0.05", "eqcp_added", "eqcp_null_c6_f0.05")   # seed-independent layers
if ((is.na(seed) && !no_seed) || is.na(s) || !(s %in% SIM$samples) || !nzchar(layer)) {
  stop("Set SEED, LAYER (planted or a scenario name) and SAMPLE.")
}
t0 <- Sys.time()
secs <- function() round(as.numeric(difftime(Sys.time(), t0, units = "secs")))

# ---- Equal contamination (Phase 4b B) ------------------------------------------
EQ <- "eq_c6_f0.05"
EQCP <- "eqcp_null_c6_f0.05"
if (layer %in% c("eq_added", "eqcp_added")) {
  cp <- layer == "eqcp_added"
  sc_add <- if (cp) EQCP else EQ
  i_eq <- scenario_index(sc_add)
  cc <- SIM$scenarios$c[i_eq]; f_eq <- SIM$scenarios$f[i_eq]
  rng <- scenario_rng_seed(NA, sc_add, s)
  sh <- readRDS(shared_file())
  if (cp) {
    q <- eqcp_q(sh)   # the same q for every sample
  } else {
    sp <- sh$soup_peak[[as.character(s)]]
    q <- (1 - SIM$w) * sp / sum(sp) + SIM$w * sh$e
  }
  if (abs(sum(q) - 1) > 1e-8) stop("q_j does not sum to 1 for sample ", s)
  t_j <- unname(sh$t[as.character(s)]); med_L <- unname(sh$med_L[as.character(s)])
  k <- k_for(f_eq, cc, med_L, t_j)
  base <- readRDS(base_file(s))
  n_native <- colSums(base$noncell)
  zero <- function(M) Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0), dims = dim(M),
                                           dimnames = dimnames(M))
  set.seed(rng)
  add_n <- round(k * n_native)
  noncell_added <- add_multinom_blocks(zero(base$noncell), add_n, q)
  mu <- k * cc * t_j
  A_c <- rpois(ncol(base$cells), mu)
  cells_added <- add_multinom_blocks(zero(base$cells), A_c, q)
  L <- base$cell_meta$L
  f_c <- mu / (L + mu)
  rho_c <- cc * t_j / L
  clean <- base$cell_meta$clean
  n_new <- n_native + add_n
  cnt <- soup_range_counts(n_new)
  in_sx <- n_new > 0 & n_new < 100
  max_native_left <- if (any(in_sx)) max(n_native[in_sx]) else 0
  meta <- data.frame(scenario = sc_add, sample = s, c = cc, f = f_eq, k = k, t = t_j, med_L = med_L, rng_seed = rng,
                     expected_cell_total = mu, mean_A_c = mean(A_c),
                     f_median_clean_expected = median(f_c[clean]),
                     f_median_clean_realised = median((A_c / (L + A_c))[clean]),
                     planted_rho_gap = mean((f_c * (1 - rho_c))[clean]),
                     native_rho_median_clean = median(rho_c[clean]),
                     noncell_added = sum(add_n), cell_added = sum(A_c),
                     t(cnt), max_native_n_in_soupx = max_native_left,
                     soup_range_flag = soup_range_flag(cnt, max_native_left))
  out_f <- if (nzchar(out_override)) out_override else if (cp) eqcp_added_file(s) else eq_added_file(s)
  save_atomic(list(noncell_added = noncell_added, cells_added = cells_added,
                   cell_added = data.frame(A_c = A_c, expected_total = mu, f_c = f_c, rho_c = rho_c),
                   q = q, meta = meta), out_f)
  if (!nzchar(out_override))
    save_atomic(meta, file.path(SIM$res_dir, if (cp) "eqcp_c6_f0.05" else EQ, sprintf("added_sample%d.csv", s)), write.csv, row.names = FALSE)
  cat(sprintf("Equal contamination%s, added layer, sample %d: k = %.2f; added %.1fM (non-cell) + %.1fM (cells); median f (clean) %.4f expected, %.4f realised; soup range %s; rng %d; %d s\n",
              if (cp) " (common profile)" else "", s, k, sum(add_n) / 1e6, sum(A_c) / 1e6, meta$f_median_clean_expected, meta$f_median_clean_realised,
              meta$soup_range_flag, rng, secs()))
  cat("Done.\n")
  quit(save = "no")
}
if (layer %in% c(EQ, "eq_null_c6_f0.05", EQCP)) {
  af <- if (layer == EQCP) eqcp_added_file(s) else eq_added_file(s)
  if (!file.exists(af)) stop("Missing ", af, "; run LAYER=", if (layer == EQCP) "eqcp_added" else "eq_added", " first.")
  added <- readRDS(af)
  base <- readRDS(base_file(s))
  if (layer == EQ) {
    if (!file.exists(plan_file(seed))) stop("Missing ", plan_file(seed), "; run 04_sim_plan.R first.")
    pf <- layer_file(seed, "planted", s)
    if (!file.exists(pf)) stop("Missing ", pf, "; run LAYER=planted first.")
    cells0 <- readRDS(pf)$cells
    grp <- if (s %in% readRDS(plan_file(seed))$group_B) "B" else "A"
    out_f <- out_path(layer)
    res_f <- file.path(SIM$res_dir, sprintf("seed%d", seed), layer, sprintf("sample%d.csv", s))
  } else {
    cells0 <- base$cells
    grp <- NA
    out_f <- if (nzchar(out_override)) out_override else null_file(layer, s)
    res_f <- file.path(SIM$res_dir, "null", layer, sprintf("sample%d.csv", s))
  }
  if (!identical(dim(cells0), dim(added$cells_added)) || !identical(dim(base$noncell), dim(added$noncell_added)))
    stop("Added layer dimensions do not match sample ", s)
  # Realised median added fraction of clean cells on THIS version's own
  # libraries (planted or base; the added layer's meta uses base libraries),
  # for the step 6 check (0.05 +/- 0.002; design B implementation note).
  A_c <- added$cell_added$A_c
  L_own <- Matrix::colSums(cells0)
  meta <- cbind(data.frame(seed = seed, layer = layer, group = grp, added_file_md5 = unname(tools::md5sum(af)),
                           f_median_clean_realised_own_L = median((A_c / (L_own + A_c))[base$cell_meta$clean])),
                added$meta)
  save_atomic(list(cells = cells0 + added$cells_added, noncell = base$noncell + added$noncell_added,
                   cell_added = added$cell_added, meta = meta), out_f)
  if (!nzchar(out_override)) save_atomic(meta, res_f, write.csv, row.names = FALSE)
  cat(sprintf("Seed %s, %s, sample %d (group %s): built from %s (rng %d); %d s\n",
              seed, layer, s, grp, af, added$meta$rng_seed, secs()))
  cat("Done.\n")
  quit(save = "no")
}

# ---- Composition mismatch (Phase 4b C) -------------------------------------------
if (startsWith(layer, "mm_")) {
  sc <- SIM$scenarios[scenario_index(layer), ]
  if (sc$family != "mm") stop("Not a mismatch scenario: ", layer)
  if (!file.exists(plan_file(seed))) stop("Missing ", plan_file(seed), "; run 04_sim_plan.R first.")
  plan <- readRDS(plan_file(seed))
  if (!(s %in% plan$group_B)) {
    cat(sprintf("Seed %d, %s, sample %d: group A, no added soup (uses the planted layer).\nDone.\n", seed, layer, s))
    quit(save = "no")
  }
  af <- layer_file(seed, sc$anchor, s)
  pf <- layer_file(seed, "planted", s)
  if (!file.exists(af)) stop("Missing anchor file ", af)
  if (!file.exists(pf)) stop("Missing ", pf, "; run LAYER=planted first.")
  sh <- readRDS(shared_file())
  sp <- sh$soup_peak[[as.character(s)]]
  q_of <- function(w) (1 - w) * sp / sum(sp) + w * sh$e
  q_j <- plan$q_j[[as.character(s)]]
  if (max(abs(q_of(SIM$w) - q_j)) > 1e-12) stop("q_j at w = ", SIM$w, " differs from the plan, sample ", s)
  q_cell <- q_of(sc$w_cell)
  if (abs(sum(q_cell) - 1) > 1e-8) stop("q_cell does not sum to 1 for sample ", s)
  anchor <- readRDS(af)
  anchor$cells <- NULL
  if (!identical(anchor$meta$scenario, sc$anchor) || anchor$meta$sample != s || anchor$meta$seed != seed)
    stop("Anchor meta does not match ", sc$anchor, ", seed ", seed, ", sample ", s)
  cells0 <- readRDS(pf)$cells
  A_c <- anchor$cell_added$A_c
  if (length(A_c) != ncol(cells0)) stop("Anchor A_c does not match the planted cells, sample ", s)
  rng <- scenario_rng_seed(seed, layer, s)
  set.seed(rng)
  cells_added <- add_multinom_blocks(Matrix::sparseMatrix(i = integer(0), j = integer(0), x = numeric(0),
                                                          dims = dim(cells0), dimnames = dimnames(cells0)),
                                     A_c, q_cell)
  jsd <- function(p, q) {
    m <- (p + q) / 2
    kl <- function(a, b) { i <- a > 0; sum(a[i] * log2(a[i] / b[i])) }
    0.5 * kl(p, m) + 0.5 * kl(q, m)
  }
  meta <- anchor$meta
  meta$scenario <- layer
  meta$rng_seed <- rng
  meta <- cbind(meta, data.frame(w_cell = sc$w_cell, anchor = sc$anchor, anchor_rng_seed = anchor$meta$rng_seed,
                                 anchor_file_md5 = unname(tools::md5sum(af)),
                                 cosine_q_cell_q_j = sum(q_cell * q_j) / sqrt(sum(q_cell^2) * sum(q_j^2)),
                                 jsd_bits_q_cell_q_j = jsd(q_cell, q_j),
                                 top100_overlap_q_cell_q_j = length(intersect(order(q_cell, decreasing = TRUE)[1:100],
                                                                              order(q_j, decreasing = TRUE)[1:100]))))
  dir.create(dirname(out_path(layer)), recursive = TRUE, showWarnings = FALSE)
  save_atomic(list(cells = cells0 + cells_added, noncell = anchor$noncell, cell_added = anchor$cell_added,
                   cells_added = cells_added, meta = meta), out_path(layer))
  if (!nzchar(out_override)) {
    out <- file.path(SIM$res_dir, sprintf("seed%d", seed), layer)
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    save_atomic(meta, file.path(out, sprintf("sample%d.csv", s)), write.csv, row.names = FALSE)
  }
  cat(sprintf("Seed %d, %s, sample %d: w_cell %.2f from %s (rng %d); added %.1fM to cells; cosine %.4f, JSD %.4f bits vs q_j; %d s\n",
              seed, layer, s, sc$w_cell, sc$anchor, rng, sum(A_c) / 1e6, meta$cosine_q_cell_q_j,
              meta$jsd_bits_q_cell_q_j, secs()))
  cat("Done.\n")
  quit(save = "no")
}

if (!file.exists(plan_file(seed))) stop("Missing ", plan_file(seed), "; run 04_sim_plan.R first.")
plan <- readRDS(plan_file(seed))

# ---- Planting layer -------------------------------------------------------------
if (layer == "planted") {
  set.seed(rng_seed(seed, 0, s))
  base <- readRDS(base_file(s))
  cells <- base$cells
  in_B <- s %in% plan$group_B
  thin_dir <- if (in_B) "down" else "up"
  log <- list()
  for (ct in SIM$tested) {
    pl <- plan$planted[plan$planted$celltype == ct & plan$planted$direction == thin_dir, ]
    cols <- which(base$cell_meta$clean & base$cell_meta$celltype == ct)
    if (!nrow(pl) || !length(cols)) next
    before <- rowSums(cells[pl$gene_index, cols, drop = FALSE])
    cells <- thin_entries(cells, setNames(pl$p_thin, pl$gene_index), cols)
    after <- rowSums(cells[pl$gene_index, cols, drop = FALSE])
    log[[ct]] <- data.frame(celltype = ct, gene_index = pl$gene_index, p_thin = pl$p_thin,
                            before = before, after = after)
  }
  dir.create(dirname(out_path("planted")), recursive = TRUE, showWarnings = FALSE)
  save_atomic(list(cells = cells, thinning = do.call(rbind, log), group = if (in_B) "B" else "A"),
          out_path("planted"))
  cat(sprintf("Seed %d, planted, sample %d (group %s): thinned %s genes in %d tested types; %d s\n",
              seed, s, if (in_B) "B" else "A", thin_dir, nrow(do.call(rbind, log)), length(log), secs()))
  cat("Done.\n")
  quit(save = "no")
}

# ---- Scenario layer (added soup) -------------------------------------------------
sc <- primary_scenarios()
sc <- sc[sc$name == layer, ]
if (nrow(sc) != 1 || sc$f == 0) stop("LAYER must be 'planted', a Phase 4 scenario with f > 0, eq_added, eq_c6_f0.05, eq_null_c6_f0.05, eqcp_added, eqcp_null_c6_f0.05 or a mismatch scenario (mm_*): ", layer)
if (!(s %in% plan$group_B)) {
  cat(sprintf("Seed %d, %s, sample %d: group A, no added soup (uses the planted layer).\nDone.\n", seed, layer, s))
  quit(save = "no")
}
pf <- layer_file(seed, "planted", s)
if (!file.exists(pf)) stop("Missing ", pf, "; run LAYER=planted first.")
set.seed(scenario_rng_seed(seed, layer, s))
kr <- plan$k[plan$k$scenario == layer & plan$k$sample == s, ]
if (nrow(kr) != 1) stop("No k in the plan for ", layer, ", sample ", s)
k <- kr$k
cc <- sc$c
t_j <- kr$t
q <- plan$q_j[[as.character(s)]]

base <- readRDS(base_file(s))
cells <- readRDS(pf)$cells
noncell <- base$noncell
n_native <- colSums(noncell)
base$cells <- NULL

# Non-cell barcodes: deterministic totals round(k n).
add_n <- round(k * n_native)
noncell <- add_multinom_blocks(noncell, add_n, q)
# Cells: Poisson totals with mean k c t.
mu <- k * cc * t_j
A_c <- rpois(ncol(cells), mu)
cells <- add_multinom_blocks(cells, A_c, q)

L <- base$cell_meta$L
f_c <- mu / (L + mu)
rho_c <- cc * t_j / L
clean <- base$cell_meta$clean
n_new <- n_native + add_n
cnt <- soup_range_counts(n_new)
in_sx <- n_new > 0 & n_new < 100
max_native_left <- if (any(in_sx)) max(n_native[in_sx]) else 0
flag <- soup_range_flag(cnt, max_native_left)
meta <- data.frame(seed = seed, scenario = layer, sample = s, c = cc, f = sc$f, k = k, t = t_j,
                   med_L = kr$med_L, rng_seed = scenario_rng_seed(seed, layer, s),
                   expected_cell_total = mu, mean_A_c = mean(A_c),
                   f_median_clean_expected = median(f_c[clean]),
                   f_median_clean_realised = median((A_c / (L + A_c))[clean]),
                   planted_rho_gap = mean((f_c * (1 - rho_c))[clean]),
                   native_rho_median_clean = median(rho_c[clean]),
                   noncell_added = sum(add_n), cell_added = sum(A_c),
                   t(cnt), max_native_n_in_soupx = max_native_left, soup_range_flag = flag)
cell_added <- data.frame(A_c = A_c, expected_total = mu, f_c = f_c, rho_c = rho_c)
dir.create(dirname(out_path(layer)), recursive = TRUE, showWarnings = FALSE)
save_atomic(list(cells = cells, noncell = noncell, cell_added = cell_added, meta = meta), out_path(layer))
if (!nzchar(out_override)) {
  out <- file.path(SIM$res_dir, sprintf("seed%d", seed), layer)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save_atomic(meta, file.path(out, sprintf("sample%d.csv", s)), write.csv, row.names = FALSE)
}
cat(sprintf("Seed %d, %s, sample %d: k = %.2f; added %.1fM (non-cell) + %.1fM (cells); median f (clean) %.4f expected, %.4f realised; soup range %s; %d s\n",
            seed, layer, s, k, sum(add_n) / 1e6, sum(A_c) / 1e6, meta$f_median_clean_expected,
            meta$f_median_clean_realised, flag, secs()))
cat("Done.\n")
