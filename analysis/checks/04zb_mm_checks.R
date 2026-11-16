# 04zb_mm_checks.R
# Phase 4b step 7 (docs/phase4b_design.md C, "Composition-only check"; author
# changes 2026-10-15: the mm file stores its own per-cell additions, and
# cells - planted must equal them exactly with totals = the anchor's A_c):
# checks of the composition-mismatch data before any method touches it. One
# unit per R process; then LAYER=summary. Any failing unit exits 1
# (scripts/run_steps.sh stops). A failure stops the work and is reported;
# only the author can decide on it (frozen 4b policy, cap 2 across 4b). Rows
# the author has listed in analysis/checks/04b_known_exceptions.csv (script
# 04zb) are reported by the summary as KNOWN EXCEPTION, never PASS, under the
# same strict matching as 04k (added 2026-10-15, author decision; see the
# summary section). The per-unit rows and their exit status are unchanged.
#
# Independence, as in 04k / 04z: q_cell,j is recomputed with this script's
# own code (s_j from base non-cell counts in check 04e's peak window, e from
# clean erythroid cells by colData read directly from the cache), and so are
# the RNG seed formula, the exposure measures and the composition test.
# Shared with analysis/sim_helpers.R (sourced into a separate environment H):
# file paths and load_sim_sample() (tested, not trusted); the scenario table
# is compared with this script's own copy.
#
# LAYER=qref: own s_j (normalised) and e for all 11 samples; q at w = 0.5
#   must equal 04z's q_own.rds (max |diff| < 1e-12). Writes q_parts.rds.
# LAYER=mm SEED=k SCENARIO=<mm name> SAMPLE=N (group B samples only):
#   loader returns this file's cells and non-cell droplets (compared first,
#   then freed); dims / dimnames = base; base barcodes and clean flag =
#   colData; non-cell matrix identical() to the anchor's; cell_added (per-
#   cell totals table) identical() to the anchor's; colSums(cells_added) ==
#   anchor A_c exactly; the anchor's own added totals (colSums(anchor cells)
#   - colSums(planted)) == A_c; cells identical() to planted + cells_added
#   (so cells - planted == stored additions exactly); additions non-negative
#   integers; pooled added composition vs own q_cell,j (genes with expected
#   >= 50; max |z| <= qnorm(1 - 0.001 / (2 m)), as 04k), and the same z vs
#   own q_j (w = 0.5; descriptive only, shows the test separates the two);
#   meta: every anchor meta column except scenario and rng_seed identical,
#   scenario = this one, rng_seed = own formula (20261003 + 100000 seed +
#   1000 layer + N, layers 10-15), anchor_rng_seed = anchor's, anchor file
#   md5 = recorded, w_cell = own, exposure (cosine, JSD bits, top-100
#   overlap of q_cell,j vs q_j) = own computation (1e-9).
# LAYER=reproduce REPRO_LAYER=<mm name> SEED=k SAMPLE=N: regenerate with
#   analysis/04_sim_generate.R into a temporary file (OUT_FILE); identical()
#   and md5 equal to the stored file.
# LAYER=summary: every expected row present (group B per seed from the
#   plans x 6 scenarios, plus results/checks/04zb_mm_checks/
#   reproduce_list.txt) and passing; the mm folders hold exactly the
#   expected group B files (no group A file, nothing else); exposure table
#   (per scenario and group B sample, and the group B mean per seed);
#   seed-1 exposure reproduces check 04s (exposure.csv, 1e-9; a pass
#   condition); composition z summary. Writes exposure.csv, summary.txt.
#   Exits 1 on any failure.
# Output: results/checks/04zb_mm_checks/.
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache \
#     -e LAYER=mm -e SEED=1 -e SCENARIO=mm_w0.00_c6_f0.10 -e SAMPLE=28 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/checks/04zb_mm_checks.R

if (!file.exists(".project-root")) stop("Run this script from the project root.")
suppressPackageStartupMessages(library(Matrix))
H <- new.env()
sys.source("analysis/sim_helpers.R", envir = H)

# ---- Own copies of the constants (design C) ---------------------------------
SAMPLES <- c(16, 33, 34, 35, 24, 25, 28, 17, 29, 36, 37)
ERY <- c("Erythroid1", "Erythroid2", "Erythroid3")
W <- 0.5
MM <- data.frame(name = c("mm_w0.00_c6_f0.10", "mm_w0.25_c6_f0.10", "mm_w0.75_c6_f0.10", "mm_w1.00_c6_f0.10",
                          "mm_w0.25_c6_f0.05", "mm_w0.75_c6_f0.05"),
                 w_cell = c(0, 0.25, 0.75, 1, 0.25, 0.75), c = 6, f = c(rep(0.10, 4), rep(0.05, 2)),
                 anchor = c(rep("c6_f0.10", 4), rep("c6_f0.05", 2)), rng_layer = 10:15, stringsAsFactors = FALSE)
own_rng <- function(seed, lyr, s) as.integer(20261003L + 100000L * seed + 1000L * lyr + s)
h_mm <- H$SIM$scenarios[H$SIM$scenarios$family == "mm", ]
if (!(identical(h_mm$name, MM$name) && identical(h_mm$w_cell, MM$w_cell) && identical(h_mm$c, MM$c) &&
      identical(h_mm$f, MM$f) && identical(h_mm$anchor, MM$anchor) && identical(as.integer(h_mm$rng_layer), MM$rng_layer) &&
      all(h_mm$groups == "B") && all(h_mm$source == "planted") && H$SIM$w == W &&
      identical(H$SIM$samples, SAMPLES) && identical(H$SIM$ery, ERY)))
  stop("sim_helpers.R constants differ from 04zb's own copies.")

# OUT_DIR / EXC_FILE overrides exist only for the summary's negative tests
# (2026-10-15); defaults are the real folder and file.
out_dir <- Sys.getenv("OUT_DIR", "results/checks/04zb_mm_checks")
exc_file <- Sys.getenv("EXC_FILE", "analysis/checks/04b_known_exceptions.csv")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
layer <- Sys.getenv("LAYER")
seed <- as.integer(Sys.getenv("SEED"))
s <- as.integer(Sys.getenv("SAMPLE"))
t0 <- Sys.time()

ref04e <- function(s) {
  r <- read.csv(sprintf("results/checks/04e_empty_droplet_rho/atlas_sample%d.csv", s))
  list(lo = r$win_lo, hi = r$win_hi)
}
coldata <- function(s) {
  eh <- suppressMessages(ExperimentHub::ExperimentHub(localHub = TRUE))
  q <- AnnotationHub::query(eh, c("MouseGastrulationData", "atlas"))
  id <- names(q)[q$rdatapath == sprintf("MouseGastrulationData/atlas/1.0.0/coldata-sample%d.rds", s)]
  cd <- as.data.frame(eh[[id]])
  ct <- as.character(cd$celltype)
  clean <- !(is.na(ct) | ct %in% c("Doublet", "Stripped") |
               (as.logical(cd$doublet) %in% TRUE) | (as.logical(cd$stripped) %in% TRUE))
  data.frame(barcode = cd$barcode, celltype = ct, clean = clean, stringsAsFactors = FALSE)
}
z_thr <- function(m) qnorm(1 - 0.001 / (2 * m))
z_comp <- function(added_counts, q) {
  N <- sum(added_counts); ex <- N * q; k <- ex >= 50
  z <- (added_counts[k] - ex[k]) / sqrt(ex[k] * (1 - q[k]))
  c(genes = sum(k), max_abs_z = max(abs(z)), thr = z_thr(sum(k)))
}
cosine <- function(a, b) sum(a * b) / sqrt(sum(a^2) * sum(b^2))
jsd <- function(p, q) {
  m <- (p + q) / 2
  kl <- function(a, b) { i <- a > 0; sum(a[i] * log2(a[i] / b[i])) }
  0.5 * kl(p, m) + 0.5 * kl(q, m)
}
top_overlap <- function(a, b, n = 100) length(intersect(order(a, decreasing = TRUE)[1:n], order(b, decreasing = TRUE)[1:n]))
is_int_nonneg <- function(m) all(m@x >= 0) && all(m@x == round(m@x))
md5 <- function(f) unname(tools::md5sum(f))
q_parts <- function() readRDS(file.path(out_dir, "q_parts.rds"))
q_own <- function(qp, s, w) (1 - w) * qp$s_norm[[as.character(s)]] + w * qp$e
out_csv <- function(res, name) {
  res$seconds <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
  H$save_atomic(res, file.path(out_dir, name), write.csv, row.names = FALSE)
  print(res, row.names = FALSE)
  if (!isTRUE(res$pass)) { message("04zb ", name, ": FAIL"); quit(save = "no", status = 1) }
  cat("Done.\n"); quit(save = "no")
}

# ---- Own s_j and e ------------------------------------------------------------
if (layer == "qref") {
  e_counts <- 0; s_norm <- list()
  for (j in SAMPLES) {
    b <- readRDS(H$base_file(j)); cd <- coldata(j)
    if (!identical(cd$barcode, colnames(b$cells))) stop("base barcodes differ from colData, sample ", j)
    e_counts <- e_counts + as.vector(b$cells %*% as.numeric(cd$clean & cd$celltype %in% ERY))
    r <- ref04e(j); n <- colSums(b$noncell)
    sp <- as.vector(b$noncell %*% as.numeric(n >= r$lo & n <= r$hi))
    s_norm[[as.character(j)]] <- sp / sum(sp)
    rm(b)
  }
  qp <- list(s_norm = s_norm, e = e_counts / sum(e_counts))
  q04z <- readRDS("results/checks/04z_eq_checks/q_own.rds")
  d <- max(vapply(SAMPLES, function(j) max(abs(q_own(qp, j, W) - q04z[[as.character(j)]])), 0))
  H$save_atomic(qp, file.path(out_dir, "q_parts.rds"))
  cat(sprintf("Own s_j and e for %d samples; q at w = 0.5 vs 04z q_own.rds: max |diff| %.3g; %d s\n",
              length(s_norm), d, round(as.numeric(difftime(Sys.time(), t0, units = "secs")))))
  if (!(d < 1e-12)) { message("04zb qref: FAIL (differs from 04z q_own.rds)"); quit(save = "no", status = 1) }
  cat("Done.\n")
  quit(save = "no")
}

# ---- Mismatch scenario files (group B) ------------------------------------------
if (layer == "mm") {
  scen <- Sys.getenv("SCENARIO")
  mr <- MM[MM$name == scen, ]
  if (nrow(mr) != 1 || is.na(seed)) stop("Set SEED and SCENARIO (a mismatch scenario) for LAYER=mm.")
  if (!(s %in% readRDS(H$plan_file(seed))$group_B)) stop("Sample ", s, " is in group A for seed ", seed, " (no mm file).")
  f_sc <- H$layer_file(seed, scen, s); f_an <- H$layer_file(seed, mr$anchor, s)
  # Loader first, then freed.
  ld <- H$load_sim_sample(seed, scen, s)
  sim <- readRDS(f_sc)
  loader_ok <- identical(ld$cells, sim$cells) && identical(ld$noncell, sim$noncell) && "A_c" %in% names(ld$cell_meta) &&
    identical(ld$cell_meta$A_c, sim$cell_added$A_c)
  rm(ld); invisible(gc())
  an <- readRDS(f_an)
  base <- readRDS(H$base_file(s)); cd <- coldata(s)
  base_ok <- identical(cd$barcode, colnames(base$cells)) && identical(cd$clean, base$cell_meta$clean)
  dims_ok <- identical(dim(sim$cells), dim(base$cells)) && identical(dimnames(sim$cells), dimnames(base$cells)) &&
    identical(dim(sim$cells_added), dim(base$cells)) && identical(dimnames(sim$cells_added), dimnames(base$cells)) &&
    identical(dim(sim$noncell), dim(base$noncell)) && identical(dimnames(sim$noncell), dimnames(base$noncell))
  rm(base); invisible(gc())
  nc_ok <- identical(sim$noncell, an$noncell)
  sim$noncell <- NULL; an$noncell <- NULL; invisible(gc())
  A_c <- an$cell_added$A_c
  cell_added_ok <- identical(sim$cell_added, an$cell_added)
  totals_ok <- identical(as.numeric(colSums(sim$cells_added)), as.numeric(A_c))
  cells0 <- readRDS(H$layer_file(seed, "planted", s))$cells
  L0 <- colSums(cells0)
  anchor_totals_ok <- identical(as.numeric(colSums(an$cells) - L0), as.numeric(A_c))
  an$cells <- NULL; invisible(gc())
  nonneg_ok <- is_int_nonneg(sim$cells_added)
  cells_ok <- identical(sim$cells, cells0 + sim$cells_added)
  rm(cells0); sim$cells <- NULL; invisible(gc())
  qp <- q_parts()
  qc <- q_own(qp, s, mr$w_cell); qj <- q_own(qp, s, W)
  added_rows <- rowSums(sim$cells_added)
  zc <- z_comp(added_rows, qc); zj <- z_comp(added_rows, qj)
  rec <- sim$meta; arec <- an$meta
  keep <- setdiff(names(arec), c("scenario", "rng_seed"))
  meta_cols_ok <- all(keep %in% names(rec)) && all(vapply(keep, function(nm) identical(rec[[nm]], arec[[nm]]), TRUE))
  ex <- c(cosine = cosine(qc, qj), jsd_bits = jsd(qc, qj), top100 = top_overlap(qc, qj))
  exp_ok <- isTRUE(abs(rec$cosine_q_cell_q_j - ex[["cosine"]]) < 1e-9) && isTRUE(abs(rec$jsd_bits_q_cell_q_j - ex[["jsd_bits"]]) < 1e-9) &&
    isTRUE(rec$top100_overlap_q_cell_q_j == ex[["top100"]])
  res <- data.frame(scenario = scen, seed = seed, sample = s, w_cell = mr$w_cell, anchor = mr$anchor,
    base_matches_coldata = base_ok, dims_dimnames = dims_ok,
    noncell_identical_anchor = nc_ok, cell_added_identical_anchor = cell_added_ok,
    added_totals_eq_anchor_A_c = totals_ok, anchor_added_totals_eq_A_c = anchor_totals_ok,
    cells_eq_planted_plus_added = cells_ok, added_nonneg_integer = nonneg_ok,
    n_cells = length(A_c), added_total = sum(A_c),
    comp_genes = zc[["genes"]], comp_max_z = round(zc[["max_abs_z"]], 2), comp_thr = round(zc[["thr"]], 2),
    comp_vs_q_j_genes = zj[["genes"]], comp_vs_q_j_max_z = round(zj[["max_abs_z"]], 2),
    meta_scenario_ok = identical(rec$scenario, scen), anchor_meta_identical = meta_cols_ok,
    rng_seed = rec$rng_seed, rng_match = identical(as.integer(rec$rng_seed), own_rng(seed, mr$rng_layer, s)),
    anchor_rng_match = identical(rec$anchor_rng_seed, arec$rng_seed),
    anchor_md5_match = identical(rec$anchor_file_md5, md5(f_an)),
    w_cell_match = identical(rec$w_cell, mr$w_cell) && identical(rec$anchor, mr$anchor),
    delta_w = mr$w_cell - W, cosine = ex[["cosine"]], jsd_bits = ex[["jsd_bits"]], top100_overlap = ex[["top100"]],
    exposure_record_match = exp_ok, loader_eq_file = loader_ok, file_mb = round(file.size(f_sc) / 2^20, 1))
  res$pass <- base_ok && dims_ok && nc_ok && cell_added_ok && totals_ok && anchor_totals_ok && cells_ok && nonneg_ok &&
    res$comp_max_z <= res$comp_thr && res$meta_scenario_ok && meta_cols_ok && res$rng_match && res$anchor_rng_match &&
    res$anchor_md5_match && res$w_cell_match && exp_ok && loader_ok
  out_csv(res, sprintf("%s_seed%d_sample%d.csv", scen, seed, s))
}

# ---- Regeneration identity ----------------------------------------------------
if (layer == "reproduce") {
  rl <- Sys.getenv("REPRO_LAYER")
  if (!(rl %in% MM$name) || is.na(seed)) stop("Set SEED and REPRO_LAYER (a mismatch scenario).")
  orig <- H$layer_file(seed, rl, s)
  if (!file.exists(orig)) stop("No stored file to reproduce: ", orig)
  tmp <- tempfile(fileext = ".rds")
  rc <- system2("Rscript", "analysis/04_sim_generate.R",
                env = c(sprintf("SEED=%d", seed), sprintf("LAYER=%s", rl), sprintf("SAMPLE=%d", s), sprintf("OUT_FILE=%s", tmp)))
  same <- rc == 0 && file.exists(tmp) && identical(readRDS(orig), readRDS(tmp))
  same_md5 <- rc == 0 && file.exists(tmp) && identical(md5(orig), md5(tmp))
  unlink(tmp)
  res <- data.frame(scenario = paste0("reproduce_", rl), seed = seed, sample = s,
                    regenerated_identical = same, md5_identical = same_md5)
  res$pass <- same && same_md5
  out_csv(res, sprintf("reproduce_%s_seed%d_sample%d.csv", rl, seed, s))
}

# ---- Summary -----------------------------------------------------------------
if (layer == "summary") {
  options(width = 200)
  gB <- lapply(1:5, function(k) readRDS(H$plan_file(k))$group_B)
  units <- do.call(rbind, lapply(1:5, function(k) expand.grid(sample = gB[[k]], scenario = MM$name, seed = k,
                                                               stringsAsFactors = FALSE)))
  units$file <- sprintf("%s_seed%d_sample%d.csv", units$scenario, units$seed, units$sample)
  rl <- readLines(file.path(out_dir, "reproduce_list.txt"))
  expected <- c(units$file, rl)
  missing <- expected[!file.exists(file.path(out_dir, expected))]
  rd <- function(f) read.csv(file.path(out_dir, f), stringsAsFactors = FALSE)
  have <- setdiff(expected, missing)
  pass <- vapply(have, function(f) isTRUE(rd(f)$pass), FALSE)
  # The mm data folders hold exactly the expected group B files.
  want <- sort(H$layer_file(units$seed, units$scenario, units$sample))
  found <- sort(file.path(H$SIM$sim_dir, list.files(H$SIM$sim_dir, pattern = "", recursive = TRUE)))
  found <- found[grepl("/seed[0-9]+/mm_", found)]
  extra <- setdiff(found, want); absent <- setdiff(want, found)
  folders_ok <- !length(extra) && !length(absent)
  m <- do.call(rbind, lapply(intersect(have, units$file), rd))
  rp <- do.call(rbind, lapply(intersect(have, rl), rd))
  # Exposure: per sample (same in every seed) and the group B mean per seed.
  qp <- q_parts()
  ex <- list()
  for (i in seq_len(nrow(MM))) for (k in 1:5) for (smp in c(gB[[k]], NA)) {
    if (is.na(smp)) {
      qc <- Reduce(`+`, lapply(gB[[k]], q_own, qp = qp, w = MM$w_cell[i])) / length(gB[[k]])
      qj <- Reduce(`+`, lapply(gB[[k]], q_own, qp = qp, w = W)) / length(gB[[k]]); lab <- "group B mean"
    } else { qc <- q_own(qp, smp, MM$w_cell[i]); qj <- q_own(qp, smp, W); lab <- as.character(smp) }
    ex[[length(ex) + 1]] <- data.frame(scenario = MM$name[i], w_cell = MM$w_cell[i], delta_w = MM$w_cell[i] - W, seed = k,
                                       sample = lab, cosine = cosine(qc, qj), jsd_bits = jsd(qc, qj),
                                       top100_overlap = top_overlap(qc, qj))
  }
  ex <- do.call(rbind, ex)
  H$save_atomic(ex, file.path(out_dir, "exposure.csv"), write.csv, row.names = FALSE)
  # Seed-1 reproduction of check 04s (w_cell 0, 0.25, 0.75, 1; f does not enter).
  e4s <- read.csv("results/checks/04s_mismatch_classes/exposure.csv", stringsAsFactors = FALSE)
  e4s <- e4s[e4s$w_cell != W, ]
  e1 <- ex[ex$seed == 1 & ex$scenario %in% MM$name[1:4], ]
  j <- merge(e4s, e1, by = c("w_cell", "sample"), suffixes = c("_04s", "_04zb"))
  rep_ok <- nrow(j) == nrow(e4s) && nrow(e4s) == nrow(e1) && all(abs(j$cosine_04s - j$cosine_04zb) < 1e-9) &&
    all(abs(j$jsd_bits_04s - j$jsd_bits_04zb) < 1e-9) && all(j$top100_overlap_04s == j$top100_overlap_04zb)
  per_sample <- unique(ex[ex$sample != "group B mean", c("scenario", "sample", "delta_w", "cosine", "jsd_bits", "top100_overlap")])
  per_sample <- per_sample[order(match(per_sample$scenario, MM$name), match(as.integer(per_sample$sample), SAMPLES)), ]
  gmean <- ex[ex$sample == "group B mean", c("scenario", "seed", "cosine", "jsd_bits", "top100_overlap")]
  zr <- m$comp_max_z / m$comp_thr
  # Known exceptions (2026-10-15): a pass = FALSE mm row is KNOWN EXCEPTION,
  # not PASS, and does not fail the summary, only if it is listed for 04zb
  # (seed, layer, sample), the listed check is the only one of its components
  # that fails (recomputed from the row's columns, as the unit's pass rule)
  # and the row's value equals the listed value. Anything else still fails;
  # reproduce rows cannot be listed.
  exc <- read.csv(exc_file, stringsAsFactors = FALSE)
  exc <- exc[exc$script == "04zb", ]
  EXC_VALUE <- c(comp = "comp_max_z")
  row_fails <- function(x) {
    ok <- c(base = x$base_matches_coldata, dims = x$dims_dimnames, noncell = x$noncell_identical_anchor,
            cell_added = x$cell_added_identical_anchor, totals = x$added_totals_eq_anchor_A_c,
            anchor_totals = x$anchor_added_totals_eq_A_c, cells = x$cells_eq_planted_plus_added,
            nonneg = x$added_nonneg_integer, comp = x$comp_max_z <= x$comp_thr, meta_scenario = x$meta_scenario_ok,
            anchor_meta = x$anchor_meta_identical, rng = x$rng_match, anchor_rng = x$anchor_rng_match,
            anchor_md5 = x$anchor_md5_match, w_cell = x$w_cell_match, exposure = x$exposure_record_match,
            loader = x$loader_eq_file)
    names(ok)[!(ok %in% TRUE)]
  }
  exc_row <- function(x) exc[exc$seed == x$seed & exc$layer == x$scenario & exc$sample == x$sample, ]
  is_known <- function(x) {
    if (!("comp_max_z" %in% names(x))) return(FALSE)
    e <- exc_row(x)
    if (nrow(e) != 1 || !(e$check %in% names(EXC_VALUE))) return(FALSE)
    f <- row_fails(x)
    length(f) == 1 && f == e$check && isTRUE(all.equal(x[[EXC_VALUE[[e$check]]]], e$value, tolerance = 1e-9))
  }
  known <- vapply(have, function(f) !pass[[f]] && is_known(rd(f)), FALSE)
  known_txt <- vapply(names(known)[known], function(f) { x <- rd(f); e <- exc_row(x)
    sprintf("  KNOWN EXCEPTION: seed %d, %s, sample %d: %s = %s (limit %s); %s (%s)", e$seed, e$layer, e$sample, e$check,
            format(e$value), e$limit, e$reason, e$date) }, "")
  n_listed_other <- nrow(exc) - length(known_txt)
  all_ok <- !length(missing) && all(pass | known) && folders_ok && rep_ok
  pr <- function(x) capture.output(print(x, row.names = FALSE, digits = 4))
  txt <- c(sprintf("# 04zb composition-mismatch checks (%s UTC)", format(Sys.time(), tz = "UTC")),
           sprintf("Rows expected %d (%d mm units + %d reproduce), present %d, missing %d%s; failing %d%s", length(expected),
                   nrow(units), length(rl), length(have), length(missing),
                   if (length(missing)) paste0(" (", paste(missing, collapse = ", "), ")") else "",
                   sum(!pass & !known), if (any(!pass & !known)) paste0(" (", paste(names(pass)[!pass & !known], collapse = ", "), ")") else ""),
           sprintf("Known exceptions (%s, script 04zb): %d listed, %d matched%s", exc_file, nrow(exc), length(known_txt),
                   if (n_listed_other > 0) sprintf("; %d listed row(s) not matched (row passes, is absent, or fails other than as listed)", n_listed_other) else ""),
           if (length(known_txt)) unname(known_txt),
           sprintf("mm data folders: %d files found, %d expected (group B only); extra %d%s, absent %d%s", length(found),
                   length(want), length(extra), if (length(extra)) paste0(" (", paste(extra, collapse = ", "), ")") else "",
                   length(absent), if (length(absent)) paste0(" (", paste(absent, collapse = ", "), ")") else ""), "",
           "## Identity checks (all mm rows)",
           sprintf("  %d rows; non-cell = anchor %d, cell_added = anchor %d, added totals = anchor A_c %d, anchor's own added totals = A_c %d, cells = planted + stored additions %d, anchor meta %d, RNG %d, loader %d",
                   nrow(m), sum(m$noncell_identical_anchor), sum(m$cell_added_identical_anchor), sum(m$added_totals_eq_anchor_A_c),
                   sum(m$anchor_added_totals_eq_A_c), sum(m$cells_eq_planted_plus_added), sum(m$anchor_meta_identical),
                   sum(m$rng_match), sum(m$loader_eq_file)), "",
           "## Composition of the cells' additions vs own q_cell (pass: max |z| <= threshold)",
           pr(aggregate(cbind(comp_max_z, comp_thr, comp_vs_q_j_max_z) ~ scenario, m,
                        function(x) sprintf("%.2f-%.2f", min(x), max(x)))),
           sprintf("  max |z| / threshold over all %d rows: %.3f-%.3f (median %.3f)", nrow(m), min(zr), max(zr), median(zr)),
           "  comp_vs_q_j_max_z: the same additions tested against q_j (w = 0.5); descriptive only.", "",
           "## Exposure of q_cell vs q_j per group B sample (identical in every seed)", pr(per_sample), "",
           "## Exposure, group B mean per seed", pr(gmean), "",
           sprintf("## Seed-1 reproduction of check 04s (w_cell 0 / 0.25 / 0.75 / 1; %d rows matched of %d): %s",
                   nrow(j), nrow(e4s), if (rep_ok) "identical within 1e-9" else "DIFFERS"),
           pr(e1[e1$sample == "group B mean", c("w_cell", "cosine", "jsd_bits", "top100_overlap")]), "",
           "## Regeneration identity", pr(rp), "",
           sprintf("File size (MB): %.0f-%.0f, total %.1f GB", min(m$file_mb), max(m$file_mb), sum(m$file_mb) / 1024), "",
           if (!all_ok) "SOME CHECKS FAIL OR ROWS ARE MISSING (stop and review)."
           else if (length(known_txt)) sprintf("ALL OTHER CHECKS PASS; %d KNOWN EXCEPTION(S) (see above).", length(known_txt))
           else "ALL CHECKS PASS.", "Done.")
  H$save_atomic(txt, file.path(out_dir, "summary.txt"), writeLines)
  cat(txt, sep = "\n")
  if (!all_ok) quit(save = "no", status = 1)
  quit(save = "no")
}
stop("Set LAYER to qref, mm, reproduce or summary.")
