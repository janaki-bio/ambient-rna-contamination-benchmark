# 04_methods_sample.R
# Phase 4, Step 4.4: per-sample part of the ambient-RNA methods (design
# sections 7, 9, 11). One sample of one scenario per R process.
#
# SEED=<k> SCENARIO=<f0 or a scenario name> SAMPLE=<N>:
#   loads the sample with load_sim_sample(k, scenario, N) (group B at f > 0:
#   the scenario file; otherwise planted cells + native non-cell droplets)
#   and writes data/intermediate/04_methods/seed<k>/<scenario>/sample<N>.rds:
#     pb$none        pseudo-bulk per tested type of the cell counts as they are;
#     ambient_osca   OSCA ambient profile (droplets <= 100 UMIs; Phase 2);
#     pb$soupx_auto  pseudo-bulk of SoupX automatic-corrected counts (NULL if
#                    SoupX failed), with rho, rhoEst / FWHM, warnings, error;
#     pb$soupx_hb    SoupX marker-guided (^Hb[ab]-, Phase 3), with rho, cells
#                    used, excluded clusters (added 2026-10-04);
#     pb$decontx     DecontX (celda 1.28.0, background = non-cell droplets),
#                    pseudo-bulk of the corrected counts rounded, with mean
#                    contamination over all / clean cells (added 2026-10-04);
#     soup_range     barcodes / UMIs in each default range (cells + non-cell);
#     count_check    SoupX corrected values above the input value
#                    (explanatory, design section 11).
#   One-line CSV in results/04_methods/seed<k>/<scenario>/sample<N>.csv.
#   If the output file already exists, SoupX automatic's pseudo-bulk and rho
#   are compared with it before it is replaced (soupx_auto_same_as_previous;
#   checks reproducibility, e.g. across the ambient-r:0.2 -> 0.3 change).
# Needs image ambient-r:0.3 (celda).
# SoupX: one-pass soup profile (0 < UMIs < 100) from cells and non-cell
# droplets, SoupChannel via soupx_channel() (analysis/soupx_helpers.R), clusters = the
# atlas cell types of all colData cells (NA -> "unlabelled"; doublets and
# stripped nuclei are their own clusters), autoEstCont(), adjustCounts(
# roundToInt = TRUE) seeded with rng_seed(seed, 60, sample): layer 60 =
# SoupX automatic, 61 = SoupX marker-guided, 62 = DecontX (0 planting, 1-8
# scenarios, 99 plan), independent of the scenario, so a group A sample (same data at every f) gives identical
# results in every scenario; analysis/04_methods_de.R checks this.
# A default-range method with an undefined profile, or a SoupX error, is
# recorded as a failure on this sample; the script still exits 0, unless
# STOP_ON_FAIL=1, when it exits 1 after writing its outputs if any method
# (OSCA profile, SoupX auto, SoupX Hb, DecontX) failed (for scenarios where
# no failure is expected, so scripts/run_steps.sh stops; added 2026-10-05).
#
#   docker run --rm --name ambient-meth --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache \
#     -e SEED=1 -e SCENARIO=c6_f0.10 -e SAMPLE=33 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.2 Rscript analysis/04_methods_sample.R
#
# Phase 4b step 4 (2026-10-12; docs/phase4b_design.md D), opt-in:
#   CLUSTERS=atlas (default) as above, outputs unchanged.
#   CLUSTERS=data  SoupX automatic, SoupX marker-guided and DecontX get the
#                  Seurat clusters of data_clusters() (04_method_helpers.R;
#                  04t settings, rng_seed(seed, 63, sample)), recomputed on
#                  this sample's data for this scenario; everything else as
#                  above. Outputs go to data/intermediate/04b_datacl/ and
#                  results/04b_datacl/ (same layout); the rds gains
#                  `clusters` (labels, n, sizes, ARI vs atlas, rng, seconds),
#                  the CSV gains clusters / ari_all / ari_clean / cluster_s.
#                  A tool failure other than the default-range one ("undefined
#                  soup profile") writes <csv>_UNEXPECTED.csv, no final
#                  outputs, and exits 1 (scripts/run_steps.sh stops).
#   OUT_DIR / RES_DIR override the rds / CSV roots (regression checks).
# Phase 5 step 2 (2026-10-23; docs/phase5_design.md), opt-in:
#   S2_OUT=1 (with CLUSTERS=data only) adds `s2` to the rds: per data cluster,
#   the pseudo-bulk of the cell counts (pb_none) and of SoupX automatic's
#   corrected counts (pb_soupx_auto) (s2_output(), 05_signal_helpers.R),
#   NULL if SoupX automatic failed. Without S2_OUT the outputs are unchanged.
#   RECORD_TOOL_FAILURES=1 (with CLUSTERS=data): a tool failure (an error
#   caught inside SoupX automatic / marker-guided / DecontX, e.g. marker-
#   guided "Extremely high contamination" on pool 24 at w_cell 1) is
#   recorded in the outputs as in atlas mode instead of stopping. Any
#   other R error still stops.
# Null versions (scenarios with source "base": null_f0, eq_null_c6_f0.05;
# Phase 4b step 5): SEED=0 (no seed, no plan; outputs under seed0/; method
# RNG seeds rng_seed(0, 60-62, sample)); group recorded as NA (it depends
# on the null split, assigned at DE); atlas clusters only. SEED=0 is
# accepted for these scenarios only.

source("analysis/sim_helpers.R")
source("analysis/04_de_helpers.R")
source("analysis/04_method_helpers.R")
check_root()
seed <- as.integer(Sys.getenv("SEED"))
scenario <- Sys.getenv("SCENARIO")
s <- as.integer(Sys.getenv("SAMPLE"))
if (is.na(seed) || is.na(s) || !(s %in% SIM$samples) || !nzchar(scenario)) stop("Set SEED, SCENARIO and SAMPLE.")
scenario_index(scenario)
cl_mode <- Sys.getenv("CLUSTERS", "atlas")
if (!cl_mode %in% c("atlas", "data")) stop("CLUSTERS must be atlas or data.")
src_base <- SIM$scenarios$source[scenario_index(scenario)] == "base"
if (src_base != (seed == 0)) stop("SEED=0 exactly for the null versions (source base); got SEED=", seed, ", ", scenario)
if (src_base && cl_mode == "data") stop("CLUSTERS=data is for the primary grid only (design D).")
if (cl_mode == "data") suppressPackageStartupMessages(library(Seurat))
s2_out <- identical(Sys.getenv("S2_OUT"), "1")
if (s2_out && cl_mode != "data") stop("S2_OUT=1 needs CLUSTERS=data.")
if (s2_out) source("analysis/05_signal_helpers.R")
record_tf <- identical(Sys.getenv("RECORD_TOOL_FAILURES"), "1")
if (record_tf && cl_mode != "data") stop("RECORD_TOOL_FAILURES=1 needs CLUSTERS=data.")
out_root <- Sys.getenv("OUT_DIR", if (cl_mode == "data") "data/intermediate/04b_datacl" else "data/intermediate/04_methods")
res_root <- Sys.getenv("RES_DIR", if (cl_mode == "data") "results/04b_datacl" else "results/04_methods")
t0 <- Sys.time()
secs <- function() round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
out_file <- file.path(out_root, sprintf("seed%d", seed), scenario, sprintf("sample%d.rds", s))
res_file <- file.path(res_root, sprintf("seed%d", seed), scenario, sprintf("sample%d.csv", s))
dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(res_file), recursive = TRUE, showWarnings = FALSE)

genes <- readRDS(shared_file())$genes
plan <- if (src_base) NULL else readRDS(plan_file(seed))
grp <- if (src_base) NA_character_ else if (s %in% plan$group_B) "B" else "A"
if (cl_mode == "data" && scenario != "f0" && !(s %in% plan$group_B) &&
    SIM$scenarios$groups[scenario_index(scenario)] == "B")
  stop("CLUSTERS=data: group A sample ", s, " at f > 0 reuses its f0 result; not run.")
d <- load_sim_sample(if (src_base) NA else seed, scenario, s)
cells <- d$cells
noncell <- d$noncell
cell_meta <- d$cell_meta
rm(d)
rownames(cells) <- rownames(noncell) <- genes$ensembl

pb_none <- pb_sample(cells, cell_meta)
ambient_osca <- ambient_empty_split(cells, noncell)
soup <- soup_profile_split(cells, noncell)
n_all <- soup$nDropUMIs
soup_range <- c(soupx_bc = sum(n_all > SOUPX_RANGE[1] & n_all < SOUPX_RANGE[2]),
                soupx_umis = sum(soup$profile$counts),
                osca_bc = sum(n_all > 0 & n_all <= OSCA_LOWER), osca_umis = sum(ambient_osca))
clusters <- ifelse(is.na(cell_meta$celltype), "unlabelled", cell_meta$celltype)
dcl <- NULL
if (cl_mode == "data") {
  dcl <- data_clusters(cells, genes$symbol, cell_meta, rng = rng_seed(seed, 63, s))
  clusters <- dcl$labels
  invisible(gc())
}

# DecontX first, while the non-cell droplets are loaded.
dx <- decontx_sample(cells, noncell, clusters, rng = rng_seed(seed, 62, s))
rm(noncell)
pb_decontx <- NULL
dx_summary <- list(ok = dx$ok, error = dx$error, warnings = dx$warnings, rho = NA_real_, rho_clean = NA_real_,
                   frac_counts_removed = NA_real_, values_above_input = NA_real_)
if (dx$ok) {
  pb_decontx <- round(pb_sample(dx$corrected, cell_meta))
  dx_summary$rho <- mean(dx$contamination)
  dx_summary$rho_clean <- mean(dx$contamination[cell_meta$clean])
  dx_summary$frac_counts_removed <- 1 - sum(dx$corrected) / sum(cells)
  dx_summary$values_above_input <- sum((dx$corrected - cells)@x > 1e-8)
}
rm(dx)
invisible(gc())

hb_genes <- genes$ensembl[hb_marker_index(genes$symbol)]
sh_hb <- soupx_hb_sample(cells, soup, clusters, hb_genes, rng = rng_seed(seed, 61, s))
pb_soupx_hb <- if (sh_hb$ok) pb_sample(sh_hb$corrected, cell_meta) else NULL
sh_hb$corrected <- NULL
invisible(gc())

sx <- soupx_auto_sample(cells, soup, clusters, rng = rng_seed(seed, 60, s))
rm(soup)
pb_soupx <- NULL
count_check <- c(values_above_input = NA, frac_counts_removed = NA, noninteger = NA)
if (sx$ok) {
  if (!identical(dim(sx$corrected), dim(cells)) || !identical(colnames(sx$corrected), colnames(cells)))
    stop("SoupX output does not match the input cells")
  pb_soupx <- pb_sample(sx$corrected, cell_meta)
  dd <- sx$corrected - cells
  count_check <- c(values_above_input = sum(dd@x > 0), frac_counts_removed = 1 - sum(sx$corrected) / sum(cells),
                   noninteger = sum(sx$corrected@x != round(sx$corrected@x)))
  rm(dd)
}
s2 <- if (s2_out && sx$ok) s2_output(cells, sx$corrected, clusters) else NULL
sx$corrected <- NULL

same_prev <- NA
if (file.exists(out_file)) {
  prev <- readRDS(out_file)
  same_prev <- identical(prev$pb$soupx_auto, pb_soupx) && identical(prev$soupx$rho, sx$rho) &&
    identical(prev$pb$none, pb_none) && identical(prev$ambient_osca, ambient_osca)
  rm(prev)
}
out <- list(seed = seed, scenario = scenario, sample = s, group = grp,
            pb = list(none = pb_none, soupx_auto = pb_soupx, soupx_hb = pb_soupx_hb, decontx = pb_decontx),
            ambient_osca = ambient_osca, soupx = sx, soupx_hb = sh_hb, decontx = dx_summary,
            soup_range = soup_range, count_check = count_check)
if (cl_mode == "data") out$clusters <- dcl[setdiff(names(dcl), "seconds")]   # no timing in the rds
if (s2_out) out["s2"] <- list(s2)   # kept as NULL if SoupX automatic failed
row <- data.frame(seed = seed, scenario = scenario, sample = s, group = grp,
                  t(soup_range), osca_ok = soup_range[["osca_umis"]] > 0,
                  soupx_ok = sx$ok, soupx_rho = sx$rho, soupx_rhoEst = sx$rhoEst,
                  soupx_fwhm_lo = sx$rhoFWHM[1], soupx_fwhm_hi = sx$rhoFWHM[2],
                  soupx_error = sx$error, soupx_warnings = paste(sx$warnings, collapse = " | "),
                  t(count_check), soupx_auto_same_as_previous = same_prev,
                  soupx_hb_ok = sh_hb$ok, soupx_hb_rho = sh_hb$rho, soupx_hb_cells_used = sh_hb$cells_used,
                  soupx_hb_excluded = sh_hb$excluded, soupx_hb_error = sh_hb$error,
                  decontx_ok = dx_summary$ok, decontx_rho = dx_summary$rho, decontx_rho_clean = dx_summary$rho_clean,
                  decontx_frac_removed = dx_summary$frac_counts_removed,
                  decontx_values_above_input = dx_summary$values_above_input, decontx_error = dx_summary$error,
                  seconds = secs())
if (cl_mode == "data") {
  row <- cbind(row, clusters = dcl$n, ari_all = dcl$ari_all, ari_clean = dcl$ari_clean, cluster_s = dcl$seconds)
  range_err <- "undefined soup profile (no UMIs in 0 < UMIs < 100)"
  unexpected <- c(soupx_auto = !sx$ok && sx$error != range_err, soupx_hb = !sh_hb$ok && sh_hb$error != range_err,
                  decontx = !dx_summary$ok)
  if (any(unexpected) && !record_tf) {
    save_atomic(row, sub("\\.csv$", "_UNEXPECTED.csv", res_file), write.csv, row.names = FALSE)
    message("Unexpected tool failure with data clusters (", paste(names(which(unexpected)), collapse = ", "),
            "): no final outputs written; exiting 1.")
    quit(status = 1)
  }
}
save_atomic(out, out_file)
save_atomic(row, res_file, write.csv, row.names = FALSE)
st <- function(ok, err) if (ok) "ok" else paste0("FAILED (", err, ")")
cat(sprintf("Seed %d, %s, sample %d (group %s): OSCA range %d bc / %.0f UMIs; SoupX auto %s rho %.4f; SoupX Hb %s rho %.4f; DecontX %s rho %.4f; %d s\nDone.\n",
            seed, scenario, s, row$group, soup_range[["osca_bc"]], soup_range[["osca_umis"]],
            st(sx$ok, sx$error), sx$rho, st(sh_hb$ok, sh_hb$error), sh_hb$rho,
            st(dx_summary$ok, dx_summary$error), dx_summary$rho, secs()))
if (Sys.getenv("STOP_ON_FAIL") == "1" && !all(row$osca_ok, row$soupx_ok, row$soupx_hb_ok, row$decontx_ok)) {
  message("STOP_ON_FAIL=1 and a method failed on this sample: exiting 1.")
  quit(status = 1)
}
