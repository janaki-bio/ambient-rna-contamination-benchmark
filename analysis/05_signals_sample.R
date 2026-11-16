# 05_signals_sample.R
# Phase 5 step 2 (docs/phase5_design.md, AGREED 2026-10-23; docs/decision_log.md,
# 2026-10-23): development signal inputs for one sample of one scenario.
# One unit per R process. Signals use only real-data-computable inputs
# (design section 3); nothing here looks at truth or separation.
#
# SEED=<k> SCENARIO=<name> SAMPLE=<s> S2=<0|1>
# Data: load_sim_sample(k, scenario, s) (cells + non-cell droplets).
# Clusters: the stored data-derived clusters of the unit
#   (data/intermediate/04b_datacl/seed<k>/<scenario>/sample<s>.rds, 4b D
#   settings; the primary grid and, after step 2a, the mm units); otherwise
#   computed here with data_clusters() and rng_seed(seed, 63, s), the same
#   settings and seed rule (eq units).
# S1: SoupX automatic (autoEstCont, default arguments, data clusters):
#   exact check of the default-prior recomputation against SoupX (curve and
#   in-range argmax; design OPEN 1) - any mismatch STOPS; where a stored
#   data-cluster rho exists, rhoEst must equal it (else STOP). Flat-prior
#   full-range posterior and its features. Marker sets: Hb (^Hb[ab]-) and
#   every data cluster's candidate "absent gene" set (s1_candidate_sets();
#   the 05a prototype pick recorded): per set x passing cluster obs / exp
#   (s1_set_table()), flat-prior posterior and features per set. The Hb set
#   is always tabled; if no data-derived set qualifies, s1$sets_state
#   records it (RDS only; CSV: n_candidate_sets 0, sets_error "").
# S2 (S2=1; primary grid and eq units): SoupX automatic adjustCounts
#   (roundToInt = TRUE, seed rng_seed(seed, 60, s)) as soupx_auto_sample();
#   where a stored data-cluster result exists its tested-type pseudo-bulk
#   must be identical to the stored pb$soupx_auto (else STOP); then
#   s2_output() (pseudo-bulks per data cluster of the cells and the
#   corrected counts). The mm units get S2 from step 2a (04_methods_sample.R
#   S2_OUT=1) instead.
# S3: the SoupX default-range soup profile (counts) and the peak-window
#   profile of the non-cell droplets. S4 / S5: empty-droplet depth and peak
#   window (empty_features()); soup-range counts. The correction estimates
#   for S4 are read from the stored method CSVs at analysis.
# Tool failures (recorded, not stopping): an undefined soup profile, an
#   error inside autoEstCont / adjustCounts / the set estimates. Any other
#   error stops (exit 1).
# Outputs: data/intermediate/05_dev/signals/seed<k>/<scenario>/sample<s>.rds
#   and results/05_dev/signals/seed<k>/<scenario>/sample<s>.csv (one line;
#   written last, so it serves as DONE_FILE). OUT_DIR / RES_DIR override the
#   roots (checks).
#
#   docker run --rm --name ambient-run --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e SEED=1 -e SCENARIO=f0 -e SAMPLE=29 -e S2=1 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/05_signals_sample.R

source("analysis/sim_helpers.R")
source("analysis/04_de_helpers.R")
source("analysis/04_method_helpers.R")
source("analysis/05_signal_helpers.R")
check_root()
suppressPackageStartupMessages({ library(SoupX); library(Matrix) })
seed <- as.integer(Sys.getenv("SEED")); scenario <- Sys.getenv("SCENARIO"); s <- as.integer(Sys.getenv("SAMPLE"))
do_s2 <- switch(Sys.getenv("S2"), "1" = TRUE, "0" = FALSE, stop("Set S2=0 or S2=1"))
if (is.na(seed) || seed < 1 || is.na(s) || !(s %in% SIM$samples)) stop("Set SEED (planted seeds only), SCENARIO and SAMPLE.")
i_sc <- scenario_index(scenario)
if (SIM$scenarios$source[i_sc] != "planted") stop("Signals are computed on planted scenarios only")
plan <- readRDS(plan_file(seed))
grp <- if (s %in% plan$group_B) "B" else "A"
if (scenario != "f0" && SIM$scenarios$groups[i_sc] == "B" && grp == "A") stop("Group A sample at f > 0 is not a unit (reuses f0)")
out_root <- Sys.getenv("OUT_DIR", "data/intermediate/05_dev/signals")
res_root <- Sys.getenv("RES_DIR", "results/05_dev/signals")
out_file <- file.path(out_root, sprintf("seed%d", seed), scenario, sprintf("sample%d.rds", s))
res_file <- file.path(res_root, sprintf("seed%d", seed), scenario, sprintf("sample%d.csv", s))
tm <- list(); t_all <- Sys.time()
tick <- function(name, t0) tm[[paste0("s_", name)]] <<- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)

t0 <- Sys.time()
genes <- readRDS(shared_file())$genes
d <- load_sim_sample(seed, scenario, s)
cells <- d$cells; noncell <- d$noncell; cell_meta <- d$cell_meta; rm(d)
rownames(cells) <- rownames(noncell) <- genes$ensembl
soup <- soup_profile_split(cells, noncell)
ef <- empty_features(noncell)
rm(noncell); invisible(gc())
n_all <- soup$nDropUMIs
soup_range <- c(soupx_bc = sum(n_all > SOUPX_RANGE[1] & n_all < SOUPX_RANGE[2]), soupx_umis = sum(soup$profile$counts))
soup_ok <- is.finite(sum(soup$profile$est)) && sum(soup$profile$counts) > 0
tick("load_soup", t0)

# ---- Clusters -------------------------------------------------------------------
t0 <- Sys.time()
dc_file <- file.path("data/intermediate/04b_datacl", sprintf("seed%d", seed), scenario, sprintf("sample%d.rds", s))
dc_csv <- file.path("results/04b_datacl", sprintf("seed%d", seed), scenario, sprintf("sample%d.csv", s))
stored <- NULL
if (file.exists(dc_file)) {
  stored <- readRDS(dc_file)
  if (!identical(as.integer(c(stored$seed, stored$sample)), as.integer(c(seed, s))) || !identical(stored$scenario, scenario))
    stop("Stored data-cluster file does not match the unit: ", dc_file)
  labels <- stored$clusters$labels; cl_source <- "stored (04b_datacl)"; cl_rng <- stored$clusters$rng
} else {
  suppressPackageStartupMessages(library(Seurat))
  dcl <- data_clusters(cells, genes$symbol, cell_meta, rng = rng_seed(seed, 63, s))
  labels <- dcl$labels; cl_source <- "computed"; cl_rng <- dcl$rng
}
if (length(labels) != ncol(cells)) stop("Cluster labels do not match the cells")
cl_named <- setNames(labels, colnames(cells))
tick("clusters", t0)

# ---- S1 ---------------------------------------------------------------------------
t0 <- Sys.time()
hb <- genes$ensembl[hb_marker_index(genes$symbol)]
s1 <- list(ok = FALSE, error = "undefined soup profile (no UMIs in 0 < UMIs < 100)")
sets <- NULL; st <- NULL
stored_rho_match <- NA
if (soup_ok) {
  sc <- soupx_channel(cells, soup)
  sc <- setClusters(sc, cl_named)
  s1 <- s1_auto(sc)                       # stops on a failed exact check
  if (s1$ok && file.exists(dc_csv)) {
    ref <- read.csv(dc_csv)$soupx_rhoEst
    stored_rho_match <- isTRUE(all.equal(s1$rhoEst, ref))
    if (!stored_rho_match) stop("S1: autoEstCont rho ", s1$rhoEst, " differs from the stored data-cluster rho ", ref)
  }
  tick("s1_auto", t0); t0 <- Sys.time()
  sets <- tryCatch(s1_candidate_sets(sc, cl_named, hb), error = function(e) list(error = conditionMessage(e)))
  st <- s1_set_table(sc, c(list(Hb = hb), if (is.null(sets$error)) sets$sets), cl_named)   # Hb always
}
curves <- data.frame(rho = RHO_GRID); feats <- NULL
if (s1$ok) {
  curves$auto_default <- s1$default; curves$auto_flat <- s1$flat
  feats <- data.frame(signal = "auto_flat", post_features(s1$flat))
}
if (!is.null(st$table)) for (nm in unique(st$table$set)) {
  x <- st$table[st$table$set == nm, ]
  pf <- post_flat(x$obs, x$exp)
  curves[[paste0("flat_", nm)]] <- pf
  feats <- rbind(feats, data.frame(signal = nm, post_features(pf)))
}
tick("s1_sets", t0)

# ---- S2 ---------------------------------------------------------------------------
t0 <- Sys.time()
s2 <- NULL; s2_ok <- NA; s2_err <- ""; s2_reg <- NA
if (do_s2) {
  if (!soup_ok) { s2_ok <- FALSE; s2_err <- "undefined soup profile (no UMIs in 0 < UMIs < 100)" } else {
    sx <- soupx_auto_sample(cells, soup, labels, rng = rng_seed(seed, 60, s))
    s2_ok <- sx$ok; s2_err <- sx$error
    if (sx$ok) {
      if (!is.null(stored)) {
        s2_reg <- identical(pb_sample(sx$corrected, cell_meta), stored$pb$soupx_auto) && identical(sx$rho, stored$soupx$rho)
        if (!s2_reg) stop("S2: SoupX automatic re-run differs from the stored data-cluster result (pseudo-bulk or rho)")
      }
      s2 <- s2_output(cells, sx$corrected, labels)
    }
    rm(sx); invisible(gc())
  }
}
tick("s2", t0)

tm$seconds <- round(as.numeric(difftime(Sys.time(), t_all, units = "secs")))
out <- list(seed = seed, scenario = scenario, sample = s, group = grp,
            clusters = list(labels = labels, source = cl_source, rng = cl_rng, n = length(unique(labels))),
            s1 = c(list(ok = s1$ok, error = s1$error, rhoEst = s1$rhoEst, rhoFWHM = s1$rhoFWHM, dd = s1$dd, check = s1$check,
                        candidate_sets = sets$sets, prototype = sets$prototype, markers = sets$markers, sets_error = sets$error,
                        set_table = st$table, set_ref = st$ref, curves = curves, features = feats),
                   if (!is.null(sets$state)) list(sets_state = sets$state)),   # sets_state only when set
            s2 = s2, s2_ok = s2_ok, s2_error = s2_err,
            s3 = list(soupx_profile = soup$profile$counts, peak_profile = ef$peak_profile),
            empty = ef$features, soup_range = soup_range, timing = unlist(tm))
row <- data.frame(seed = seed, scenario = scenario, sample = s, group = grp, cluster_source = cl_source,
                  n_clusters = length(unique(labels)), soup_ok = soup_ok,
                  s1_ok = s1$ok, s1_error = s1$error, rhoEst = if (s1$ok) s1$rhoEst else NA,
                  default_curve_identical = if (s1$ok) as.logical(s1$check[["default_curve_identical"]]) else NA,
                  flat_inrange_argmax = if (s1$ok) s1$check[["flat_inrange_argmax"]] else NA,
                  flat_minus_soupx = if (s1$ok) s1$check[["flat_inrange_argmax"]] - s1$rhoEst else NA,
                  stored_rho_match = stored_rho_match,
                  n_candidate_sets = if (is.null(sets$sets)) 0L else length(sets$sets),
                  sets_error = if (is.null(sets$error)) "" else sets$error,
                  s2_requested = do_s2, s2_ok = s2_ok, s2_error = s2_err, s2_regression = s2_reg,
                  ef$features, t(soup_range), as.data.frame(tm))
save_atomic(out, out_file)
save_atomic(row, res_file, write.csv, row.names = FALSE)
cat(sprintf("Seed %d, %s, sample %d (%s): clusters %s (%d); S1 %s rho %s; S2 %s; %d s\nDone.\n", seed, scenario, s, grp,
            cl_source, row$n_clusters, if (s1$ok) "ok" else paste0("FAILED (", s1$error, ")"), format(row$rhoEst),
            if (!do_s2) "not requested" else if (isTRUE(s2_ok)) "ok" else paste0("FAILED (", s2_err, ")"), tm$seconds))
