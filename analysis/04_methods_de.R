# 04_methods_de.R
# Phase 4, Step 4.4: DE and scoring for the ambient-RNA methods (design
# sections 7, 9, 11), from the per-sample files of 04_methods_sample.R.
# One R process; light (pseudo-bulks only).
#
# SEED=<k> (default 1), SCENARIOS (default "f0,c1_f0.10,c6_f0.10", the
# small first pass), METHODS (default: all seven, "none, osca_filter,
# osca_control, osca_subtract, soupx_auto, soupx_hb, decontx").
# f0 must be among the scenarios (it is every method's baseline).
#
# Per method x scenario x tested type (primary model, FDR <= 0.05):
#   none:        de_pseudobulk() on the cell counts;
#   osca_filter: the "none" DE with genes failing the OSCA 10% filter
#                removed afterwards (Phase 2 / OSCA book; FDR not
#                recomputed); removed genes are "not called (filtered)";
#   soupx_auto:  de_pseudobulk() on the SoupX-corrected counts;
#   osca_control: like osca_filter with ambientContribNegative(^Hb[ab]-
#                controls) (Phase 2); osca_subtract: ambient profile scaled
#                to the Hb counts (controlAmbience), subtracted, rounded,
#                clipped at 0, then de_pseudobulk() (Phase 2);
#   soupx_hb, decontx: de_pseudobulk() on their corrected counts (DecontX
#                pseudo-bulk rounded).
# Tool failure (design section 7): the OSCA methods fail a scenario if any
# sample's OSCA profile has no UMIs (or an OSCA step errors); SoupX and
# DecontX if they failed on any sample. A failed method x scenario x seed gets one row in failures and
# no scores; nothing is substituted.
# Scores (section 11; same denominators for every method):
#   - class B FPs: class B genes called (either sign), total and without Hb
#     (wide Hb flag), and the excess over the SAME method's f = 0 run on the
#     same seed and type (section 11, agreed 2026-10-04); also C-pool not
#     planted and other-null calls;
#   - recovery of planted genes (called with the planted sign; filtered =
#     not found), by class A / C;
#   - FDP = (non-planted calls + wrong-sign planted calls) / calls;
#   - genes removed by each method's filters (filterByExpr, OSCA), by class;
#   - rho gap (SoupX auto, SoupX Hb, DecontX mean contamination over cells):
#     D(f) = mean rho over group B - mean over group A;
#     score D(c, f) - D(0) against the planted gap (mean over group B of
#     each sample's planted_rho_gap from the generator); section 11.
# Added for the full grid (2026-10-05, design section 11; existing columns
# unchanged): per type, calls and false calls (non-planted + wrong sign) at
# FDR 0.01 / 0.05 / 0.10 (calibration; post-DE OSCA filters keep the "none"
# FDR), class sizes and filtered counts for C-pool-unplanted and other nulls,
# median signed and absolute logFC of tested class B genes without Hb; one
# row per planted gene (planted_genes.csv: kept / called / recovered /
# wrong sign, estimated vs planted log2FC) for recovery by direction x
# |log2FC| and fold-change accuracy; rho gap without pool 24 as a CSV.
# Checks (stop if violated): group A samples give identical pseudo-bulks
# and SoupX rho in every scenario (same data, scenario-independent seed).
# Degenerate soup-range flags (generator record) are reported with the
# scenario's rows.
# Outputs: results/04_methods/seed<k>/scores.csv, scores_by_type.csv,
# rho.csv, rho_no_pool24.csv, rho_per_sample.csv, rho_f0_vs_implied.csv,
# planted_genes.csv, failures.csv, summary.txt.
# Sensitivity sets (Step 4.6, design section 4; added 2026-10-06). The
# defaults reproduce the primary run exactly:
#   SET          output folder results/04_sens/<SET>/seed<k> (default: the
#                primary results/04_methods/seed<k>);
#   SAMPLES      comma-separated samples to keep (default all 11); group A /
#                B are the plan's groups restricted to them; the plan's
#                planted genes and classes are kept;
#   FORMULA      "primary" (~ stage + batch + group, default) or
#                "stage_group" (~ stage + group);
#   LEGACY       "FALSE" (default) or "TRUE" (edgeR glmQLFit legacy);
#   SOUPX_IN_DIR per-sample results of analysis/04_soupx_range_sample.R for
#                one soup-range variant; their SoupX automatic and
#                marker-guided results replace the default-range ones, all
#                other methods are the primary per-sample results.
#
#   docker run --rm --name ambient-meth --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp -e SEED=1 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.3 Rscript analysis/04_methods_de.R
# Phase 4b step 8 (docs/phase4b_design.md; docs/decision_log.md, 2026-10-16). All
# opt-in; with none of these set the output is unchanged (regression: all 5
# seeds byte-identical to the stored Phase 4 DE):
#   METHODS may also name fastcar_primary, fastcar_secondary,
#                fastcar_recommended: the pseudo-bulk of 04b_fastcar_sample.R
#                (data/intermediate/04b_fastcar/<variant>/seed<k>); a sample
#                with ok FALSE fails the method x scenario x seed (reason =
#                its outcome); FastCAR has no rho.
#   CLUSTERS=data  SoupX automatic, SoupX marker-guided and DecontX results
#                (pseudo-bulks and rho) from data/intermediate/04b_datacl
#                (data-derived clusters, design D); other methods unchanged.
#   CLASSES=scenario_truth  mm scenarios are scored on the scenario-truth
#                classes (scenario_truth_classes(), 04_method_helpers.R:
#                class rule with q_cell; planted genes re-binned by truth r,
#                docs/decision_log.md, 2026-10-16); other scenarios on the plan's classes
#                (equal at w = 0.5). The class B excess of an mm row is over
#                the same method's f0 calls counted on that scenario's
#                truth class B set. Extra columns P_other_planted /
#                P_other_recovered. Default CLASSES=anchor (the plan).
#   Scenarios with groups "both" (eq): no f0 reuse (method_file()), and the
#                group A determinism check applies only to groups "B".
#   LOGFC_SHIFT=1  also writes logfc_shift.csv: per scenario x method x type
#                x class (null split by r band), the median / mean of
#                logFC(method) - logFC(none) over genes tested in both
#                (needs none among METHODS).
#   RES_ROOT     root for SET outputs (default results/04_sens); RES_DIR
#                replaces the whole output folder (regression runs).

source("analysis/sim_helpers.R")
source("analysis/04_de_helpers.R")
source("analysis/04_method_helpers.R")
check_root()
seed <- as.integer(Sys.getenv("SEED", "1"))
scenarios <- strsplit(Sys.getenv("SCENARIOS", "f0,c1_f0.10,c6_f0.10"), ",")[[1]]
ALL_METHODS <- c("none", "osca_filter", "osca_control", "osca_subtract", "soupx_auto", "soupx_hb", "decontx")
FASTCAR <- c(fastcar_primary = "primary", fastcar_secondary = "secondary", fastcar_recommended = "recommended")
methods <- strsplit(Sys.getenv("METHODS", paste(ALL_METHODS, collapse = ",")), ",")[[1]]
set_name <- Sys.getenv("SET")
samples <- if (nzchar(Sys.getenv("SAMPLES"))) as.integer(strsplit(Sys.getenv("SAMPLES"), ",")[[1]]) else SIM$samples
if (anyNA(samples) || !all(samples %in% SIM$samples) || anyDuplicated(samples)) stop("Bad SAMPLES: ", Sys.getenv("SAMPLES"))
samples <- SIM$samples[SIM$samples %in% samples]          # keep the standard order
formula_name <- Sys.getenv("FORMULA", "primary")
de_formula <- switch(formula_name, primary = DE$formula_primary, stage_group = ~ stage + group,
                     stop("FORMULA must be primary or stage_group"))
legacy <- switch(Sys.getenv("LEGACY", "FALSE"), "FALSE" = FALSE, "TRUE" = TRUE, stop("LEGACY must be TRUE or FALSE"))
soupx_in <- Sys.getenv("SOUPX_IN_DIR")
clusters <- Sys.getenv("CLUSTERS", "atlas")
if (!(clusters %in% c("atlas", "data"))) stop("CLUSTERS must be atlas or data")
classes_mode <- Sys.getenv("CLASSES", "anchor")
if (!(classes_mode %in% c("anchor", "scenario_truth"))) stop("CLASSES must be anchor or scenario_truth")
logfc_shift <- identical(Sys.getenv("LOGFC_SHIFT"), "1")
if (logfc_shift && !("none" %in% methods)) stop("LOGFC_SHIFT=1 needs none among METHODS")
if (!all(methods %in% c(ALL_METHODS, names(FASTCAR)))) stop("Unknown method: ", paste(setdiff(methods, c(ALL_METHODS, names(FASTCAR))), collapse = ", "))
POST_DE <- c("osca_filter", "osca_control")      # remove genes from the "none" DE
OSCA <- c("osca_filter", "osca_control", "osca_subtract")
RHO <- c(soupx_auto = "soupx", soupx_hb = "soupx_hb", decontx = "decontx")   # where each rho is stored
if (!("f0" %in% scenarios)) stop("SCENARIOS must include f0 (the baseline).")
invisible(lapply(scenarios, scenario_index))
t0 <- Sys.time()
in_dir <- file.path("data/intermediate/04_methods", sprintf("seed%d", seed))
res_dir <- if (nzchar(Sys.getenv("RES_DIR"))) Sys.getenv("RES_DIR") else
  if (nzchar(set_name)) file.path(Sys.getenv("RES_ROOT", "results/04_sens"), set_name, sprintf("seed%d", seed)) else
  file.path("results/04_methods", sprintf("seed%d", seed))
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
sh <- readRDS(shared_file())
plan <- readRDS(plan_file(seed))
genes <- sh$genes
hb_idx <- hb_marker_index(genes$symbol)    # ^Hb[ab]- markers / controls (8 genes)
group_A <- intersect(plan$group_A, samples)
group_B <- intersect(plan$group_B, samples)
if (!length(group_A) || !length(group_B)) stop("SAMPLES leave an empty group")
cd <- de_coldata(samples, sh$meta, group_B)

# Group A at f > 0 reuses its f0 result when the scenario file does not
# exist (full grid, design section 9); a missing group B or f0 result
# stops (method_file(), 04_method_helpers.R; tested by check 04p).
reused <- character()
load_scen <- function(sc) {
  out <- list()
  for (s in samples) {
    mf <- method_file(in_dir, sc, s, plan$group_B)   # stops on a missing group B or f0 result
    if (mf$reused) reused <<- c(reused, sprintf("%s/%d", sc, s))
    x <- readRDS(mf$path)
    if (nzchar(soupx_in)) {
      # SoupX soup-range variant: same lookup rules, own folder.
      vf <- method_file(file.path(soupx_in, sprintf("seed%d", seed)), sc, s, plan$group_B)
      v <- readRDS(vf$path)
      # as.integer: SIM$samples is double, the stored seed / sample integer.
      if (!identical(as.integer(c(v$seed, v$sample)), as.integer(c(seed, s))))
        stop("SoupX variant file does not match seed / sample ", s)
      if (!identical(v$scenario, if (vf$reused) "f0" else sc))
        stop("SoupX variant file for sample ", s, " has scenario ", v$scenario, ", expected ", sc)
      x$pb$soupx_auto <- v$pb$soupx_auto; x$pb$soupx_hb <- v$pb$soupx_hb
      x$soupx <- v$soupx; x$soupx_hb <- v$soupx_hb
    }
    if (clusters == "data") {
      # Data-derived clusters (design D): same lookup rules, own folder.
      vf <- method_file(file.path("data/intermediate/04b_datacl", sprintf("seed%d", seed)), sc, s, plan$group_B)
      v <- readRDS(vf$path)
      if (!identical(as.integer(c(v$seed, v$sample)), as.integer(c(seed, s))) || !identical(v$scenario, if (vf$reused) "f0" else sc))
        stop("Data-cluster file does not match seed / scenario / sample ", s, ": ", vf$path)
      x$pb$soupx_auto <- v$pb$soupx_auto; x$pb$soupx_hb <- v$pb$soupx_hb; x$pb$decontx <- v$pb$decontx
      x$soupx <- v$soupx; x$soupx_hb <- v$soupx_hb; x$decontx <- v$decontx
    }
    for (m in intersect(methods, names(FASTCAR))) {
      vf <- method_file(file.path("data/intermediate/04b_fastcar", FASTCAR[[m]], sprintf("seed%d", seed)), sc, s, plan$group_B)
      v <- readRDS(vf$path)
      if (!identical(as.integer(c(v$seed, v$sample)), as.integer(c(seed, s))) || !identical(v$scenario, if (vf$reused) "f0" else sc) ||
          !identical(v$variant, FASTCAR[[m]]))
        stop("FastCAR file does not match seed / scenario / sample / variant ", s, ": ", vf$path)
      if (isTRUE(v$ok) && is.null(v$pb)) stop("FastCAR file with ok TRUE but no pseudo-bulk: ", vf$path)
      x$pb[[m]] <- v$pb
      x$fastcar[[m]] <- list(ok = isTRUE(v$ok), error = v$outcome)
    }
    out[[as.character(s)]] <- x
  }
  out
}
dat <- setNames(lapply(scenarios, load_scen), scenarios)

# Determinism: group A samples are the same data in every scenario.
for (sc in setdiff(scenarios, "f0")) if (SIM$scenarios$groups[scenario_index(sc)] == "B") for (s in as.character(group_A)) {
  a <- dat[["f0"]][[s]]; b <- dat[[sc]][[s]]
  if (!identical(a$pb, b$pb) || !identical(a$ambient_osca, b$ambient_osca) || !identical(a$soupx$rho, b$soupx$rho) ||
      !identical(a$soupx_hb$rho, b$soupx_hb$rho) || !identical(a$decontx$rho, b$decontx$rho))
    stop("Group A sample ", s, " differs between f0 and ", sc)
}

gen_meta <- function(sc) {
  if (sc == "f0") return(NULL)
  do.call(rbind, lapply(group_B, function(s)
    read.csv(file.path(SIM$res_dir, sprintf("seed%d", seed), sc, sprintf("sample%d.csv", s)))))
}

# Per-sample failures: OSCA methods need a defined OSCA profile; SoupX and
# DecontX record their own success. A failure on any sample fails the
# method x scenario x seed (design section 7).
failure <- function(sc, m) {
  x <- dat[[sc]]
  if (m == "none") return(NULL)
  if (m %in% OSCA) {
    bad <- names(x)[vapply(x, function(y) sum(y$ambient_osca) == 0, TRUE)]
    reason <- "undefined OSCA profile (no UMIs in <= 100)"
  } else if (m %in% names(FASTCAR)) {
    bad <- names(x)[!vapply(x, function(y) isTRUE(y$fastcar[[m]]$ok), TRUE)]
    reason <- paste(unique(vapply(x[bad], function(y) y$fastcar[[m]]$error, "")), collapse = " | ")
  } else {
    bad <- names(x)[!vapply(x, function(y) isTRUE(y[[RHO[[m]]]]$ok), TRUE)]
    reason <- paste(unique(vapply(x[bad], function(y) y[[RHO[[m]]]]$error, "")), collapse = " | ")
  }
  if (!length(bad)) return(NULL)
  data.frame(seed = seed, scenario = sc, method = m, failed_samples = paste(bad, collapse = ","),
             reason = reason, stringsAsFactors = FALSE)
}

pb_mat <- function(sc, key, ct) {
  x <- vapply(dat[[sc]], function(y) y$pb[[key]][, ct], numeric(nrow(genes)))
  colnames(x) <- as.character(samples)
  x
}
amb_mat <- function(sc) vapply(dat[[sc]], function(y) y$ambient_osca, numeric(nrow(genes)))

# Classes per scenario: the plan's, or (CLASSES=scenario_truth, mm
# scenarios) the scenario-truth classes for the scenario's w_cell.
truth_cache <- list()
classes_for <- function(sc, ct) {
  i <- scenario_index(sc)
  if (classes_mode == "anchor" || SIM$scenarios$family[i] != "mm")
    return(list(cl = plan$classes[[ct]], pl = plan$planted[plan$planted$celltype == ct, ]))
  if (is.null(truth_cache[[sc]])) truth_cache[[sc]] <<- scenario_truth_classes(plan, sh, SIM$scenarios$w_cell[i])
  truth_cache[[sc]][[ct]]
}
if (classes_mode != "anchor") invisible(scenario_truth_classes(plan, sh, SIM$w))   # self-check at w = 0.5
called_store <- list()
rows <- list(); fails <- list(); de_cache <- list(); pg_rows <- list()
for (sc in scenarios) for (m in methods) {
  fl <- failure(sc, m)
  if (!is.null(fl)) { fails[[length(fails) + 1]] <- fl; next }
  # OSCA steps run on the pseudo-bulks; an error there is a tool failure.
  osca_err <- NULL
  mrows <- list(); mpg <- list()
  for (ct in SIM$tested) {
    pb <- pb_mat(sc, if (m %in% c(POST_DE, "osca_subtract")) "none" else m, ct)
    keep_m <- rep(TRUE, nrow(genes))
    if (m %in% OSCA) {
      r <- tryCatch({
        amb <- amb_mat(sc)
        if (m == "osca_filter") keep_m <- osca_filter_keep(pb, amb)$keep
        if (m == "osca_control") keep_m <- osca_control_keep(pb, amb, hb_idx)$keep
        if (m == "osca_subtract") pb <- osca_subtract(pb, amb, hb_idx)
        NULL
      }, error = function(e) conditionMessage(e))
      if (!is.null(r)) { osca_err <- r; break }
    }
    key <- paste(sc, if (m %in% POST_DE) "none" else m, ct)
    if (is.null(de_cache[[key]])) {
      colnames(pb) <- as.character(samples)
      de_cache[[key]] <- de_pseudobulk(pb, cd, formula = de_formula, legacy = legacy)
    }
    tab <- de_cache[[key]]$table
    called <- tab$tested & tab$FDR <= DE$fdr & keep_m
    cx <- classes_for(sc, ct)
    cl <- cx$cl
    pl <- cx$pl
    called_store[[paste(sc, m, ct)]] <- called
    sgn <- ifelse(pl$direction == "up", 1, -1)
    rec <- called[pl$gene_index] & sign(tab$logFC[pl$gene_index]) == sgn
    wrong <- called[pl$gene_index] & sign(tab$logFC[pl$gene_index]) == -sgn
    np <- setdiff(which(called), pl$gene_index)
    isB <- cl$class == "B"
    kept <- tab$tested & keep_m
    cal <- vapply(c(0.01, 0.10), function(a) {
      ca <- kept & tab$FDR <= a
      wr <- ca[pl$gene_index] & sign(tab$logFC[pl$gene_index]) == -sgn
      c(sum(ca), length(setdiff(which(ca), pl$gene_index)) + sum(wr, na.rm = TRUE))
    }, c(0, 0))
    bt <- isB & !cl$hb & kept
    mpg[[length(mpg) + 1]] <- data.frame(
      seed = seed, scenario = sc, method = m, celltype = ct, gene_index = pl$gene_index, class = pl$class,
      direction = pl$direction, abs_log2fc = pl$abs_log2fc, planted_log2fc = sgn * pl$abs_log2fc,
      kept = kept[pl$gene_index], called = called[pl$gene_index], recovered = rec %in% TRUE,
      wrong_sign = wrong %in% TRUE, logFC = tab$logFC[pl$gene_index], stringsAsFactors = FALSE)
    mrows[[length(mrows) + 1]] <- data.frame(
      seed = seed, scenario = sc, method = m, celltype = ct,
      n_tested = sum(tab$tested & keep_m), filt_expr_B = sum(isB & !tab$tested),
      filt_osca_B = sum(isB & tab$tested & !keep_m), filt_planted = sum(!(tab$tested & keep_m)[pl$gene_index]),
      n_B = sum(isB), n_B_noHb = sum(isB & !cl$hb),
      B_FP = sum(called & isB), B_FP_noHb = sum(called & isB & !cl$hb),
      Cpool_FP = sum(called & cl$class == "Cpool_unplanted"), null_FP = sum(called[np] & cl$class[np] == "null"),
      A_recovered = sum(rec[pl$class == "A"], na.rm = TRUE), A_planted = sum(pl$class == "A"),
      C_recovered = sum(rec[pl$class == "C"], na.rm = TRUE), C_planted = sum(pl$class == "C"),
      wrong_direction = sum(wrong, na.rm = TRUE), calls = sum(called),
      FDP = if (sum(called)) (length(np) + sum(wrong, na.rm = TRUE)) / sum(called) else 0,
      false_calls = length(np) + sum(wrong, na.rm = TRUE),
      calls_01 = cal[1, 1], false_01 = cal[2, 1], calls_10 = cal[1, 2], false_10 = cal[2, 2],
      n_Cpool = sum(cl$class == "Cpool_unplanted"), n_null = sum(cl$class == "null"),
      filt_Cpool = sum(cl$class == "Cpool_unplanted" & !kept), filt_null = sum(cl$class == "null" & !kept),
      B_logFC_median_noHb = if (any(bt)) median(tab$logFC[bt]) else NA_real_,
      B_abslogFC_median_noHb = if (any(bt)) median(abs(tab$logFC[bt])) else NA_real_,
      stringsAsFactors = FALSE)
    if (classes_mode != "anchor") {
      mrows[[length(mrows)]]$P_other_planted <- sum(pl$class == "planted_other")
      mrows[[length(mrows)]]$P_other_recovered <- sum(rec[pl$class == "planted_other"], na.rm = TRUE)
    }
  }
  if (is.null(osca_err)) { rows <- c(rows, mrows); pg_rows <- c(pg_rows, mpg) } else
    fails[[length(fails) + 1]] <- data.frame(seed = seed, scenario = sc, method = m, failed_samples = "",
                                             reason = paste("OSCA step error:", osca_err), stringsAsFactors = FALSE)
}
by_type <- do.call(rbind, rows)
fails <- if (length(fails)) do.call(rbind, fails) else
  data.frame(seed = integer(), scenario = character(), method = character(), failed_samples = character(), reason = character())

# Excess over the same method's f = 0 run (same seed and type).
base <- by_type[by_type$scenario == "f0", c("method", "celltype", "B_FP", "B_FP_noHb")]
names(base)[3:4] <- c("B_FP_f0", "B_FP_noHb_f0")
by_type <- merge(by_type, base, by = c("method", "celltype"), all.x = TRUE, sort = FALSE)
if (classes_mode != "anchor") {
  # mm rows: the f0 baseline counted on the scenario's own (truth) class B set.
  for (i in which(SIM$scenarios$family[vapply(by_type$scenario, scenario_index, 0L)] == "mm")) {
    cl <- classes_for(by_type$scenario[i], by_type$celltype[i])$cl
    c0 <- called_store[[paste("f0", by_type$method[i], by_type$celltype[i])]]
    isB <- cl$class == "B"
    by_type$B_FP_f0[i] <- sum(c0 & isB); by_type$B_FP_noHb_f0[i] <- sum(c0 & isB & !cl$hb)
  }
}
by_type$B_FP_excess <- by_type$B_FP - by_type$B_FP_f0
by_type$B_FP_noHb_excess <- by_type$B_FP_noHb - by_type$B_FP_noHb_f0
ord <- order(match(by_type$scenario, scenarios), match(by_type$method, methods), match(by_type$celltype, SIM$tested))
by_type <- by_type[ord, ]
save_atomic(by_type, file.path(res_dir, "scores_by_type.csv"), write.csv, row.names = FALSE)

# Totals over the 4 tested types.
sum_cols <- c("filt_expr_B", "filt_osca_B", "filt_planted", "n_B", "n_B_noHb", "B_FP", "B_FP_noHb", "B_FP_f0",
              "B_FP_noHb_f0", "B_FP_excess", "B_FP_noHb_excess", "Cpool_FP", "null_FP", "A_recovered", "A_planted",
              "C_recovered", "C_planted", "wrong_direction", "calls")
tot <- aggregate(by_type[, sum_cols], by_type[, c("scenario", "method")], sum)
tot$A_recovery <- round(tot$A_recovered / tot$A_planted, 3)
tot$C_recovery <- round(tot$C_recovered / tot$C_planted, 3)
mf <- aggregate(FDP ~ scenario + method, by_type, mean)
tot$mean_FDP <- round(mf$FDP[match(paste(tot$scenario, tot$method), paste(mf$scenario, mf$method))], 4)
tot <- tot[order(match(tot$scenario, scenarios), match(tot$method, methods)), ]
save_atomic(tot, file.path(res_dir, "scores.csv"), write.csv, row.names = FALSE)
save_atomic(fails, file.path(res_dir, "failures.csv"), write.csv, row.names = FALSE)
save_atomic(do.call(rbind, pg_rows), file.path(res_dir, "planted_genes.csv"), write.csv, row.names = FALSE)

# logFC shift (design B outcomes): method - none on the same data, per
# gene, summarised by class (null split by r band).
if (logfc_shift) {
  rband <- function(r) as.character(cut(r, c(-Inf, 1, 3, 10, Inf), right = FALSE, labels = c("r<1", "1<=r<3", "3<=r<10", "r>=10")))
  sh_rows <- list()
  for (sc in scenarios) for (m in setdiff(methods, c("none", POST_DE))) for (ct in SIM$tested) {
    a <- de_cache[[paste(sc, m, ct)]]; b <- de_cache[[paste(sc, "none", ct)]]
    if (is.null(a) || is.null(b)) next
    cl <- classes_for(sc, ct)$cl
    grp <- ifelse(cl$class == "null", paste0("null ", rband(cl$r)), cl$class)
    ok <- a$table$tested & b$table$tested
    d <- a$table$logFC - b$table$logFC
    for (g in sort(unique(grp[ok]))) {
      w <- ok & grp == g
      sh_rows[[length(sh_rows) + 1]] <- data.frame(seed = seed, scenario = sc, method = m, celltype = ct, class = g,
        n = sum(w), median_shift = median(d[w]), mean_shift = mean(d[w]), stringsAsFactors = FALSE)
    }
  }
  save_atomic(do.call(rbind, sh_rows), file.path(res_dir, "logfc_shift.csv"), write.csv, row.names = FALSE)
}

# Rho gap (SoupX automatic, SoupX marker-guided, DecontX mean over cells):
# D = mean rho over group B - mean over group A; score D(c, f) - D(0)
# against the planted gap (design section 11).
rho_of <- function(sc, m) vapply(dat[[sc]], function(y) {
  v <- y[[RHO[[m]]]]$rho
  if (is.null(v) || !length(v)) NA_real_ else v
}, 0)
rho_rows <- list()
for (m in intersect(names(RHO), methods)) {
  D <- function(sc) {
    r <- rho_of(sc, m)
    mean(r[as.character(group_B)]) - mean(r[as.character(group_A)])
  }
  ok_f0 <- is.null(failure("f0", m))
  for (sc in scenarios) {
    r <- rho_of(sc, m)
    gm <- gen_meta(sc)
    ok <- is.null(failure(sc, m))
    rho_rows[[length(rho_rows) + 1]] <- data.frame(
      seed = seed, method = m, scenario = sc, ok = ok,
      rho_A_mean = mean(r[as.character(group_A)]), rho_B_mean = mean(r[as.character(group_B)]),
      D = if (ok) D(sc) else NA, D_minus_D0 = if (ok && ok_f0) D(sc) - D("f0") else NA,
      planted_gap = if (is.null(gm)) 0 else mean(gm$planted_rho_gap),
      rho_per_sample = paste(sprintf("%s:%.4f", names(r), r), collapse = " "),
      stringsAsFactors = FALSE)
  }
}
rho <- if (length(rho_rows)) do.call(rbind, rho_rows) else NULL
if (!is.null(rho)) save_atomic(rho, file.path(res_dir, "rho.csv"), write.csv, row.names = FALSE)

# Pool 24 shown separately (decided 2026-10-04): its native soup has almost
# no Hb, so the marker-guided estimate follows the scenario's assumed native
# capture at f > 0 but sees native ambient at about the c = 1 level at f0,
# and its rho change is inflated at c = 6 (docs/decision_log.md, 2026-10-04, 04o). Reported:
#   - the gap D - D(f0) recomputed without pool 24 (both groups);
#   - per group B sample: rho(f) - rho(f0) against its own planted gap,
#     with pool 24 samples flagged.
pool24 <- sh$meta$sample[sh$meta$pool == 24]
rho_np <- list(); rho_ps <- list()
for (m in intersect(names(RHO), methods)) for (sc in setdiff(scenarios, "f0")) {
  if (!is.null(failure(sc, m)) || !is.null(failure("f0", m))) next
  r <- rho_of(sc, m); r0 <- rho_of("f0", m)
  Bn <- as.character(setdiff(group_B, pool24)); An <- as.character(setdiff(group_A, pool24))
  gm <- gen_meta(sc)
  rho_np[[length(rho_np) + 1]] <- data.frame(method = m, scenario = sc,
    D_minus_D0_no_pool24 = (mean(r[Bn]) - mean(r[An])) - (mean(r0[Bn]) - mean(r0[An])),
    planted_gap_no_pool24 = mean(gm$planted_rho_gap[!(gm$sample %in% pool24)]), stringsAsFactors = FALSE)
  for (b in group_B) rho_ps[[length(rho_ps) + 1]] <- data.frame(method = m, scenario = sc, sample = b,
    pool24 = b %in% pool24, delta_rho = r[[as.character(b)]] - r0[[as.character(b)]],
    planted_gap = gm$planted_rho_gap[gm$sample == b], stringsAsFactors = FALSE)
}
rho_np <- if (length(rho_np)) do.call(rbind, rho_np) else NULL
rho_ps <- if (length(rho_ps)) do.call(rbind, rho_ps) else NULL
if (!is.null(rho_np)) save_atomic(cbind(seed = seed, rho_np), file.path(res_dir, "rho_no_pool24.csv"), write.csv, row.names = FALSE)
if (!is.null(rho_ps)) save_atomic(rho_ps, file.path(res_dir, "rho_per_sample.csv"), write.csv, row.names = FALSE)

# Each tool's rho at f = 0 vs the implied native rho t / median library
# (check 04e). Reported only; not used to change c.
rho_f0 <- NULL
if (length(intersect(names(RHO), methods))) {
  rho_f0 <- do.call(rbind, lapply(samples, function(s) {
    e <- read.csv(sprintf("results/checks/04e_empty_droplet_rho/atlas_sample%d.csv", s))
    imp <- e$t_typical / e$lib_median
    out <- data.frame(sample = s, group = if (s %in% group_B) "B" else "A",
                      pool = sh$meta$pool[sh$meta$sample == s], implied_rho = signif(imp, 3))
    for (m in intersect(names(RHO), methods)) {
      r <- rho_of("f0", m)[[as.character(s)]]
      out[[paste0(m, "_rho")]] <- round(r, 4)
      out[[paste0(m, "_ratio")]] <- round(r / imp, 2)
    }
    out
  }))
  save_atomic(rho_f0, file.path(res_dir, "rho_f0_vs_implied.csv"), write.csv, row.names = FALSE)
}

flags <- do.call(rbind, lapply(setdiff(scenarios, "f0"), function(sc) {
  gm <- gen_meta(sc)
  data.frame(scenario = sc, flags = paste(sprintf("%d:%s", gm$sample, gm$soup_range_flag)[gm$soup_range_flag != "ok"], collapse = ", "))
}))

pr <- function(x) capture.output(print(x, row.names = FALSE))
txt <- c(sprintf("# Methods, seed %d (%s UTC)", seed, format(Sys.time(), tz = "UTC")),
         paste("Scenarios:", paste(scenarios, collapse = ", "), "| Methods:", paste(methods, collapse = ", ")),
         paste("Group B:", paste(group_B, collapse = ", "), "| Group A:", paste(group_A, collapse = ", ")),
         sprintf("Set: %s | samples: %d | formula: %s | legacy: %s | SoupX variant: %s",
                 if (nzchar(set_name)) set_name else "primary", length(samples), formula_name, legacy,
                 if (nzchar(soupx_in)) soupx_in else "none (default range)"),
         if (clusters != "atlas" || classes_mode != "anchor" || any(methods %in% names(FASTCAR)) || logfc_shift)
           sprintf("Phase 4b: clusters %s | classes %s | logFC shift %s", clusters, classes_mode, logfc_shift),
         "Checks: group A pseudo-bulks (every method), OSCA profiles and SoupX auto / Hb and DecontX rho identical across scenarios: OK",
         sprintf("Group A at f > 0 reusing f0 results: %d sample-scenarios%s", length(reused),
                 if (length(reused)) " (identity check is trivial for these; verified on seed 1)" else ""), "",
         "## Soup-range flags (generator record, group B; non-ok only)", pr(flags), "",
         "## Tool failures (method x scenario x seed; excluded from scores)",
         if (nrow(fails)) pr(fails) else "  none", "",
         "## Totals over the 4 tested types",
         pr(tot[, c("scenario", "method", "B_FP", "B_FP_excess", "B_FP_noHb", "B_FP_noHb_excess", "n_B", "n_B_noHb",
                    "Cpool_FP", "null_FP", "A_recovery", "C_recovery", "wrong_direction", "calls", "mean_FDP")]), "",
         "## Genes removed by filters (totals over types)",
         pr(tot[, c("scenario", "method", "filt_expr_B", "filt_osca_B", "filt_planted")]), "",
         "## Per tested type",
         pr(by_type[, c("scenario", "method", "celltype", "B_FP", "B_FP_excess", "B_FP_noHb", "B_FP_noHb_excess",
                        "A_recovered", "C_recovered", "wrong_direction", "calls", "FDP", "filt_osca_B", "filt_planted")]), "")
if (!is.null(rho)) txt <- c(txt, "## Rho gap (D = mean rho B - mean rho A; score D - D(f0) vs planted gap)",
                            pr(rho[, c("method", "scenario", "ok", "rho_A_mean", "rho_B_mean", "D", "D_minus_D0", "planted_gap")]),
                            "  per-sample rho:", paste0("  ", rho$method, " ", rho$scenario, ": ", rho$rho_per_sample), "")
if (!is.null(rho_np)) txt <- c(txt,
  "## Rho gap without pool 24 (headline for SoupX marker-guided; pool 24 shown separately below)",
  pr(transform(rho_np, D_minus_D0_no_pool24 = round(D_minus_D0_no_pool24, 4), planted_gap_no_pool24 = round(planted_gap_no_pool24, 4))), "",
  "## Per group B sample: rho(f) - rho(f0) vs its planted gap (pool 24 flagged)",
  pr(transform(rho_ps, delta_rho = round(delta_rho, 4), planted_gap = round(planted_gap, 4))), "")
if (!is.null(rho_f0)) txt <- c(txt,
  "## Rho at f = 0 vs implied native rho (t / median library, 04e); ratio = tool / implied (report only)",
  pr(rho_f0), vapply(grep("_ratio$", names(rho_f0), value = TRUE), function(k)
    sprintf("  %s: median %.2f, range %.2f-%.2f", k, median(rho_f0[[k]]), min(rho_f0[[k]]), max(rho_f0[[k]])), ""), "")
txt <- c(txt, sprintf("%d s", round(as.numeric(difftime(Sys.time(), t0, units = "secs")))), "Done.")
save_atomic(txt, file.path(res_dir, "summary.txt"), writeLines)
cat(txt, sep = "\n")
