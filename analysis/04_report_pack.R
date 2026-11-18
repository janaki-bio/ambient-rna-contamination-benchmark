# 04_report_pack.R
# Phase 4, Step 4.7, part 1 (2026-10-07): report data pack. Reads existing
# outputs only (results/04_grid, results/04_sens, results/04_sim,
# results/04_null, results/04_recovery, results/checks, the seed plans and
# the per-gene DE detail of analysis/04_report_de_detail.R) and writes
# results/04_report/data_pack.md plus CSVs (results/04_report/csv/) and
# figure PNGs (results/04_report/figures/). No simulation, method or DE is
# run here. Every value carries its source; values computed here that are
# not in a summary file are labelled "post hoc, descriptive".
# The decision timeline (results/04_report/timeline.md / .csv) was compiled
# from docs/decision_log.md separately and is included as is.
#
#   docker run --rm --memory=10g --memory-swap=10g --user "$(id -u):$(id -g)" \
#     -e HOME=/tmp -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.3 Rscript analysis/04_report_pack.R

source("analysis/sim_helpers.R")
check_root()
t0 <- Sys.time()
OUT <- "results/04_report"; CSV <- file.path(OUT, "csv"); FIG <- file.path(OUT, "figures")
dir.create(CSV, recursive = TRUE, showWarnings = FALSE); dir.create(FIG, recursive = TRUE, showWarnings = FALSE)
SEEDS <- 1:5
METHODS <- c("none", "osca_filter", "osca_control", "osca_subtract", "soupx_auto", "soupx_hb", "decontx")
LABEL <- c(none = "None", osca_filter = "OSCA 10% filter", osca_control = "OSCA control genes",
           osca_subtract = "OSCA subtraction", soupx_auto = "SoupX automatic", soupx_hb = "SoupX marker-guided",
           decontx = "DecontX")
C6 <- c("c6_f0.02", "c6_f0.05", "c6_f0.10", "c6_f0.20"); C1 <- c("c1_f0.02", "c1_f0.05", "c1_f0.10")
ALLSC <- c("f0", C6, C1)
PH <- "**post hoc, descriptive**"
GS <- "results/04_grid/summary/primary/stats.csv"
st <- read.csv(GS, stringsAsFactors = FALSE)
str_rob <- read.csv("results/04_grid/summary/robust/stats.csv", stringsAsFactors = FALSE)
psd <- read.csv("results/04_grid/summary/primary/per_seed.csv", stringsAsFactors = FALSE)
plans <- lapply(SEEDS, function(s) readRDS(plan_file(s)))

md <- character()
add <- function(...) md <<- c(md, ...)
wcsv <- function(x, name) { write.csv(x, file.path(CSV, name), row.names = FALSE); invisible(file.path(CSV, name)) }
f3 <- function(x, d = 3) ifelse(is.na(x), "NA", formatC(round(x, d), format = "f", digits = d))
mdtab <- function(df) {
  df[] <- lapply(df, function(x) if (is.numeric(x)) ifelse(is.na(x), "", format(x, trim = TRUE, drop0trailing = TRUE)) else ifelse(is.na(x), "", as.character(x)))
  c(paste0("| ", paste(names(df), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(gsub("\\|", "\\\\|", r), collapse = " | "), " |")), "")
}
# One stats.csv cell: mean [min, max] n (F: failed seeds).
cell <- function(stt, metric, sc, m, d = 3) {
  r <- stt[stt$metric == metric & stt$scenario == sc & stt$method == m, ]
  if (!nrow(r)) return("")
  fl <- if (nzchar(r$failed_seeds) && !is.na(r$failed_seeds)) paste0(" F:", r$failed_seeds) else ""
  if (r$n == 0) return(paste0("failed", fl))
  if (is.na(r$min)) return(paste0(f3(r$mean, d), " (n ", r$n, ")", fl))
  paste0(f3(r$mean, d), " [", f3(r$min, d), ", ", f3(r$max, d), "] n", r$n, fl)
}
grid_tab <- function(stt, metric, scen, d = 3, methods = METHODS) {
  x <- data.frame(method = LABEL[methods], stringsAsFactors = FALSE)
  for (sc in scen) x[[sc]] <- vapply(methods, function(m) cell(stt, metric, sc, m, d), "")
  x
}
src <- function(...) add(paste0("Source: ", ...), "")

add("# Phase 4 report data pack",
    sprintf("Generated %s UTC by analysis/04_report_pack.R (Step 4.7, part 1). Reads existing outputs only; no simulation, method or DE run in this script.", format(Sys.time(), tz = "UTC", "%Y-%m-%d %H:%M")),
    "",
    "Conventions: seed summaries are mean [min, max] n over seeds 1-5 (F: failed seeds, never averaged in), as in results/04_grid/summary/primary/stats.csv (columns metric, scenario, method, n, mean, min, max, failed_seeds). Primary = all seeds; robust = without seed 3 at c1_f0.02 and seed 5 at c1_f0.10. Values labelled \"post hoc, descriptive\" were computed for this pack and are not in any summary file.",
    "Per-gene values for sections 5b and 5h come from data/intermediate/04_report/de_detail_seed<k>.rds (analysis/04_report_de_detail.R): the grid's own DE re-fitted on the saved per-sample pseudo-bulks, verified identical to scores_by_type.csv (calls, class B / C-pool / null FPs, false calls; all 7 methods) and planted_genes.csv (logFC of every planted gene) before saving.",
    "CSV versions of every table are in results/04_report/csv/.", "")

# ---------------------------------------------------------------- 1 Design
add("## 1. Design", "")
smp <- read.csv("results/04_sim/base/samples.csv")
s1 <- smp[, c("sample", "stage", "pool", "seq_batch", "cells", "clean", "noncell", "win_lo", "win_hi", "t", "med_L")]
names(s1) <- c("sample", "stage", "pool", "seq_batch", "cells", "clean_cells", "noncell_droplets", "peak_lo", "peak_hi", "t_j", "median_clean_library")
add("### 1.1 Samples (11)", mdtab(s1)); wcsv(s1, "1_samples.csv")
src("results/04_sim/base/samples.csv (columns stage, pool, seq_batch, cells, clean, noncell, win_lo, win_hi = empty-droplet peak window, t = t_j typical empty-droplet count, med_L = median clean-cell library). Pool 24 = samples 33-35.")

sp <- do.call(rbind, lapply(SEEDS, function(s) { p <- plans[[s]]
  data.frame(seed = s, split_index = p$split_index, group_A = paste(p$group_A, collapse = ","), group_B = paste(p$group_B, collapse = ","),
             n_B = length(p$group_B), B_side = ifelse(length(p$group_B) == 6, "6-sample side", "5-sample side"),
             pool24_in_B = p$pool24_in_B, pool24_in_A = 3 - p$pool24_in_B, pool24_two_in = p$pool24_two_in, plan_rng_seed = p$plan_rng_seed) }))
add("### 1.2 Seeds: split, group B side, pool 24 allocation", mdtab(sp)); wcsv(sp, "1_seed_splits.csv")
src("data/intermediate/04_sim/seed<k>/plan.rds (split_index, group_A, group_B, pool24_in_B, pool24_two_in, plan_rng_seed); also results/04_sim/seed<k>/plan.txt.")

kk <- do.call(rbind, lapply(SEEDS, function(s) cbind(seed = s, read.csv(sprintf("results/04_sim/seed%d/k.csv", s)))))
kw <- reshape(kk[, c("seed", "sample", "scenario", "k")], idvar = c("seed", "sample"), timevar = "scenario", direction = "wide")
names(kw) <- sub("^k\\.", "", names(kw)); kw <- kw[, c("seed", "sample", C1, C6)]
kw[, c(C1, C6)] <- round(kw[, c(C1, C6)], 3)
add("### 1.3 k_j per group B sample and scenario", mdtab(kw)); wcsv(kk, "1_k_long.csv"); wcsv(kw, "1_k_wide.csv")
src("results/04_sim/seed<k>/k.csv (column k; also t, med_L, rng_seed). Group B samples only; group A samples get no extra soup.")

cs <- do.call(rbind, lapply(SEEDS, function(s) cbind(seed = s, read.csv(sprintf("results/04_sim/seed%d/class_sizes.csv", s)))))
cs$B_noHb <- cs$B - cs$B_hb
pt <- do.call(rbind, lapply(SEEDS, function(s) { p <- plans[[s]]$planted
  aggregate(cbind(planted_A = class == "A", planted_C = class == "C") ~ celltype, p, sum) |> transform(seed = s) }))
cs <- merge(cs, pt, by = c("seed", "celltype"), sort = FALSE)
cs1 <- cs[, c("seed", "celltype", "A_pool", "C_pool", "B", "B_hb", "B_noHb", "B_expressed", "Cpool_unplanted", "null", "planted_A", "planted_C")]
cs1 <- cs1[order(cs1$seed, match(cs1$celltype, SIM$tested)), ]
add("### 1.4 Class sizes per tested type and seed (as used in the grid)", mdtab(cs1)); wcsv(cs1, "1_class_sizes.csv")
tot <- aggregate(cbind(B, B_noHb, planted_A, planted_C) ~ seed, cs1, sum)
add("Totals over the 4 tested types:", mdtab(tot))
src("results/04_sim/seed<k>/class_sizes.csv (A_pool, C_pool, B, B_hb, B_expressed, Cpool_unplanted, null) and plan.rds $planted (planted_A / planted_C counted per type). B_noHb = B - B_hb (Hb = wide reporting flag, 10 genes). Classes use r_g = q_B,g / p_T,g with q_j from each group B sample's empty-droplet peak window (plan $q_j; the grid version; design check 04f used 0 < UMIs < 100 instead). B is the same in every scenario of a seed (defined at f = 0.10, docs/phase4_design.md section 'Gene classes'). Class B totals match scores n_B (391 per seed in seed 1).")

# ---------------------------------------------------------------- 2 Timeline
add("## 2. Decision timeline (design changes after v4, 2026-10-03)", "")
tl <- if (file.exists(file.path(OUT, "timeline.md"))) readLines(file.path(OUT, "timeline.md")) else "timeline.md missing"
add(tl, "", "Source: results/04_report/timeline.md / timeline.csv, compiled from docs/decision_log.md, docs/phase4_design.md and the numbered decisions in docs/decision_log.md.", "")

# ---------------------------------------------------------------- 3 Validation
add("## 3. Validation", "")
j <- read.csv("results/checks/04j_raw_vs_processed/raw_vs_processed.csv")
add(sprintf("### 3.1 Raw vs processed (04j)\nAll 11 samples: all_ok = %s (%d of %d TRUE; abs_diff max %s; nnz_equal all %s).",
            all(j$all_ok), sum(j$all_ok), nrow(j), max(j$abs_diff), all(j$nnz_equal)), "")
src("results/checks/04j_raw_vs_processed/raw_vs_processed.csv (all_ok, abs_diff, nnz_equal); summary.txt last line 'All 11 samples: raw cell columns equal the processed counts.'")

# 04k: per check, number of tests and failures, from the per-row CSVs.
kdir <- "results/checks/04k_sim_checks"
rd <- function(s, pat, grp = NULL) { fs <- list.files(file.path(kdir, sprintf("seed%d", s)), pattern = pat, full.names = TRUE)
  xs <- lapply(fs, read.csv, stringsAsFactors = FALSE)
  if (!is.null(grp)) xs <- Filter(function(x) x$group[1] == grp, xs)
  do.call(rbind, xs) }
kb <- do.call(rbind, lapply(SEEDS, function(s) rd(s, "^c[16]_f[0-9.]+_sample[0-9]+\\.csv$", "B")))
ka <- do.call(rbind, lapply(SEEDS, function(s) rd(s, "^c[16]_f[0-9.]+_sample[0-9]+\\.csv$", "A")[, c("seed", "layer", "sample", "pass")]))
kp <- do.call(rbind, lapply(SEEDS, function(s) rd(s, "^planted_sample[0-9]+\\.csv$")))
kf <- do.call(rbind, lapply(SEEDS, function(s) rd(s, "^f0_sample[0-9]+\\.csv$")))
kr <- do.call(rbind, lapply(SEEDS, function(s) { x <- rd(s, "^reproduce_.*\\.csv$"); x[, intersect(names(x), c("seed", "layer", "sample", "pass"))] }))
kg <- do.call(rbind, lapply(SEEDS, function(s) { x <- rd(s, "^loader_guard_.*\\.csv$"); x[, intersect(names(x), c("seed", "layer", "sample", "group", "pass"))] }))
chk <- function(name, ok, family) data.frame(family = family, check = name, tests = length(ok), failures = sum(!ok), stringsAsFactors = FALSE)
k04 <- rbind(
  chk("dims / dimnames identical to base", kb$base_matches_coldata & kb$dimnames_identical, "group B scenario rows"),
  chk("own k equals plan k", kb$k_plan_match, "group B scenario rows"),
  chk("added counts >= 0 (non-cell, cells)", kb$nc_negative == 0 & kb$cell_negative == 0, "group B scenario rows"),
  chk("non-cell added totals == round(k n)", kb$nc_totals_exact, "group B scenario rows"),
  chk("cell added mean / mu within 4 SE", abs(kb$cell_mean_ratio - 1) <= kb$mean_tol, "group B scenario rows"),
  chk("cell added variance / mean within 4 SE", abs(kb$cell_var_ratio - 1) <= kb$var_tol, "group B scenario rows"),
  chk("non-cell composition max |z| <= threshold", kb$nc_comp_max_z <= kb$nc_comp_thr, "group B scenario rows"),
  chk("cell composition max |z| <= threshold", kb$cell_comp_max_z <= kb$cell_comp_thr, "group B scenario rows"),
  chk("non-cell added / native = k (rounding bound)", abs(kb$ratio_nc - 1) <= kb$ratio_nc_bound, "group B scenario rows"),
  chk("cell added / (c t) = k within 4 SE", abs(kb$ratio_cells - 1) <= kb$mean_tol, "group B scenario rows"),
  chk("expected median clean-cell f = f (1e-3)", abs(kb$f_med_expected / kb$f - 1) <= 1e-3, "group B scenario rows"),
  chk("realised median f within 4 SE", abs(kb$f_med_z) <= 4, "group B scenario rows"),
  chk("planted rho gap = generator record", kb$rho_gap_record_match, "group B scenario rows"),
  chk("soup-range counts and flag = record", kb$soup_record_match & kb$flag_record_match, "group B scenario rows"),
  chk("loader output = scenario file", kb$loader_eq_file, "group B scenario rows"),
  chk("row pass (all of the above)", kb$pass, "group B scenario rows"),
  chk("no scenario file; loader = planted cells + base non-cell", ka$pass, "group A scenario rows"),
  chk("thinning max |z| <= threshold", kp$max_abs_z <= kp$z_threshold, "planted layer (all samples)"),
  chk("only planted genes change, never up, right direction", kp$increases == 0 & kp$outside_changed == 0 & kp$other_direction_changed == 0, "planted layer (all samples)"),
  chk("row pass", kp$pass, "planted layer (all samples)"),
  chk("no f0 files; loader = planted + base", kf$pass, "f0 layer (all samples)"),
  chk("regenerated file identical", kr$pass, "reproduce (planted + c6_f0.10 per seed, plus both exception layers)"),
  chk("loader stops on missing / unexpected file", kg$pass, "loader guard (1 A + 1 B per seed)"))
add("### 3.2 Simulation checks (04k), seeds 1-5", mdtab(k04)); wcsv(k04, "3_04k_checks.csv")
fails <- kb[!kb$pass, c("seed", "layer", "sample", "cell_var_ratio", "var_tol", "var_z", "cell_comp_max_z", "cell_comp_thr")]
add("Failing rows (all group B scenario rows with pass = FALSE):", mdtab(fails))
src("results/checks/04k_sim_checks/seed<k>/<layer>_sample<s>.csv (pass rules in analysis/checks/04k_sim_checks.R lines 414-519; per-criterion counts recomputed here from the stored, rounded columns, ", PH, " - the row pass column is the authoritative result). Summary-level checks per seed (q_j recomputed, planted direction crossing, soup-range flags, loader guard) are PASS in every seed's results/checks/04k_sim_checks/seed<k>/summary.txt.")
kx <- read.csv("analysis/checks/04k_known_exceptions.csv", stringsAsFactors = FALSE)
add("### 3.3 Known exceptions (2)", mdtab(kx[, c("seed", "layer", "sample", "check", "value", "limit")]),
    sprintf("- Tests: %d group B scenario rows in seeds 1-5 (rows per seed %s); the variance and composition checks each run once per row (composition on cells and on non-cell droplets: %d + %d tests). Exception (2) is the only composition failure in %d group B rows (reason column: P(>= 1 in ~392 tests) = 0.32).",
            nrow(kb), paste(table(kb$seed), collapse = " / "), nrow(kb), nrow(kb), nrow(kb)), "")
src("analysis/checks/04k_known_exceptions.csv (value, limit, reason); row counts from the 04k per-row CSVs; policy in docs/phase4_design.md section 11 and docs/decision_log.md decision 30.")
vz <- kb$var_z; ss <- sum(vz^2)
vzt <- data.frame(rows = c("All (pre-specified)", "c1 (exploratory)", "c6 (exploratory)"),
                  N = c(length(vz), sum(grepl("^c1", kb$layer)), sum(grepl("^c6", kb$layer))),
                  sum_var_z2 = round(c(ss, sum(vz[grepl("^c1", kb$layer)]^2), sum(vz[grepl("^c6", kb$layer)]^2)), 1))
vzt$p_upper <- round(pchisq(vzt$sum_var_z2, vzt$N, lower.tail = FALSE), 4)
vzt$mean_z <- round(c(mean(vz), mean(vz[grepl("^c1", kb$layer)]), mean(vz[grepl("^c6", kb$layer)])), 3)
vzt$sd_z <- round(c(sd(vz), sd(vz[grepl("^c1", kb$layer)]), sd(vz[grepl("^c6", kb$layer)])), 3)
add("### 3.4 Pre-specified var_z chi-square", mdtab(vzt)); wcsv(vzt, "3_var_z_chisq.csv")
src("recomputed here from var_z in the 04k per-row CSVs (as stored, 2 decimals); docs/decision_log.md, 2026-10-05 records All: N 196, sum 218.5, p 0.130 (rule: investigate if p < 0.01) - same rule and inputs.")

nr <- read.csv("results/04_null/runs.csv"); nc <- read.csv("results/04_null/calls.csv")
add("### 3.5 Null (native data, method none, 10 splits x 4 types)",
    sprintf("- Runs with any call at FDR 0.05: %d of %d (pass rule: <= 2 pass, 3-4 review, >= 5 fail) -> PASS.", sum(nr$n_calls > 0), nrow(nr)),
    sprintf("- By pool 24 allocation: heavy group is B in %d runs (%d with calls), A in %d runs (%d with calls).",
            sum(nr$pool24_heavy_is_B), sum(nr$n_calls > 0 & nr$pool24_heavy_is_B), sum(!nr$pool24_heavy_is_B), sum(nr$n_calls > 0 & !nr$pool24_heavy_is_B)),
    sprintf("- Calls: %d in total; up in the pool-24-heavy group %d; r_native >= 10: %d; Hb: %d. Recurring genes (called in >= 2 runs): 0.", nrow(nc), sum(nc$up_in_pool24_heavy), sum(nc$r_native >= 10), sum(nc$hb)),
    "", mdtab(nc[, c("split", "celltype", "symbol", "logFC", "FDR", "up_in_pool24_heavy", "pool24_heavy_is_B", "r_native")]),
    "- p-value histograms: first bin (p < 0.05) holds 0.042-0.047 of p-values per type (uniform 0.050); results/04_null/pvalue_hist.png.", "")
src("results/04_null/runs.csv (n_calls, pool24_heavy_is_B), calls.csv, summary.txt (pass rule, histograms, recurrence).")
add("### 3.6 Uncontaminated recovery criteria (f = 0, planted DE, method none; 5 seeds x 4 types)",
    mdtab(data.frame(criterion = c("1 mean observed FDP <= 0.05", "2 recovery strictly increasing 0.5 < 1 < 2 in every type", "3 recovery at |log2FC| 2 >= 0.80 (power)", "4 max |median directional bias| <= 0.10", "5 no wrong-direction calls"),
                     value = c("0.0329 (per run 0.000-0.091; pooled 0.0337 = 75 / 2224)", "TRUE in all 4 types", "0.995-1.000 per type", "0.025", "0"),
                     verdict = rep("PASS", 5))),
    "- Recovery by |log2FC| (pooled, by type): 0.383-0.500 at 0.5, 0.938-0.960 at 1, 0.995-1.000 at 2.", "")
src("results/04_recovery/summary.txt, section 'Criteria' (lines 466-475) and 'Recovery by type and |log2FC|'; recovery.csv, bias.csv.")

# ---------------------------------------------------------------- 4 Primary
add("## 4. Primary results (c = 6)", "")
t1 <- grid_tab(st, "B_FP_noHb_excess", c("f0", C6), 1)
add("### 4.1 T1 class B false positives without Hb, excess over own f0", mdtab(t1)); wcsv(t1, "4_T1_B_excess_noHb.csv")
src(GS, ", metric B_FP_noHb_excess (also summary.txt T1).")
grad <- rbind(cbind(class = "class B (r >= 10) rate", grid_tab(st, "B_FP_rate", c("f0", C6), 4)),
              cbind(class = "C-pool unplanted (3 <= r < 10) rate", grid_tab(st, "Cpool_FP_rate", c("f0", C6), 4)),
              cbind(class = "other null rate", grid_tab(st, "null_FP_rate", c("f0", C6), 5)))
add("### 4.2 False-positive rate gradient: class B vs C-pool unplanted vs other nulls (share of genes in the class called)", mdtab(grad)); wcsv(grad, "4_FP_rate_gradient.csv")
src(GS, ", metrics B_FP_rate (with Hb), Cpool_FP_rate, null_FP_rate (rates, not excesses; no excess is stored for these classes).")
t2 <- grid_tab(st, "C_recovery", c("f0", C6), 3)
add("### 4.3 T2 class C recovery", mdtab(t2)); wcsv(t2, "4_T2_C_recovery.csv")
src(GS, ", metric C_recovery.")
pgs <- do.call(rbind, lapply(SEEDS, function(s) read.csv(sprintf("results/04_methods/seed%d/planted_genes.csv", s), stringsAsFactors = FALSE)))
dirc <- aggregate(recovered ~ seed + scenario + method + direction, pgs[pgs$class == "C", ], mean)
dsum <- do.call(rbind, lapply(split(dirc, list(dirc$scenario, dirc$method, dirc$direction), drop = TRUE), function(x)
  data.frame(scenario = x$scenario[1], method = x$method[1], direction = x$direction[1], n = nrow(x), mean = mean(x$recovered), min = min(x$recovered), max = max(x$recovered))))
wcsv(dsum, "4_T2_C_recovery_by_direction.csv")
dtab <- do.call(rbind, lapply(c("up", "down"), function(d) { x <- data.frame(direction = d, method = LABEL[METHODS], stringsAsFactors = FALSE)
  for (sc in c("f0", C6)) x[[sc]] <- vapply(METHODS, function(m) { r <- dsum[dsum$scenario == sc & dsum$method == m & dsum$direction == d, ]
    if (!nrow(r)) "" else paste0(f3(r$mean), " [", f3(r$min), ", ", f3(r$max), "] n", r$n) }, ""); x }))
add("### 4.4 T2 class C recovery by direction (up / down in group B)", mdtab(dtab))
src("results/04_methods/seed<k>/planted_genes.csv (class C rows; recovered = called with the planted sign), recovery per seed = mean over the seed's class C genes in the 4 types, then mean [min, max] over seeds - ", PH, ". By |log2FC| x direction the grid's own values are in ", GS, " (C_recovery_up_0.5 ... C_recovery_down_2).")
# A filtered method has no rows for failed seeds; none fail at c = 6.

# ---------------------------------------------------------------- 5 Secondary
add("## 5. Secondary results", "")
fd <- do.call(rbind, lapply(c("FDP_pooled_01", "FDP_pooled_05", "FDP_pooled_10", "FDP_pooled_seeds_05"), function(mt)
  cbind(metric = mt, grid_tab(st, mt, ALLSC, 3))))
add("### 5a FDP at FDR 0.01 / 0.05 / 0.10 (pooled over types per seed; seed mean [min, max]); FDP_pooled_seeds_05 = pooled over types and seeds", mdtab(fd)); wcsv(fd, "5a_FDP.csv")
src(GS, ", metrics FDP_pooled_01 / _05 / _10 and FDP_pooled_seeds_05 (single pooled value, no range). Note: the Phase 4 results summary's 'OSCA filters 0.77-0.83 at f 0.20' is FDP_pooled_seeds_05 (0.772 / 0.826); the seed mean of FDP_pooled_05 is 0.741 / 0.801.")

dd <- do.call(rbind, lapply(SEEDS, function(s) { f <- sprintf("data/intermediate/04_report/de_detail_seed%d.rds", s)
  if (file.exists(f)) readRDS(f) else NULL }))
have_dd <- !is.null(dd) && all(SEEDS %in% dd$seed)
if (have_dd) {
  # 5b: false calls by class for none and the post-DE OSCA filters.
  band <- function(r) cut(r, c(-Inf, 1, 3, 10, Inf), right = FALSE, labels = c("r < 1", "1 <= r < 3", "3 <= r < 10", "r >= 10"))
  pl_key <- unique(do.call(rbind, lapply(SEEDS, function(s) cbind(seed = s, plans[[s]]$planted[, c("celltype", "gene_index", "direction")]))))
  x <- dd[dd$method == "none" & dd$scenario %in% c("c6_f0.10", "c6_f0.20"), ]
  x <- merge(x, pl_key, by = c("seed", "celltype", "gene_index"), all.x = TRUE)
  x$called <- x$tested & x$FDR <= 0.05
  x$planted <- x$class %in% c("A", "C")
  x$wrong <- x$planted & sign(x$logFC) != ifelse(x$direction == "up", 1, -1)
  x$false <- x$called & (!x$planted | x$wrong)
  x$cat <- ifelse(x$planted, "planted, wrong sign", ifelse(x$hb, "Hb (any class)", ifelse(x$class == "B", "class B (not Hb)",
             ifelse(x$class == "Cpool_unplanted", "C-pool unplanted", paste0("other null, ", band(x$r_native))))))
  bb <- list(); tots <- list()
  for (m in c("none", "osca_filter", "osca_control")) {
    keep <- switch(m, none = rep(TRUE, nrow(x)), osca_filter = x$keep_osca_filter, osca_control = x$keep_osca_control)
    y <- x[x$called & keep, ]
    for (sc in c("c6_f0.10", "c6_f0.20")) for (s in SEEDS) {
      z <- y[y$scenario == sc & y$seed == s, ]
      tots[[length(tots) + 1]] <- data.frame(method = m, scenario = sc, seed = s, calls = nrow(z), false = sum(z$false))
    }
    fc <- aggregate(false ~ seed + scenario + cat, y[y$false, ], length)
    bb[[m]] <- transform(fc, method = m)
  }
  bb <- do.call(rbind, bb); tots <- do.call(rbind, tots)
  bb <- merge(bb, tots[, c("method", "scenario", "seed", "calls")], by = c("method", "scenario", "seed"))
  wcsv(tots, "5b_calls_false_totals_per_seed.csv")
  b_sum <- do.call(rbind, lapply(split(bb, list(bb$method, bb$scenario, bb$cat), drop = TRUE), function(z) {
    full <- merge(data.frame(seed = SEEDS), z, all.x = TRUE); full$false[is.na(full$false)] <- 0
    data.frame(method = z$method[1], scenario = z$scenario[1], category = z$cat[1], mean_false = mean(full$false), min = min(full$false), max = max(full$false)) }))
  calls_sum <- aggregate(calls ~ method + scenario, tots, mean)
  ftot <- aggregate(false ~ method + scenario, tots, mean)
  tots$fdp <- tots$false / tots$calls
  fdp_sum <- aggregate(fdp ~ method + scenario, tots, mean)
  wcsv(bb, "5b_false_calls_by_class_per_seed.csv"); wcsv(b_sum, "5b_false_calls_by_class.csv")
  cats <- c("class B (not Hb)", "Hb (any class)", "C-pool unplanted", "other null, r >= 10", "other null, 3 <= r < 10",
            "other null, 1 <= r < 3", "other null, r < 1", "planted, wrong sign")
  for (sc in c("c6_f0.10", "c6_f0.20")) {
    tb <- data.frame(category = c(cats, "TOTAL false calls", "all calls", "FDP (false / calls per seed, seed mean)"), stringsAsFactors = FALSE)
    for (m in c("none", "osca_filter", "osca_control")) {
      v <- vapply(cats, function(ca) { r <- b_sum[b_sum$method == m & b_sum$scenario == sc & b_sum$category == ca, ]
        if (!nrow(r)) "0" else paste0(f3(r$mean_false, 1), " [", r$min, ", ", r$max, "]") }, "")
      tf <- ftot$false[ftot$method == m & ftot$scenario == sc]; tc <- calls_sum$calls[calls_sum$method == m & calls_sum$scenario == sc]
      tb[[LABEL[m]]] <- c(v, f3(tf, 1), f3(tc, 1), f3(fdp_sum$fdp[fdp_sum$method == m & fdp_sum$scenario == sc], 3))
    }
    add(sprintf("### 5b False calls by class, %s (mean [min, max] per seed, summed over the 4 types) - %s", sc, PH), mdtab(tb))
  }
  add("Categories are exclusive: planted genes first, then Hb (wide flag), then class B, C-pool unplanted, and the remaining other nulls by native r band (r = q_B,g / p_T,g from the seed plan; Inf counts as r >= 10). Other nulls with r >= 10 are genes failing the class B added-count rule (too little expected soup).", "")
  src("data/intermediate/04_report/de_detail_seed<k>.rds (method none; keep_osca_filter / keep_osca_control masks; class, r_native, hb from plan.rds $classes) - ", PH, ". Totals per seed equal false_calls in results/04_methods/seed<k>/scores_by_type.csv (verified in 04_report_de_detail.R).")
} else add("### 5b - per-gene DE detail missing (run analysis/04_report_de_detail.R for seeds 1-5)", "")

ta <- rbind(cbind(metric = "A_recovery", grid_tab(st, "A_recovery", c("f0", C6), 3)),
            cbind(metric = "filt_planted (planted A + C removed, count)", grid_tab(st, "filt_planted", c("f0", C6), 1)),
            cbind(metric = "filt_osca_B (class B removed by OSCA filter, count)", grid_tab(st, "filt_osca_B", c("f0", C6), 1)),
            cbind(metric = "filt_expr_B (class B removed by filterByExpr, count)", grid_tab(st, "filt_expr_B", c("f0", C6), 1)))
add("### 5c Class A recovery and filter losses", mdtab(ta)); wcsv(ta, "5c_A_recovery_filters.csv")
src(GS, ", metrics A_recovery, filt_planted, filt_osca_B, filt_expr_B.")

lb <- st[st$metric == "C_lfc_bias" & st$scenario %in% ALLSC, c("scenario", "method", "n", "mean", "min", "max", "seeds", "values", "failed_seeds")]
lb <- lb[order(match(lb$method, METHODS), match(lb$scenario, ALLSC)), ]
lb$mean <- round(lb$mean, 3); lb$min <- round(lb$min, 3); lb$max <- round(lb$max, 3)
lb$values <- vapply(strsplit(lb$values, ","), function(v) paste(f3(as.numeric(v)), collapse = ", "), "")
add("### 5d Class C fold-change bias (median estimated - planted log2FC over kept class C genes), per seed", mdtab(lb)); wcsv(lb, "5d_C_lfc_bias_per_seed.csv")
src(GS, ", metric C_lfc_bias (columns seeds, values = per-seed values in seed order). OSCA filters: NaN where no class C gene is kept.")

rg <- rbind(cbind(set = "all samples, D - D(f0) - planted", grid_tab(st, "D0_err", c(C6, C1), 3, c("soupx_auto", "soupx_hb", "decontx"))),
            cbind(set = "without pool 24 (headline for marker-guided)", grid_tab(st, "D0_err_no_pool24", c(C6, C1), 3, c("soupx_auto", "soupx_hb", "decontx"))),
            cbind(set = "planted gap, all samples", grid_tab(st, "planted_gap", c(C6, C1), 3, "soupx_auto")),
            cbind(set = "planted gap, without pool 24", grid_tab(st, "planted_gap_no_pool24", c(C6, C1), 3, "soupx_auto")))
add("### 5e Rho gap vs planted", mdtab(rg)); wcsv(rg, "5e_rho_gap.csv")
src(GS, ", metrics D0_err (= D - D(f0) - planted), D0_err_no_pool24, planted_gap, planted_gap_no_pool24 (summary.txt T5).")
rps <- do.call(rbind, lapply(SEEDS, function(s) cbind(seed = s, read.csv(sprintf("results/04_methods/seed%d/rho_per_sample.csv", s)))))
p24 <- rps[rps$pool24, ]; p24$error <- round(p24$delta_rho - p24$planted_gap, 3); p24$planted_gap <- round(p24$planted_gap, 3)
p24 <- p24[order(p24$method, match(p24$scenario, c(C6, C1)), p24$seed, p24$sample), ]
wcsv(p24, "5e_pool24_per_sample.csv")
p24s <- p24[p24$method == "soupx_hb", c("scenario", "seed", "sample", "delta_rho", "planted_gap", "error")]
add("Pool 24 group B samples, SoupX marker-guided, rho(f) - rho(f0) vs own planted gap (per sample; all three rho methods in csv/5e_pool24_per_sample.csv):", mdtab(p24s))
src("results/04_methods/seed<k>/rho_per_sample.csv (pool24 = TRUE rows; delta_rho, planted_gap); error = delta_rho - planted_gap computed here (", PH, ").")
ri <- read.csv("results/04_grid/summary/rho_f0_vs_implied.csv")
ri2 <- ri[, c("seed", "sample", "group", "pool", "implied_rho", "soupx_auto_rho", "soupx_auto_ratio", "soupx_hb_rho", "soupx_hb_ratio", "decontx_ratio")]
add("SoupX f0 rho / implied native rho (c x t_j / median library; c = 1 implied) per sample and seed:", mdtab(ri2)); wcsv(ri2, "5e_rho_f0_vs_implied.csv")
med <- aggregate(cbind(soupx_auto_ratio, soupx_hb_ratio, decontx_ratio) ~ I(pool == 24), ri, median)
add(sprintf("Medians: not pool 24 - SoupX auto %.2f, marker-guided %.2f, DecontX %.2f; pool 24 - %.2f / %.2f / %.2f (summary.txt T8 reports the same medians). A ratio near 1 means the tool's native rho matches c = 1; near 6 matches c = 6.",
            med[1, 2], med[1, 3], med[1, 4], med[2, 2], med[2, 3], med[2, 4]), "")
src("results/04_grid/summary/rho_f0_vs_implied.csv (implied_rho, *_ratio = tool rho at f0 / implied_rho at c = 1); T8 in results/04_grid/summary/primary/summary.txt.")

c1t <- rbind(cbind(metric = "B_FP_noHb_excess", grid_tab(st, "B_FP_noHb_excess", C1, 1)),
             cbind(metric = "C_recovery", grid_tab(st, "C_recovery", C1, 3)),
             cbind(metric = "A_recovery", grid_tab(st, "A_recovery", C1, 3)),
             cbind(metric = "FDP_pooled_05", grid_tab(st, "FDP_pooled_05", C1, 3)),
             cbind(metric = "C_lfc_bias", grid_tab(st, "C_lfc_bias", C1, 3)))
add("### 5f c = 1 results", mdtab(c1t)); wcsv(c1t, "5f_c1.csv")
gf <- read.csv("results/04_grid/summary/failures.csv")
add("Tool failures in the primary grid (method x scenario x seed; excluded from every average):", mdtab(gf))
src(GS, " (c1 scenarios); results/04_grid/summary/failures.csv. Sample 28's default soup range is empty at c1_f0.10 when it is in group B (seeds 1, 2, 5); DecontX and None run in all seeds.")

cc <- read.csv("results/04_grid/summary/count_check.csv")
add("### 5g Count check (corrected value above input)",
    sprintf("- SoupX automatic: %d values above input summed over all %d sample x scenario x seed rows; DecontX: %d. Rows with any value above input: SoupX automatic %d, DecontX %d.",
            sum(cc$soupx_auto_values_above_input, na.rm = TRUE), nrow(cc), sum(cc$decontx_values_above_input, na.rm = TRUE),
            sum(cc$soupx_auto_values_above_input > 0, na.rm = TRUE), sum(cc$decontx_values_above_input > 0, na.rm = TRUE)),
    "- SoupX marker-guided and OSCA subtraction are not in the count check (count_check.csv has columns for SoupX automatic and DecontX only).", "")
src("results/04_grid/summary/count_check.csv; summary.txt T7.")

if (have_dd) {
  h <- dd[dd$hb & dd$scenario %in% c("f0", C6), c("seed", "scenario", "method", "celltype", "symbol", "tested", "logFC", "FDR")]
  hn <- h[h$method == "none", c("seed", "scenario", "celltype", "symbol", "tested", "logFC", "FDR")]
  names(hn)[5:7] <- c("tested_none", "logFC_none", "FDR_none")
  hm <- merge(h[h$method != "none", ], hn, by = c("seed", "scenario", "celltype", "symbol"))
  hm$both_tested <- hm$tested & hm$tested_none
  hm$widened <- hm$both_tested & abs(hm$logFC) > abs(hm$logFC_none)
  hm$widened_called <- hm$widened & hm$FDR <= 0.05
  hm$sign_flip_called <- hm$both_tested & sign(hm$logFC) != sign(hm$logFC_none) & hm$FDR <= 0.05
  hm$delta_abs <- abs(hm$logFC) - abs(hm$logFC_none)
  wcsv(hm[order(hm$method, hm$scenario, hm$seed, hm$celltype, hm$symbol), ], "5h_hb_logFC_vs_none.csv")
  hs <- do.call(rbind, lapply(split(hm, list(hm$method, hm$scenario), drop = TRUE), function(z) data.frame(
    method = z$method[1], scenario = z$scenario[1], gene_type_seed_rows = nrow(z), both_tested = sum(z$both_tested),
    widened = sum(z$widened), widened_and_called = sum(z$widened_called), widened_by_gt_0.5 = sum(z$both_tested & z$delta_abs > 0.5),
    sign_flip_called = sum(z$sign_flip_called), max_widening = round(max(c(-Inf, z$delta_abs[z$both_tested])), 2),
    median_abs_logFC_none = round(median(abs(z$logFC_none[z$both_tested])), 2), median_abs_logFC_method = round(median(abs(z$logFC[z$both_tested])), 2))))
  hs <- hs[order(match(hs$method, METHODS), match(hs$scenario, c("f0", C6))), ]
  wcsv(hs, "5h_hb_widening_summary.csv")
  hn_called <- aggregate(cbind(tested = tested_none, called_none = tested_none & FDR_none <= 0.05, up_in_B = tested_none & FDR_none <= 0.05 & logFC_none > 0) ~ scenario,
                         unique(hn), sum)
  add(sprintf("### 5h Phase 3 contrast: Hb genes (10, wide flag), logFC per correction vs None, tested types, c = 6 - %s", PH),
      "Uncorrected (None): Hb gene x type x seed rows tested, called at FDR 0.05, and called up in group B:", mdtab(hn_called),
      "Per correction vs None (rows = Hb gene x type x seed; widened = |logFC| larger than None's, both tested):", mdtab(hs))
  top <- hm[hm$both_tested & hm$delta_abs > 0, ]
  top <- head(top[order(-top$delta_abs), c("method", "scenario", "seed", "celltype", "symbol", "logFC_none", "logFC", "FDR_none", "FDR")], 15)
  top[, c("logFC_none", "logFC")] <- round(top[, c("logFC_none", "logFC")], 2); top$FDR_none <- signif(top$FDR_none, 2); top$FDR <- signif(top$FDR, 2)
  add(sprintf("Note: after correction most Hb genes fail filterByExpr (both_tested is %d-%d of 200 rows for the corrections vs %d-%d tested for None), so most Hb differences are removed by filtering, not shrunk; 'widened' counts only genes tested in both. SoupX automatic has %d rows with NA count check (failed samples, c1_f0.10) - not relevant here.",
              min(hs$both_tested), max(hs$both_tested), min(hn_called$tested), max(hn_called$tested), sum(is.na(cc$soupx_auto_values_above_input))),
      "Largest widenings (top 15 rows):", mdtab(top))
  src("data/intermediate/04_report/de_detail_seed<k>.rds (hb = TRUE rows; methods none, osca_subtract, soupx_auto, soupx_hb, decontx; f0 and c = 6) - ", PH, ". OSCA filters are not listed: they only remove genes from None's results, so they cannot change a logFC. Phase 3 reference: SoupX automatic moved Hbb-bh1 from -8.1 to -13.4 (docs/decision_log.md, 2026-09-27).")
} else add("### 5h - per-gene DE detail missing", "")

# ---------------------------------------------------------------- 6 Sensitivity
add("## 6. Sensitivity sets", "")
SETS <- c(legacy = "edgeR legacy", one_per_pool = "One per pool", no_pool24 = "Without pool 24", soupx_peak = "SoupX peak window", soupx_low10 = "SoupX 0-10 UMIs")
stm <- do.call(rbind, lapply(names(SETS), function(s) do.call(rbind, lapply(c("primary", "robust"), function(v) {
  x <- read.csv(sprintf("results/04_sens/%s/compare/%s/statements.csv", s, v), stringsAsFactors = FALSE)
  do.call(rbind, lapply(split(x, x$statement), function(z) data.frame(set = s, version = v, statement = z$statement[1], checks = nrow(z),
    assessable = sum(z$verdict != "not assessable"), changed = sum(z$verdict == "CHANGED"),
    n_seeds_range = paste(range(z$n), collapse = "-"), max_seeds_reversed = max(z$seeds_reversed),
    checks_any_seed_reversed = sum(z$seeds_reversed > 0), checks_mean_reversed = sum(z$mean_reversed %in% TRUE),
    verdict = if (any(z$verdict == "CHANGED")) "CHANGED" else if (all(z$verdict == "not assessable")) "not assessable" else "holds"))) }))))
wcsv(stm, "6_verdicts_detail.csv")
vt <- data.frame(statement = c("S1", "S2", "S3", "S4a", "S4b", "S5"))
for (s in names(SETS)) vt[[SETS[[s]]]] <- vapply(vt$statement, function(S) { r <- stm[stm$set == s & stm$version == "primary" & stm$statement == S, ]
  rr <- stm[stm$set == s & stm$version == "robust" & stm$statement == S, ]
  paste0(r$verdict, " (", r$assessable, "/", r$checks, " assessable; max seeds reversed ", r$max_seeds_reversed, ")",
         if (rr$verdict != r$verdict) paste0("; robust ", rr$verdict) else "") }, "")
add("### 6.1 Combined verdicts (primary version; robust identical unless stated)", mdtab(vt)); wcsv(vt, "6_verdicts.csv")
add("Changed checks (CHANGED = reversal in the seed mean and in >= 3 of n seeds; n < 3 = not assessable):")
chg <- do.call(rbind, lapply(names(SETS), function(s) { x <- read.csv(sprintf("results/04_sens/%s/compare/primary/statements.csv", s), stringsAsFactors = FALSE)
  x <- x[x$verdict == "CHANGED", ]; if (nrow(x)) cbind(set = s, x[, c("statement", "check", "scenario", "n", "seeds_reversed", "reversed_seeds", "detail")]) else NULL }))
add(mdtab(chg)); wcsv(chg, "6_changed_checks.csv")
src("results/04_sens/<set>/compare/<primary|robust>/statements.csv (one row per check: n, seeds_reversed, mean_reversed, verdict); rule in analysis/04_sens_compare.R line 51 and docs/phase4_design.md section 11.")

pw <- do.call(rbind, lapply(c("one_per_pool", "no_pool24"), function(s) {
  ss <- read.csv(sprintf("results/04_sens/%s/summary/primary/stats.csv", s), stringsAsFactors = FALSE)
  do.call(rbind, lapply(c("A_recovery", "FDP_pooled_05", "C_recovery"), function(mt) cbind(set = s, metric = mt, grid_tab(ss, mt, c("f0", C6), 3)))) }))
pw0 <- do.call(rbind, lapply(c("A_recovery", "FDP_pooled_05", "C_recovery"), function(mt) cbind(set = "primary (11 samples)", metric = mt, grid_tab(st, mt, c("f0", C6), 3))))
pw <- rbind(pw0, pw)
add("### 6.2 Power with 8 samples (4 vs 4, 4 residual df)", mdtab(pw)); wcsv(pw, "6_power_8_samples.csv")
src("results/04_sens/one_per_pool/summary/primary/stats.csv, results/04_sens/no_pool24/summary/primary/stats.csv, ", GS, " (metrics A_recovery, FDP_pooled_05, C_recovery).")

sets_csv <- read.csv("results/04_sens/sets.csv", stringsAsFactors = FALSE)
p24n <- function(set, s) switch(set, no_pool24 = 0L, one_per_pool = as.integer(sets_csv$pool24_kept_group[sets_csv$set == "one_per_pool" & sets_csv$seed == s] == "B"),
                                plans[[s]]$pool24_in_B)
s5 <- do.call(rbind, lapply(c("grid", names(SETS)), function(set) {
  f <- if (set == "grid") "results/04_grid/summary/primary/per_seed.csv" else sprintf("results/04_sens/%s/summary/primary/per_seed.csv", set)
  x <- read.csv(f, stringsAsFactors = FALSE); x <- x[x$method %in% c("osca_subtract", "soupx_hb") & x$scenario %in% C6, c("seed", "scenario", "method", "C_lfc_bias")]
  if (!nrow(x)) return(NULL)
  x$set <- set; x$pool24_in_B <- vapply(x$seed, function(s) p24n(if (set == "grid") "grid" else set, s), 1L); x }))
s5$C_lfc_bias <- round(s5$C_lfc_bias, 3)
wcsv(s5, "6_S5_bias_vs_pool24.csv")
s5a <- aggregate(C_lfc_bias ~ set + method + pool24_in_B, s5, function(v) c(n = length(v), mean = round(mean(v), 3), min = round(min(v), 3), max = round(max(v), 3)))
s5a <- do.call(data.frame, s5a); names(s5a) <- sub("C_lfc_bias\\.", "", names(s5a))
s5a <- s5a[order(s5a$method, match(s5a$set, c("grid", names(SETS))), s5a$pool24_in_B), ]
add(sprintf("### 6.3 S5: class C bias per seed vs number of pool 24 samples in group B (c = 6, all four f pooled; seed x f values) - grouping %s", PH), mdtab(s5a))
src("per_seed.csv of the grid and of each set (C_lfc_bias, seed x scenario values as stored); pool 24 count from plan.rds pool24_in_B (grid, legacy, soupx sets), results/04_sens/sets.csv pool24_kept_group (one per pool), 0 (without pool 24). Per-row values in csv/6_S5_bias_vs_pool24.csv.")

w4r <- readLines("results/checks/04r_soup_window/summary.txt")
add("### 6.4 SoupX peak-window set",
    paste0("- 04r: ", trimws(grep("^Rule works in", w4r, value = TRUE)), " -> the automatic 04e window rule fails (Jaccard < 0.80) in 64 of 77; set 3 therefore uses the true window (native window x (1 + k_j)), a best case."), "")
pk <- read.csv("results/04_sens/soupx_peak/summary/primary/stats.csv", stringsAsFactors = FALSE)
und <- rbind(cbind(set = "primary grid", metric = rep(c("B_FP_noHb_excess", "FDP_pooled_05", "C_lfc_bias", "C_recovery"), each = 2),
                   rbind(grid_tab(st, "B_FP_noHb_excess", C1, 1, c("soupx_auto", "soupx_hb")), grid_tab(st, "FDP_pooled_05", C1, 3, c("soupx_auto", "soupx_hb")),
                         grid_tab(st, "C_lfc_bias", C1, 3, c("soupx_auto", "soupx_hb")), grid_tab(st, "C_recovery", C1, 3, c("soupx_auto", "soupx_hb")))),
             cbind(set = "peak window", metric = rep(c("B_FP_noHb_excess", "FDP_pooled_05", "C_lfc_bias", "C_recovery"), each = 2),
                   rbind(grid_tab(pk, "B_FP_noHb_excess", C1, 1, c("soupx_auto", "soupx_hb")), grid_tab(pk, "FDP_pooled_05", C1, 3, c("soupx_auto", "soupx_hb")),
                         grid_tab(pk, "C_lfc_bias", C1, 3, c("soupx_auto", "soupx_hb")), grid_tab(pk, "C_recovery", C1, 3, c("soupx_auto", "soupx_hb")))))
add("Marker-guided under-correction at c = 1 (peak window vs primary grid):", mdtab(und)); wcsv(und, "6_peak_c1_undercorrection.csv")
ps <- read.csv("results/04_sens/soupx_peak/summary/primary/per_seed.csv", stringsAsFactors = FALSE)
s2c1 <- do.call(rbind, lapply(C1, function(sc) { n <- ps[ps$scenario == sc & ps$method == "none", ]; h <- ps[ps$scenario == sc & ps$method == "soupx_hb", ]
  h <- h[match(n$seed, h$seed), ]
  data.frame(scenario = sc, seed = n$seed, none_excess = n$B_FP_noHb_excess, hb_excess = h$B_FP_noHb_excess,
             ratio = round(h$B_FP_noHb_excess / n$B_FP_noHb_excess, 3), S2_rule_fails = h$B_FP_noHb_excess > 0.1 * n$B_FP_noHb_excess & h$B_FP_noHb_excess > 5) }))
add(sprintf("S2 rule applied at c = 1 (S2 is defined at c = 6 only) - %s:", PH), mdtab(s2c1)); wcsv(s2c1, "6_peak_c1_S2_rule.csv")
src("results/checks/04r_soup_window/summary.txt; results/04_sens/soupx_peak/summary/primary/stats.csv and per_seed.csv; ", GS, ". Ratios and the S2-rule flag computed here.")

# ---------------------------------------------------------------- 7 Figures
add("## 7. Figures", "")
desc <- c(F1 = "Class B FP excess (no Hb) vs f, c = 1 and c = 6 panels; lower panel corrections only on their own y-scale.",
          F2 = "Recovery of planted class A and class C genes vs f (y fixed 0-1).",
          F3 = "Trade-off: class C recovery (x) vs class B FP excess (y) at c6_f0.10, c6_f0.20, c1_f0.05; lower panel corrections only.",
          F4 = "Calibration: nominal FDR (0.01 / 0.05 / 0.10) vs observed FDP pooled over types and seeds, one panel per scenario.",
          F5 = "Class C log2FC bias vs f; lower panel corrections only.",
          F6 = "Rho gap: estimated D - D(f0) vs planted gap per seed x scenario (SoupX auto, DecontX all samples; marker-guided without pool 24); lower panel pool 24 marker-guided per sample.")
note <- c(F1 = "", F2 = "", F3 = "",
          F4 = "Not zoomed: None and the OSCA filters reach ~0.8 at c6_f0.20, so the corrections (0.02-0.05) sit on the floor and their calibration differences are not visible.",
          F5 = "",
          F6 = "Both panels share one axis range set by the largest value (pool 24 marker-guided overshoot up to ~0.34), which compresses the main panel (gaps 0.02-0.2).")
figs <- do.call(rbind, lapply(c("grid", names(SETS), "regress_default"), function(set) {
  root <- if (set == "grid") "results/04_grid/figures" else sprintf("results/04_sens/%s/figures", set)
  do.call(rbind, lapply(c("primary", "robust"), function(v) { fs <- list.files(file.path(root, v), pattern = "\\.png$", full.names = TRUE)
    if (!length(fs)) return(NULL)
    data.frame(set = set, version = v, figure = sub("_.*", "", basename(fs)), path = fs, stringsAsFactors = FALSE) })) }))
figs$description <- desc[figs$figure]
figs$axis_note <- note[figs$figure]
cap_wrong <- figs$set %in% c("soupx_peak")
figs$axis_note[cap_wrong] <- trimws(paste(figs$axis_note[cap_wrong], "Caption says c1_f0.10 default-range methods have seeds 3 and 4 only; in this set SoupX runs in all 5 seeds (hard-coded caption)."))
figs$axis_note[figs$set == "soupx_low10"] <- trimws(paste(figs$axis_note[figs$set == "soupx_low10"], "c = 6 only (f0 and c6 scenarios); SoupX fails at c6_f0.20 and in most seeds at c6_f0.05-0.10."))
figs$export <- ""
for (i in seq_len(nrow(figs))) if (figs$set[i] %in% c("grid", names(SETS)) && figs$version[i] == "primary") {
  dest <- file.path(FIG, sprintf("%s_%s", figs$set[i], basename(figs$path[i])))
  file.copy(figs$path[i], dest, overwrite = TRUE); figs$export[i] <- dest }
wcsv(figs, "7_figures.csv")
add(mdtab(figs[figs$version == "primary", c("set", "figure", "description", "axis_note", "path")]),
    "PNG size: F1 / F5 1800 x 1680, F2 1800 x 1300, F3 2000 x 1680, F4 2200 x 1200, F6 2000 x 1700 px (200 dpi at 9-11 in wide; report size, copied unchanged). Primary-version PNGs of the grid and the five sets are copied to results/04_report/figures/<set>_<file>.png; robust versions and PDFs stay in place (paths in csv/7_figures.csv). regress_default is the regression run of the sensitivity code (identical to the grid), not a result.", "")

# ---------------------------------------------------------------- Summary check
# Compares this pack with the Phase 4 results summary written on 2026-10-07
# (the project's working summary, not part of this repository). The
# "handoff" column holds that summary's values, quoted below as text; the
# "pack" column recomputes each one from the results. Differences are
# discussed in docs/decision_log.md, 2026-10-07.
add("## Appendix: Phase 4 results summary (full grid) vs this pack", "")
g <- function(mt, sc, m, w = "mean", stt = st) { r <- stt[stt$metric == mt & stt$scenario == sc & stt$method == m, ]; if (nrow(r)) r[[w]] else NA }
hc <- data.frame(item = character(), handoff = character(), pack = character(), stringsAsFactors = FALSE)
hadd <- function(i, h, p) hc[nrow(hc) + 1, ] <<- list(i, h, p)
hadd("T1 none c6_f0.02", "43 [37, 51]", sprintf("%.1f [%g, %g]", g("B_FP_noHb_excess", "c6_f0.02", "none"), g("B_FP_noHb_excess", "c6_f0.02", "none", "min"), g("B_FP_noHb_excess", "c6_f0.02", "none", "max")))
hadd("T1 none c6_f0.20", "364 [351, 382]", sprintf("%.1f [%g, %g]", g("B_FP_noHb_excess", "c6_f0.20", "none"), g("B_FP_noHb_excess", "c6_f0.20", "none", "min"), g("B_FP_noHb_excess", "c6_f0.20", "none", "max")))
hadd("T1 every correction max mean at c = 6", "<= 5", f3(max(st$mean[st$metric == "B_FP_noHb_excess" & st$scenario %in% C6 & st$method != "none"]), 1))
hadd("T1 SoupX auto c6_f0.20", "4.6 [0, 11]", sprintf("%.1f [%g, %g]", g("B_FP_noHb_excess", "c6_f0.20", "soupx_auto"), g("B_FP_noHb_excess", "c6_f0.20", "soupx_auto", "min"), g("B_FP_noHb_excess", "c6_f0.20", "soupx_auto", "max")))
hadd("T2 none f0.02 -> f0.20", "0.75 -> 0.51", sprintf("%.3f -> %.3f", g("C_recovery", "c6_f0.02", "none"), g("C_recovery", "c6_f0.20", "none")))
hadd("T2 SoupX auto f0.02 -> f0.20", "0.73 -> 0.58", sprintf("%.3f -> %.3f", g("C_recovery", "c6_f0.02", "soupx_auto"), g("C_recovery", "c6_f0.20", "soupx_auto")))
rngm <- function(mt, m, sc = C6) { v <- vapply(sc, function(s) g(mt, s, m), 0); sprintf("%.3f-%.3f", min(v), max(v)) }
hadd("T2 subtraction c = 6", "~0.46-0.50", rngm("C_recovery", "osca_subtract"))
hadd("T2 marker-guided c = 6", "~0.43-0.50", rngm("C_recovery", "soupx_hb"))
hadd("T2 DecontX c = 6 (f0)", "~0.46-0.52 (0.52 at f0)", paste0(rngm("C_recovery", "decontx"), " (f0 ", f3(g("C_recovery", "f0", "decontx")), ")"))
hadd("T2 OSCA filter / control at f0", "0.21 / 0.12", sprintf("%.3f / %.3f", g("C_recovery", "f0", "osca_filter"), g("C_recovery", "f0", "osca_control")))
hadd("T2 filters from f 0.05", "~0", sprintf("filter %s, control %s", rngm("C_recovery", "osca_filter", C6[-1]), rngm("C_recovery", "osca_control", C6[-1])))
fdpr <- function(mt) { v <- unlist(lapply(c("osca_subtract", "soupx_auto", "soupx_hb", "decontx"), function(m) vapply(c("f0", C6), function(s) g(mt, s, m), 0))); sprintf("%.4f-%.4f", min(v), max(v)) }
hadd("FDP 0.05 subtraction, SoupX x2, DecontX, f0 and c = 6", "0.022-0.039 (docs/decision_log.md, 2026-10-05: pooled over types and seeds)", paste0("pooled over seeds ", fdpr("FDP_pooled_seeds_05"), "; seed mean ", fdpr("FDP_pooled_05")))
hadd("FDP none max", "up to 0.75", f3(max(st$mean[st$metric == "FDP_pooled_05" & st$method == "none"])))
hadd("FDP OSCA filters c6_f0.10", "up to 0.16", sprintf("%.3f / %.3f", g("FDP_pooled_05", "c6_f0.10", "osca_filter"), g("FDP_pooled_05", "c6_f0.10", "osca_control")))
hadd("FDP OSCA filters c6_f0.20", "0.77-0.83", sprintf("seed mean %.3f / %.3f; pooled over seeds %.3f / %.3f", g("FDP_pooled_05", "c6_f0.20", "osca_filter"), g("FDP_pooled_05", "c6_f0.20", "osca_control"), g("FDP_pooled_seeds_05", "c6_f0.20", "osca_filter"), g("FDP_pooled_seeds_05", "c6_f0.20", "osca_control")))
hadd("Filters' planted losses c6_f0.20", "470-492", sprintf("%.1f / %.1f", g("filt_planted", "c6_f0.20", "osca_filter"), g("filt_planted", "c6_f0.20", "osca_control")))
hadd("Class C bias none", "+0.16 -> +0.99", sprintf("%.3f -> %.3f", g("C_lfc_bias", "c6_f0.02", "none"), g("C_lfc_bias", "c6_f0.20", "none")))
hadd("Class C bias SoupX auto", "+0.02 -> +0.10", rngm("C_lfc_bias", "soupx_auto"))
hadd("Class C bias DecontX", "up to +0.26", f3(max(vapply(C6, function(s) g("C_lfc_bias", s, "decontx"), 0))))
hadd("Class C bias marker-guided / subtraction", "-0.09 to -0.17", paste(rngm("C_lfc_bias", "soupx_hb"), "/", rngm("C_lfc_bias", "osca_subtract")))
hadd("Rho gap SoupX auto / DecontX all samples, c = 6", "within +-0.01 (no c stated; docs/decision_log.md, 2026-10-05 says c = 6)", paste(rngm("D0_err", "soupx_auto"), "/", rngm("D0_err", "decontx")))
hadd("Rho gap SoupX auto / DecontX all samples, c = 1", "within +-0.01 (no c stated)", paste(rngm("D0_err", "soupx_auto", C1), "/", rngm("D0_err", "decontx", C1), "- DIFFERS for DecontX"))
hadd("Rho gap marker-guided without pool 24, c = 6", "-0.010 to -0.021", rngm("D0_err_no_pool24", "soupx_hb"))
hadd("Robust: c1_f0.02 class B excess, largest changes (methods not named in the summary)", "4.6 -> 4.0 / 3.2 -> 4.0", sprintf("SoupX auto %.1f -> %.1f; marker-guided %.1f -> %.1f; subtraction %.1f -> %.1f",
     g("B_FP_noHb_excess", "c1_f0.02", "soupx_auto"), g("B_FP_noHb_excess", "c1_f0.02", "soupx_auto", stt = str_rob),
     g("B_FP_noHb_excess", "c1_f0.02", "soupx_hb"), g("B_FP_noHb_excess", "c1_f0.02", "soupx_hb", stt = str_rob),
     g("B_FP_noHb_excess", "c1_f0.02", "osca_subtract"), g("B_FP_noHb_excess", "c1_f0.02", "osca_subtract", stt = str_rob)))
hadd("Robust: DecontX c1_f0.10 class B excess", "5.0 -> 4.0", sprintf("%.1f -> %.1f", g("B_FP_noHb_excess", "c1_f0.10", "decontx"), g("B_FP_noHb_excess", "c1_f0.10", "decontx", stt = str_rob)))
hadd("Null runs with calls", "1 of 40", sprintf("%d of %d", sum(nr$n_calls > 0), nrow(nr)))
hadd("Recovery mean FDP", "0.033", "0.0329 (results/04_recovery/summary.txt)")
hadd("var_z chi-square p", "0.13", f3(vzt$p_upper[1], 4))
hadd("Count check rows / values above input", "No corrected value above input (docs/decision_log.md, 2026-10-05: 261 rows)", sprintf("%d rows; SoupX auto %d, DecontX %d values above input", nrow(cc), sum(cc$soupx_auto_values_above_input, na.rm = TRUE), sum(cc$decontx_values_above_input, na.rm = TRUE)))
hadd("Failures", "only the 5 default-range methods at c1_f0.10 in seeds 1, 2, 5", sprintf("%d rows: %s; seeds %s", nrow(gf), paste(unique(gf$method), collapse = ", "), paste(unique(gf$seed), collapse = ", ")))
add(mdtab(hc)); wcsv(hc, "appendix_handoff_check.csv")
src(GS, "; results/04_grid/summary/robust/stats.csv; the Phase 4 results summary (full grid). Read the 'pack' column against the 'handoff' column; differences are discussed in docs/decision_log.md, 2026-10-07.")

writeLines(md, file.path(OUT, "data_pack.md"))
cat("Wrote", file.path(OUT, "data_pack.md"), "(", length(md), "lines ) and", length(list.files(CSV)), "CSVs;", round(as.numeric(difftime(Sys.time(), t0, units = "secs"))), "s\nDone.\n")
