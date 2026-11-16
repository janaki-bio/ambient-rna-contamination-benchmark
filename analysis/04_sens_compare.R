# 04_sens_compare.R
# Phase 4, Step 4.6: compare a sensitivity set with the primary grid
# (docs/phase4_design.md section 11, "Sensitivity sets: headline statements
# and when they change", written 2026-10-06 before any sensitivity run).
# Light; CSV inputs only (per_seed.csv of analysis/04_grid_summary.R for the
# primary grid and for SET).
#
# SET=<name> (required). For each version (primary, robust):
#   1. paired per-seed differences, set - primary, for every method x
#      scenario in both: T1 class B excess without Hb (and with Hb), T2 class
#      C recovery, class A recovery, pooled FDP at FDR 0.05, class C fold-
#      change bias; mean [min, max] and n (descriptive);
#   2. the five headline statements S1-S5, judged at c = 6 on the set's
#      per-seed values (and on the primary's, for reference). Changed = the
#      ordering / direction reverses in the seed mean AND in >= 3 of the n
#      contributing seeds; ties count as reversals; n < 3 = not assessable.
#      Every check reports its per-seed reversal count.
#   3. SEEDS_SEPARATE (optional, e.g. "1,3" for no_pool24): T1 and T2 per
#      seed for those seeds, set vs primary (descriptive, not judged).
# Outputs: results/04_sens/<SET>/compare/<version>/diffs.csv,
# statements.csv, compare.txt.
# BASE=<set> (optional; added 2026-10-10, Step 4.6 addendum, model-change
# check): compare SET with another sensitivity set instead of the primary
# grid (e.g. SET=no_pool24 BASE=stage_group, same formula). Reads
# results/04_sens/<BASE>/summary/<version>/per_seed.csv and writes
# results/04_sens/<SET>/compare_vs_<BASE>/<version>/; "primary" in column
# names and text becomes <BASE>. Default BASE=primary: outputs unchanged.
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp -e SET=legacy \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.3 Rscript analysis/04_sens_compare.R

source("analysis/sim_helpers.R")
check_root()
options(width = 250)
SET <- Sys.getenv("SET")
if (!nzchar(SET)) stop("Set SET.")
BASE <- Sys.getenv("BASE", "primary")
if (BASE == SET) stop("BASE must differ from SET.")
base_lab <- if (BASE == "primary") "primary grid" else paste("set", BASE)
sep_seeds <- if (nzchar(Sys.getenv("SEEDS_SEPARATE"))) as.integer(strsplit(Sys.getenv("SEEDS_SEPARATE"), ",")[[1]]) else integer()
F6 <- c("c6_f0.02", "c6_f0.05", "c6_f0.10", "c6_f0.20")
CORR <- c("osca_filter", "osca_control", "osca_subtract", "soupx_auto", "soupx_hb", "decontx")
FILTERS <- c("osca_filter", "osca_control")
NONFILTER <- c("none", "osca_subtract", "soupx_auto", "soupx_hb", "decontx")
METRICS <- c("B_FP_noHb_excess", "B_FP_excess", "C_recovery", "A_recovery", "FDP_pooled_05", "C_lfc_bias")
pr <- function(x) capture.output(print(x, row.names = FALSE))
fmt <- function(v, d = 3) if (!length(v) || all(is.na(v))) "NA" else
  sprintf("%s [%s, %s]", formatC(mean(v, na.rm = TRUE), format = "f", digits = d),
          formatC(min(v, na.rm = TRUE), format = "f", digits = d), formatC(max(v, na.rm = TRUE), format = "f", digits = d))

# One check: per-seed reversal flags (named by seed; NA = seed not
# contributing) and the reversal of the seed means.
verdict <- function(stmt, check, f, rev_seed, rev_mean, detail) {
  rs <- rev_seed[!is.na(rev_seed)]
  n <- length(rs)
  data.frame(statement = stmt, check = check, scenario = f, n = n, seeds_reversed = sum(rs),
             reversed_seeds = paste(names(rs)[rs], collapse = ","), mean_reversed = rev_mean,
             verdict = if (n < 3) "not assessable" else if (isTRUE(rev_mean) && sum(rs) >= 3) "CHANGED" else "holds",
             detail = detail, stringsAsFactors = FALSE)
}

statements <- function(ps) {
  seeds <- sort(unique(ps$seed))
  # value per seed (named), NA where the method x scenario x seed is absent (failed)
  v <- function(m, sc, col) {
    out <- setNames(rep(NA_real_, length(seeds)), seeds)
    x <- ps[ps$method == m & ps$scenario == sc, ]
    out[as.character(x$seed)] <- x[[col]]
    out
  }
  mn <- function(x) mean(x, na.rm = TRUE)
  rows <- list()
  add <- function(r) rows[[length(rows) + 1]] <<- r
  # S1: None's class B excess (without Hb) rises with f.
  for (i in 1:3) {
    lo <- v("none", F6[i], "B_FP_noHb_excess"); hi <- v("none", F6[i + 1], "B_FP_noHb_excess")
    add(verdict("S1", "none rises", paste(F6[i], "->", F6[i + 1]), hi <= lo, mn(hi) <= mn(lo),
                sprintf("mean %.1f -> %.1f", mn(lo), mn(hi))))
  }
  # S2: each correction's excess <= 10% of None's (same f, seed) or <= 5 genes.
  for (f in F6) {
    nb <- v("none", f, "B_FP_noHb_excess")
    for (m in CORR) {
      x <- v(m, f, "B_FP_noHb_excess")
      add(verdict("S2", m, f, x > 0.1 * nb & x > 5, mn(x) > 0.1 * mn(nb) && mn(x) > 5,
                  sprintf("mean %.1f vs none %.1f (max per-seed ratio %.3f)", mn(x), mn(nb), max(x / nb, na.rm = TRUE))))
    }
  }
  # S3: each OSCA filter's class C recovery < the lowest non-filter method's.
  for (f in F6) {
    nf <- sapply(NONFILTER, function(m) v(m, f, "C_recovery"))
    nf <- matrix(nf, nrow = length(seeds), dimnames = list(seeds, NONFILTER))
    low_seed <- apply(nf, 1, function(r) if (all(is.na(r))) NA else min(r, na.rm = TRUE))
    low_mean <- min(colMeans(nf, na.rm = TRUE), na.rm = TRUE)
    for (m in FILTERS) {
      x <- v(m, f, "C_recovery")
      add(verdict("S3", m, f, x >= low_seed, mn(x) >= low_mean,
                  sprintf("mean %.3f vs lowest non-filter mean %.3f", mn(x), low_mean)))
    }
  }
  # S4a: SoupX auto keeps the most class C among corrections; S4b: more than None at f >= 0.10.
  for (f in F6) {
    a <- v("soupx_auto", f, "C_recovery")
    for (m in setdiff(CORR, "soupx_auto")) {
      x <- v(m, f, "C_recovery")
      add(verdict("S4a", m, f, x >= a, mn(x) >= mn(a), sprintf("mean %.3f vs SoupX auto %.3f", mn(x), mn(a))))
    }
  }
  for (f in c("c6_f0.10", "c6_f0.20")) {
    a <- v("soupx_auto", f, "C_recovery"); nn <- v("none", f, "C_recovery")
    add(verdict("S4b", "soupx_auto vs none", f, a <= nn, mn(a) <= mn(nn), sprintf("mean %.3f vs none %.3f", mn(a), mn(nn))))
  }
  # S5: subtraction and SoupX marker-guided over-correct class C fold change (bias < 0).
  for (f in F6) for (m in c("osca_subtract", "soupx_hb")) {
    x <- v(m, f, "C_lfc_bias")
    add(verdict("S5", m, f, x >= 0, mn(x) >= 0, sprintf("mean bias %.3f", mn(x))))
  }
  do.call(rbind, rows)
}

for (version in c("primary", "robust")) {
  p0 <- read.csv(file.path(if (BASE == "primary") "results/04_grid/summary" else file.path("results/04_sens", BASE, "summary"),
                           version, "per_seed.csv"), stringsAsFactors = FALSE)
  p1 <- read.csv(file.path("results/04_sens", SET, "summary", version, "per_seed.csv"), stringsAsFactors = FALSE)
  od <- file.path("results/04_sens", SET, if (BASE == "primary") "compare" else paste0("compare_vs_", BASE), version)
  dir.create(od, recursive = TRUE, showWarnings = FALSE)

  key <- c("seed", "scenario", "method")
  mg <- merge(p0[c(key, METRICS)], p1[c(key, METRICS)], by = key, suffixes = c(paste0("_", BASE), "_set"))
  diffs <- do.call(rbind, lapply(split(mg, mg[c("scenario", "method")], drop = TRUE), function(x) {
    o <- data.frame(scenario = x$scenario[1], method = x$method[1], n = nrow(x), seeds = paste(sort(x$seed), collapse = ","))
    for (mt in METRICS) {
      d <- x[[paste0(mt, "_set")]] - x[[paste0(mt, "_", BASE)]]
      o[[paste0(mt, "_", BASE)]] <- mean(x[[paste0(mt, "_", BASE)]], na.rm = TRUE)
      o[[paste0(mt, "_set")]] <- mean(x[[paste0(mt, "_set")]], na.rm = TRUE)
      o[[paste0(mt, "_diff_mean")]] <- mean(d, na.rm = TRUE)
      o[[paste0(mt, "_diff_min")]] <- suppressWarnings(min(d, na.rm = TRUE))
      o[[paste0(mt, "_diff_max")]] <- suppressWarnings(max(d, na.rm = TRUE))
    }
    o
  }))
  SC_ORD <- c("f0", "c1_f0.02", "c1_f0.05", "c1_f0.10", F6)
  M_ORD <- c("none", CORR)
  diffs <- diffs[order(match(diffs$scenario, SC_ORD), match(diffs$method, M_ORD)), ]
  save_atomic(diffs, file.path(od, "diffs.csv"), write.csv, row.names = FALSE)

  st_set <- statements(p1); st_pri <- statements(p0)
  st <- cbind(st_set, base_seeds_reversed = st_pri$seeds_reversed, base_verdict = st_pri$verdict)
  names(st)[names(st) == "base_seeds_reversed"] <- paste0(BASE, "_seeds_reversed")
  names(st)[names(st) == "base_verdict"] <- paste0(BASE, "_verdict")
  save_atomic(st, file.path(od, "statements.csv"), write.csv, row.names = FALSE)
  summ <- do.call(rbind, lapply(split(st, st$statement), function(x) data.frame(
    statement = x$statement[1], checks = nrow(x), changed = sum(x$verdict == "CHANGED"),
    not_assessable = sum(x$verdict == "not assessable"),
    max_seeds_reversed = max(x$seeds_reversed), mean_reversed_checks = sum(x$mean_reversed %in% TRUE),
    verdict = if (any(x$verdict == "CHANGED")) "CHANGED" else if (all(x$verdict == "not assessable")) "not assessable" else "holds")))
  near <- st[st$seeds_reversed > 0 | st$mean_reversed %in% TRUE, ]

  tab <- function(mt, d = 3) {
    x <- diffs[diffs$scenario %in% F6, ]
    w <- data.frame(method = M_ORD)
    for (f in F6) w[[f]] <- vapply(M_ORD, function(m) {
      r <- x[x$scenario == f & x$method == m, ]
      if (!nrow(r)) return("failed / absent")
      sprintf("%s -> %s (diff %s [%s, %s], n %d)", formatC(r[[paste0(mt, "_", BASE)]], format = "f", digits = d),
              formatC(r[[paste0(mt, "_set")]], format = "f", digits = d), formatC(r[[paste0(mt, "_diff_mean")]], format = "f", digits = d),
              formatC(r[[paste0(mt, "_diff_min")]], format = "f", digits = d), formatC(r[[paste0(mt, "_diff_max")]], format = "f", digits = d), r$n)
    }, "")
    w
  }
  txt <- c(sprintf("# Sensitivity set %s vs %s, %s version (%s UTC)", SET, base_lab, version, format(Sys.time(), tz = "UTC")),
           sprintf("Values: %s mean -> set mean (paired per-seed difference set - %s: mean [min, max], n seeds). Descriptive.", BASE, BASE), "",
           "## Headline statements (design section 11): CHANGED = reversal in the seed mean AND in >= 3 of n seeds",
           pr(summ), "",
           sprintf("## Checks with any per-seed reversal or a mean reversal (set; %s count for reference)", BASE),
           if (nrow(near)) pr(near[, c("statement", "check", "scenario", "n", "seeds_reversed", "reversed_seeds", "mean_reversed",
                                       "verdict", paste0(BASE, "_seeds_reversed"), "detail")]) else "  none", "",
           "## T1 class B FP excess over own f0, without Hb (c = 6)", pr(tab("B_FP_noHb_excess", 1)), "",
           "## T2 class C recovery (c = 6)", pr(tab("C_recovery")), "",
           "## Class A recovery (c = 6)", pr(tab("A_recovery")), "",
           "## Pooled FDP at FDR 0.05 (c = 6)", pr(tab("FDP_pooled_05")), "",
           "## Class C fold-change bias (c = 6)", pr(tab("C_lfc_bias")), "")
  if (length(sep_seeds)) {
    sp <- merge(p0[p0$seed %in% sep_seeds & p0$scenario %in% c("f0", F6), c(key, "B_FP_noHb_excess", "C_recovery")],
                p1[p1$seed %in% sep_seeds & p1$scenario %in% c("f0", F6), c(key, "B_FP_noHb_excess", "C_recovery")],
                by = key, suffixes = c(paste0("_", BASE), "_set"))
    sp <- sp[order(sp$seed, match(sp$scenario, SC_ORD), match(sp$method, M_ORD)), ]
    sp[[paste0("C_recovery_", BASE)]] <- round(sp[[paste0("C_recovery_", BASE)]], 3); sp$C_recovery_set <- round(sp$C_recovery_set, 3)
    save_atomic(sp, file.path(od, "seeds_separate.csv"), write.csv, row.names = FALSE)
    txt <- c(txt, sprintf("## Seeds %s shown separately%s (descriptive, not judged)", paste(sep_seeds, collapse = ", "),
                          if (BASE == "primary") "" else paste(", set vs", BASE)), pr(sp), "")
  }
  txt <- c(txt, "Done.")
  save_atomic(txt, file.path(od, "compare.txt"), writeLines)
  cat(txt[1:(grep("^## T1", txt)[1] - 1)], sep = "\n")
}
