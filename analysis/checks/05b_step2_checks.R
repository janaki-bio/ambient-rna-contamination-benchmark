# 05b_step2_checks.R
# Phase 5 step 2 (docs/phase5_design.md; docs/decision_log.md, 2026-10-23): checks of
# the development-input runs. Exits 1 on any failure (run_steps.sh stops).
# K = results/checks/05b_step2.
#   MODE=regress_atlas   04_methods_sample.R CLUSTERS=atlas rerun (seed 1,
#                        c6_f0.10, sample 37, under K/reg_atlas) vs the stored
#                        Phase 4 result: rds md5-identical; CSV identical
#                        except seconds / soupx_auto_same_as_previous.
#   MODE=regress_data    CLUSTERS=data rerun without the new options (K/reg_data)
#                        vs the stored 04b_datacl result: rds md5-identical;
#                        CSV identical except seconds / cluster_s /
#                        soupx_auto_same_as_previous.
#   MODE=regress_s2      CLUSTERS=data S2_OUT=1 RECORD_TOOL_FAILURES=1 rerun
#                        (K/reg_s2): every rds element except `s2` identical to
#                        the stored 04b_datacl rds; `s2` present, its clusters
#                        = the stored data clusters, sum(pb_none) = the unit's
#                        total cell counts, sum(pb_soupx_auto) <= sum(pb_none);
#                        CSV identical except timing columns.
#   MODE=signals_det     two 05_signals_sample.R runs of seed 1 f0 sample 29
#                        (K/det1, K/det2): rds identical except `timing`; CSV
#                        identical except the s_* timing columns and seconds.
#   MODE=signals_05a     K/det1 (seed 1 f0 sample 29) vs check 05a: the
#                        auto default / flat curves and the flat Hb and
#                        prototype-set curves equal results/checks/05a_s1_posterior/
#                        sample29_posterior.csv (as written, 15 significant
#                        digits: all.equal, tolerance 1e-12).
#   MODE=de_identity     for seeds 1-5, results/05_dev/mm_datacl/seed<k>/scores.csv
#                        vs results/04b_de/mm_truth (none, osca_subtract: all
#                        scenarios) and vs results/04b_de/datacl (soupx_auto,
#                        soupx_hb, decontx at f0, c6_f0.05, c6_f0.10; truth =
#                        anchor classes at w = 0.5): common columns identical.
#   MODE=sets_rerun      (2026-10-24) after the zero-set state / Hb-always fix:
#                        3 unaffected units rerun into K/rerun3 = stored except
#                        timing; the 10 rerun c6_f0.20 units vs their quarantined
#                        outputs: only the set fields change (Hb added).
#   MODE=summary         step-2 summary: completions, tool failures, check
#                        columns, timings (K/summary.txt, K/units.csv).

source("analysis/sim_helpers.R")
check_root()
options(width = 200)
mode <- Sys.getenv("MODE")
K <- "results/checks/05b_step2"
dir.create(K, recursive = TRUE, showWarnings = FALSE)
lines <- character(); fail <- FALSE
say <- function(ok, ...) { l <- paste0(if (ok) "PASS  " else "FAIL  ", ...); lines <<- c(lines, l); cat(l, "\n"); if (!ok) fail <<- TRUE }
note <- function(...) { l <- paste0(...); lines <<- c(lines, l); cat(l, "\n") }
md5 <- function(f) unname(tools::md5sum(f))
csv_same <- function(a, b, drop) {
  x <- read.csv(a, colClasses = "character"); y <- read.csv(b, colClasses = "character")
  identical(x[setdiff(names(x), drop)], y[setdiff(names(y), drop)])
}
unit <- "seed1/c6_f0.10/sample37"

if (mode == "regress_atlas") {
  say(md5(file.path("data/intermediate/04_methods", paste0(unit, ".rds"))) == md5(file.path(K, "reg_atlas/rds", paste0(unit, ".rds"))),
      "atlas rds md5-identical to stored Phase 4 (", unit, ")")
  say(csv_same(file.path("results/04_methods", paste0(unit, ".csv")), file.path(K, "reg_atlas/csv", paste0(unit, ".csv")),
               c("seconds", "soupx_auto_same_as_previous")), "atlas CSV identical except timing")
} else if (mode == "regress_data") {
  say(md5(file.path("data/intermediate/04b_datacl", paste0(unit, ".rds"))) == md5(file.path(K, "reg_data/rds", paste0(unit, ".rds"))),
      "data-cluster rds md5-identical to stored 04b_datacl (", unit, ")")
  say(csv_same(file.path("results/04b_datacl", paste0(unit, ".csv")), file.path(K, "reg_data/csv", paste0(unit, ".csv")),
               c("seconds", "cluster_s", "soupx_auto_same_as_previous")), "data-cluster CSV identical except timing")
} else if (mode == "regress_s2") {
  ref <- readRDS(file.path("data/intermediate/04b_datacl", paste0(unit, ".rds")))
  new <- readRDS(file.path(K, "reg_s2/rds", paste0(unit, ".rds")))
  say(identical(new[setdiff(names(new), "s2")], ref), "S2_OUT rds: all elements except s2 identical to stored")
  say(!is.null(new$s2), "S2_OUT rds: s2 present")
  if (!is.null(new$s2)) {
    suppressPackageStartupMessages(library(Matrix))   # sum() on the sparse pseudo-bulks
    d <- load_sim_sample(1, "c6_f0.10", 37)
    say(isTRUE(all.equal(sum(new$s2$pb_none), sum(d$cells))), "s2 pb_none sums to the unit's cell counts")
    say(sum(new$s2$pb_soupx_auto) <= sum(new$s2$pb_none), "s2 corrected total <= raw total")
    say(identical(sort(unique(ref$clusters$labels)), new$s2$clusters), "s2 clusters = the stored data clusters")
  }
  say(csv_same(file.path("results/04b_datacl", paste0(unit, ".csv")), file.path(K, "reg_s2/csv", paste0(unit, ".csv")),
               c("seconds", "cluster_s", "soupx_auto_same_as_previous")), "S2_OUT CSV identical except timing")
} else if (mode == "signals_det") {
  f <- "seed1/f0/sample29"
  a <- readRDS(file.path(K, "det1/rds", paste0(f, ".rds"))); b <- readRDS(file.path(K, "det2/rds", paste0(f, ".rds")))
  say(identical(a[setdiff(names(a), "timing")], b[setdiff(names(b), "timing")]), "signals rds identical except timing (", f, ")")
  x <- read.csv(file.path(K, "det1/csv", paste0(f, ".csv")), colClasses = "character")
  y <- read.csv(file.path(K, "det2/csv", paste0(f, ".csv")), colClasses = "character")
  keep <- names(x)[!grepl("^s_|^seconds$", names(x))]
  say(identical(x[keep], y[keep]), "signals CSV identical except timing")
} else if (mode == "signals_05a") {
  a <- readRDS(file.path(K, "det1/rds/seed1/f0/sample29.rds"))
  ref <- read.csv("results/checks/05a_s1_posterior/sample29_posterior.csv")
  cv <- a$s1$curves
  say(isTRUE(all.equal(cv$auto_default, ref$auto_default, tolerance = 1e-12)), "auto default-prior curve = 05a")
  say(isTRUE(all.equal(cv$auto_flat, ref$auto_flat, tolerance = 1e-12)), "auto flat-prior curve = 05a")
  say(isTRUE(all.equal(cv$flat_Hb, ref$flat_Hb, tolerance = 1e-12)), "Hb flat curve = 05a")
  ref_sets <- grep("^flat_D[0-9]_cl", names(ref), value = TRUE)
  say(identical(sub("^flat_D[0-9]_", "", ref_sets), a$s1$prototype), "prototype sets = 05a (", paste(a$s1$prototype, collapse = ", "), ")")
  for (r in ref_sets) {
    nm <- paste0("flat_", sub("^flat_D[0-9]_", "", r))
    say(isTRUE(all.equal(cv[[nm]], ref[[r]], tolerance = 1e-12)), nm, " curve = 05a ", r)
  }
} else if (mode == "de_identity") {
  cmp <- function(new, ref, methods, scen, label) {
    x <- new[new$method %in% methods & new$scenario %in% scen, ]
    y <- ref[ref$method %in% methods & ref$scenario %in% scen, ]
    keys <- intersect(c("scenario", "method", "celltype"), names(x))
    common <- intersect(names(x), names(y))
    x <- x[do.call(order, unname(x[keys])), common]; y <- y[do.call(order, unname(y[keys])), common]
    rownames(x) <- rownames(y) <- NULL
    say(nrow(x) > 0 && identical(x, y), label, ": ", nrow(x), " rows, ", length(common), " common columns identical")
  }
  for (k in 1:5) {
    new <- read.csv(sprintf("results/05_dev/mm_datacl/seed%d/scores.csv", k), colClasses = "character")
    mt <- read.csv(sprintf("results/04b_de/mm_truth/seed%d/scores.csv", k), colClasses = "character")
    dc <- read.csv(sprintf("results/04b_de/datacl/seed%d/scores.csv", k), colClasses = "character")
    cmp(new, mt, c("none", "osca_subtract"), unique(new$scenario), sprintf("seed %d none / osca_subtract vs mm_truth", k))
    cmp(new, dc, c("soupx_auto", "soupx_hb", "decontx"), c("f0", "c6_f0.05", "c6_f0.10"),
        sprintf("seed %d data-cluster tools at f0 / c6_f0.05 / c6_f0.10 vs 4b datacl", k))
  }
} else if (mode == "sets_rerun") {
  # 2026-10-24: s1_candidate_sets() returns zero sets (state) when no marker
  # qualifies, and the Hb set is always tabled. 3 unaffected units rerun into
  # K/rerun3 must equal the stored outputs except timing; the 10 rerun units
  # are compared with their quarantined outputs (Q): only the set fields may
  # change.
  csv_t <- function(a, b, extra = character()) {
    x <- read.csv(a, colClasses = "character"); y <- read.csv(b, colClasses = "character")
    keep <- setdiff(names(x)[!grepl("^s_|^seconds$", names(x))], extra)
    identical(names(x), names(y)) && identical(x[keep], y[keep])
  }
  sig <- function(root, u, ext) file.path(root, paste0(u, ext))
  for (u in c("seed1/c6_f0.20/sample17", "seed1/eq_c6_f0.05/sample16", "seed1/mm_w1.00_c6_f0.10/sample34")) {
    a <- readRDS(sig("data/intermediate/05_dev/signals", u, ".rds")); b <- readRDS(sig(file.path(K, "rerun3/rds"), u, ".rds"))
    say(identical(a[setdiff(names(a), "timing")], b[setdiff(names(b), "timing")]), "unaffected ", u, ": rds identical except timing")
    say(csv_t(sig("results/05_dev/signals", u, ".csv"), sig(file.path(K, "rerun3/csv"), u, ".csv")), "unaffected ", u, ": CSV identical except timing")
  }
  Q <- "data/intermediate/05_dev/quarantine/2026-10-24_sets_error"
  units <- c("seed1/c6_f0.20/sample28", "seed2/c6_f0.20/sample28", "seed2/c6_f0.20/sample29", "seed2/c6_f0.20/sample35",
             "seed2/c6_f0.20/sample36", "seed3/c6_f0.20/sample36", "seed3/c6_f0.20/sample37", "seed4/c6_f0.20/sample36",
             "seed5/c6_f0.20/sample28", "seed5/c6_f0.20/sample36")
  set_el <- c("candidate_sets", "prototype", "markers", "sets_error", "set_table", "set_ref", "curves", "features", "sets_state")
  for (u in units) {
    a <- readRDS(sig(file.path(Q, "rds"), u, ".rds")); b <- readRDS(sig("data/intermediate/05_dev/signals", u, ".rds"))
    top <- setdiff(names(a), c("timing", "s1"))
    say(identical(names(a), names(b)) && identical(a[top], b[top]), u, ": rds identical outside s1 and timing (clusters, S2, S3-S5)")
    keep <- setdiff(names(a$s1), set_el)
    say(identical(a$s1[keep], b$s1[keep]), u, ": S1 automatic parts identical (", paste(keep, collapse = ", "), ")")
    say(nzchar(a$s1$sets_error) && identical(b$s1$sets_state, "no data-derived set qualifies") && length(b$s1$candidate_sets) == 0 &&
        is.null(b$s1$sets_error), u, ": old sets_error -> state 'no data-derived set qualifies', 0 sets, no sets_error")
    hbt <- if (is.null(b$s1$set_table)) 0L else sum(b$s1$set_table$set == "Hb")
    say(identical(b$s1$set_ref$set, "Hb"), u, ": set_ref = Hb only (cells_passing ", b$s1$set_ref$cells_passing,
        ", calc_rho ", signif(b$s1$set_ref$calc_rho, 4), ", clusters ", hbt, ")")
    add <- setdiff(names(b$s1$curves), names(a$s1$curves))
    say(identical(b$s1$curves[names(a$s1$curves)], a$s1$curves) && identical(add, if (hbt > 0) "flat_Hb" else character(0)),
        u, ": old curves identical; added: ", if (length(add)) paste(add, collapse = ", ") else "none")
    fa <- a$s1$features; fb <- b$s1$features[seq_len(nrow(fa)), ]; rownames(fa) <- rownames(fb) <- NULL
    say(identical(fa, fb) && identical(b$s1$features$signal[-seq_len(nrow(a$s1$features))], if (hbt > 0) "Hb" else character(0)),
        u, ": old feature rows identical; Hb row added iff Hb curve")
    x <- read.csv(sig(file.path(Q, "csv"), u, ".csv"), colClasses = "character"); y <- read.csv(sig("results/05_dev/signals", u, ".csv"), colClasses = "character")
    say(csv_t(sig(file.path(Q, "csv"), u, ".csv"), sig("results/05_dev/signals", u, ".csv"), "sets_error") && y$sets_error %in% c("", NA) &&
        y$n_candidate_sets == "0", u, ": CSV identical except timing and sets_error (now empty); n_candidate_sets 0")
  }
} else if (mode == "summary") {
  rd <- function(root) {
    f <- list.files(root, pattern = "^sample[0-9]+\\.csv$", recursive = TRUE, full.names = TRUE)
    if (!length(f)) return(NULL)
    x <- lapply(f, function(x) read.csv(x, stringsAsFactors = FALSE))
    cols <- unique(unlist(lapply(x, names)))
    # Only timing columns (s_*) may be absent: a unit that fails a tool before a timed part never writes that part's time
    for (i in seq_along(x)) { m <- setdiff(cols, names(x[[i]]))
      if (any(!grepl("^s_", m))) stop("rd: column mismatch in ", f[i], ": ", paste(m, collapse = ", "))
      x[[i]][m] <- NA; x[[i]] <- x[[i]][cols] }
    do.call(rbind, x)
  }
  sg <- rd("results/05_dev/signals")
  mmf <- list.files("results/04b_datacl", pattern = "^sample[0-9]+\\.csv$", recursive = TRUE, full.names = TRUE)
  mmf <- mmf[grepl("/mm_w", mmf)]
  mm <- do.call(rbind, lapply(mmf, function(x) read.csv(x, stringsAsFactors = FALSE)))
  write.csv(sg, file.path(K, "units.csv"), row.names = FALSE)
  note("# Phase 5 step 2 summary (", format(Sys.time(), tz = "UTC"), " UTC)")
  note(""); note("## 2a: data-cluster methods on the mm units (expected 168)")
  note("units: ", nrow(mm))
  for (m in c("soupx_ok", "soupx_hb_ok", "decontx_ok")) note(sprintf("  %s FALSE: %d", m, sum(!mm[[m]])))
  fl <- mm[!mm$soupx_ok | !mm$soupx_hb_ok | !mm$decontx_ok, c("seed", "scenario", "sample", "soupx_error", "soupx_hb_error", "decontx_error")]
  if (nrow(fl)) note(capture.output(print(fl, row.names = FALSE)))
  s2_missing <- 0
  for (x in mmf) { r <- readRDS(sub("\\.csv$", ".rds", sub("^results/04b_datacl", "data/intermediate/04b_datacl", x)))
    if (!("s2" %in% names(r))) s2_missing <- s2_missing + 1 }
  say(nrow(mm) == 168, "2a: 168 / 168 mm units")
  say(s2_missing == 0, "2a: every mm rds carries s2 (NULL only where SoupX automatic failed)")
  note(sprintf("  seconds: median %.0f, max %.0f, total %.1f h", median(mm$seconds), max(mm$seconds), sum(mm$seconds) / 3600))
  # Descriptive only (no PASS / FAIL): SoupX marker-guided failures with data
  # clusters (this step) next to the 4b atlas-cluster runs of the same units.
  af <- list.files("results/04_methods", pattern = "^sample[0-9]+\\.csv$", recursive = TRUE, full.names = TRUE)
  af <- af[grepl("^results/04_methods/seed[1-5]/mm_w", af)]
  at <- do.call(rbind, lapply(af, function(x) read.csv(x, stringsAsFactors = FALSE)))
  hb <- merge(at[c("seed", "scenario", "sample", "soupx_hb_ok", "soupx_hb_rho", "soupx_hb_error")],
              mm[c("seed", "scenario", "sample", "soupx_hb_ok", "soupx_hb_rho", "soupx_hb_error")],
              by = c("seed", "scenario", "sample"), suffixes = c("_atlas", "_data"))
  note(""); note("## 2a: SoupX marker-guided (soupx_hb) failures, atlas clusters (4b) vs data clusters (this step); descriptive")
  note("units matched: ", nrow(hb), " (atlas ", nrow(at), ", data ", nrow(mm), ")")
  note("Failures per scenario x seed (atlas / data):")
  for (sc in sort(unique(hb$scenario))) {
    h <- hb[hb$scenario == sc, ]
    note(sprintf("  %-18s %s", sc, paste(sapply(1:5, function(k) sprintf("s%d %d / %d", k,
      sum(!h$soupx_hb_ok_atlas[h$seed == k]), sum(!h$soupx_hb_ok_data[h$seed == k]))), collapse = "; ")))
  }
  hf <- hb[!hb$soupx_hb_ok_atlas | !hb$soupx_hb_ok_data, ]
  hf <- hf[order(hf$scenario, hf$seed, hf$sample), ]
  note("Units failing with either cluster set (rho shown where the tool succeeded):")
  for (i in seq_len(nrow(hf))) with(hf[i, ], {
    note(sprintf("  %s seed %d sample %d", scenario, seed, sample))
    note(sprintf("    atlas: %s", if (soupx_hb_ok_atlas) sprintf("ok, rho %.4f", soupx_hb_rho_atlas) else paste("FAILED:", soupx_hb_error_atlas)))
    note(sprintf("    data:  %s", if (soupx_hb_ok_data) sprintf("ok, rho %.4f", soupx_hb_rho_data) else paste("FAILED:", soupx_hb_error_data)))
  })
  note(""); note("## 2a: SoupX marker-guided rho, data clusters, mm_w1.00_c6_f0.10 vs anchor (same seed / sample in c6_f0.10); descriptive")
  w1 <- mm[mm$scenario == "mm_w1.00_c6_f0.10", c("seed", "sample", "soupx_hb_ok", "soupx_hb_rho")]
  w1$anchor_rho <- vapply(seq_len(nrow(w1)), function(i)
    read.csv(sprintf("results/04b_datacl/seed%d/c6_f0.10/sample%d.csv", w1$seed[i], w1$sample[i]))$soupx_hb_rho, 0)
  w1$rho_minus_anchor <- w1$soupx_hb_rho - w1$anchor_rho
  w1 <- w1[order(w1$seed, w1$sample), ]
  note(capture.output(print(w1, row.names = FALSE, digits = 4)))
  r1 <- w1[w1$soupx_hb_ok, ]
  note(sprintf("ran %d / %d; above the anchor %d / %d; rho - anchor min / median / max %+.3f / %+.3f / %+.3f",
               nrow(r1), nrow(w1), sum(r1$rho_minus_anchor > 0), nrow(r1), min(r1$rho_minus_anchor),
               median(r1$rho_minus_anchor), max(r1$rho_minus_anchor)))
  note(""); note("## 2b: signal units (expected 474: primary 251, eq 55, mm 168)")
  sg$set <- ifelse(grepl("^mm_", sg$scenario), "mm", ifelse(grepl("^eq_", sg$scenario), "eq", "primary"))
  note(capture.output(print(table(sg$set))))
  say(nrow(sg) == 474 && all(table(sg$set)[c("primary", "eq", "mm")] == c(251, 55, 168)), "2b: 474 / 474 units")
  say(all(sg$default_curve_identical[sg$s1_ok]), "S1 exact check: default-prior curve identical on every unit with S1")
  say(all(sg$stored_rho_match[!is.na(sg$stored_rho_match)]), "S1: rho = stored data-cluster rho wherever stored (",
      sum(!is.na(sg$stored_rho_match)), " units)")
  say(all(sg$s2_regression[!is.na(sg$s2_regression)]), "S2: SoupX automatic re-run = stored data-cluster result wherever stored (",
      sum(!is.na(sg$s2_regression)), " units)")
  note("S1 tool failures: ", sum(!sg$s1_ok)); if (any(!sg$s1_ok)) note(capture.output(print(sg[!sg$s1_ok, c("seed", "scenario", "sample", "s1_error")], row.names = FALSE)))
  note("Marker-set errors: ", sum(!is.na(sg$sets_error) & nzchar(sg$sets_error)))
  # S1 Hb set and data-derived set state, from the RDS (s1$set_ref, s1$sets_state)
  hbs <- do.call(rbind, lapply(seq_len(nrow(sg)), function(i) {
    r <- readRDS(file.path("data/intermediate/05_dev/signals", sprintf("seed%d", sg$seed[i]), sg$scenario[i], sprintf("sample%d.rds", sg$sample[i])))$s1
    h <- if (is.null(r$set_ref)) NULL else r$set_ref[r$set_ref$set == "Hb", ]
    data.frame(hb_ref = !is.null(h) && nrow(h) == 1, hb_cells_passing = if (!is.null(h) && nrow(h) == 1) h$cells_passing else NA,
               sets_state = if (is.null(r$sets_state)) "" else r$sets_state)
  }))
  sg <- cbind(sg, hbs)
  say(all(sg$hb_ref[sg$soup_ok]), "S1: Hb set tabled on every unit with a soup profile (", sum(sg$soup_ok), " units)")
  ss <- sg[nzchar(sg$sets_state), ]
  note("Data-derived sets, state 'no data-derived set qualifies': ", nrow(ss), " units")
  if (nrow(ss)) note(capture.output(print(table(scenario = ss$scenario, seed = ss$seed))))
  z <- sg[!is.na(sg$hb_cells_passing) & sg$hb_cells_passing == 0, ]
  note("S1 Hb set, 0 usable cells (s1$set_ref cells_passing 0; descriptive): ", nrow(z), " units; per scenario x seed:")
  if (nrow(z)) {
    note(capture.output(print(table(scenario = z$scenario, seed = factor(z$seed, levels = 1:5)))))
    note("  units: ", paste(sprintf("seed %d %s sample %d", z$seed, z$scenario, z$sample), collapse = "; "))
  }
  note("S1 Hb cells_passing on the other units with a soup profile: min ", min(sg$hb_cells_passing[sg$soup_ok & sg$hb_cells_passing > 0], na.rm = TRUE),
       ", median ", median(sg$hb_cells_passing[sg$soup_ok & sg$hb_cells_passing > 0], na.rm = TRUE),
       "; NA (estimateNonExpressingCells error) ", sum(sg$soup_ok & is.na(sg$hb_cells_passing)))
  note("S2 requested: ", sum(sg$s2_requested), "; S2 tool failures: ", sum(sg$s2_requested & !sg$s2_ok))
  if (any(sg$s2_requested & !sg$s2_ok)) note(capture.output(print(sg[sg$s2_requested & !sg$s2_ok, c("seed", "scenario", "sample", "s2_error")], row.names = FALSE)))
  note("Flat-prior in-range argmax minus SoupX rho (recorded, not required): ",
       paste(names(table(round(sg$flat_minus_soupx, 3))), table(round(sg$flat_minus_soupx, 3)), sep = ": ", collapse = "; "))
  fo <- sg[!is.na(sg$flat_minus_soupx) & round(abs(sg$flat_minus_soupx), 6) > 0.003, c("seed", "scenario", "sample", "rhoEst", "flat_inrange_argmax", "flat_minus_soupx")]
  note("Flat-prior minus SoupX beyond 04zl's 0.003 (recorded, not required): ", nrow(fo), " units")
  if (nrow(fo)) note(capture.output(print(fo[order(-abs(fo$flat_minus_soupx)), ], row.names = FALSE)))
  for (i in which(round(abs(fo$flat_minus_soupx), 6) > 0.01))
    note(sprintf("FLAG (descriptive): seed %d %s sample %d: flat-prior in-range argmax %.3f vs SoupX rho %.3f (difference %+.3f)",
                 fo$seed[i], fo$scenario[i], fo$sample[i], fo$flat_inrange_argmax[i], fo$rhoEst[i], fo$flat_minus_soupx[i]))
  note("Cluster source: ", paste(names(table(sg$cluster_source)), table(sg$cluster_source), sep = " ", collapse = "; "))
  note("Peak window found: ", sum(!is.na(sg$peak_mode)), " / ", nrow(sg))
  tt <- aggregate(cbind(seconds, s_load_soup, s_clusters, s_s1_auto, s_s1_sets, s_s2) ~ set + s2_requested, sg, median)
  note("Median seconds per part:"); note(capture.output(print(tt, row.names = FALSE)))
  note(sprintf("Total signal seconds: %.1f h", sum(sg$seconds) / 3600))
} else stop("Unknown MODE")
writeLines(lines, file.path(K, paste0(mode, ".txt")))
if (fail) { cat("CHECK FAILED\n"); quit(status = 1) }
cat("Done.\n")
