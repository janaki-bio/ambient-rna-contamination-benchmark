# 05c_tables.R
# Phase 5 step 3, checkpoint 3a (docs/phase5_design.md; docs/decision_log.md,
# 2026-10-24, rules and definitions logged before this script ran): the
# development feature tables. No score, no performance number, no
# separation plot. Development data only (seeds 1-5); Tal1 is not read.
#
# Inputs: step-2 signal units (results/05_dev/signals CSV,
#   data/intermediate/05_dev/signals RDS), the mm S2 output
#   (data/intermediate/04b_datacl RDS s2), data-cluster method CSVs
#   (results/04b_datacl), unit cell depths (results/05_dev/depth, from
#   05c_unit_depth.R), DE scores (results/04b_de/datacl, results/04_methods,
#   results/05_dev/mm_datacl), shared.rds, plans, and the 05a exposures
#   (results/checks/05a_test_set/exposure.csv) as a check.
# Outputs (results/05_dev/3a/): sample_units.csv, comparison_units.csv,
#   comparison_samples.csv (link table), counts_sample.csv,
#   counts_physical.csv, counts_comparison.csv, missingness.csv (one row per
#   NA cell: unit, column, reason), missingness_summary.csv, summary.txt.
# Stops (exit 1) on a failed check or an NA that no state explains.
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/05c_tables.R

source("analysis/sim_helpers.R")
check_root()
suppressPackageStartupMessages(library(Matrix))
options(width = 200, stringsAsFactors = FALSE)
SEEDS <- 1:5
od <- "results/05_dev/3a"
dir.create(od, recursive = TRUE, showWarnings = FALSE)
lines <- character(); fail <- FALSE
say <- function(ok, ...) { l <- paste0(if (ok) "PASS  " else "FAIL  ", ...); lines <<- c(lines, l); cat(l, "\n"); if (!ok) fail <<- TRUE }
note <- function(...) { l <- paste0(...); lines <<- c(lines, l); cat(l, sep = "\n") }
show <- function(x) note(capture.output(print(x, row.names = FALSE)))
jsd <- function(p, q) { m <- (p + q) / 2; kl <- function(a, b) { i <- a > 0; sum(a[i] * log2(a[i] / b[i])) }; 0.5 * kl(p, m) + 0.5 * kl(q, m) }
rz <- function(x, pool) { m <- stats::median(pool, na.rm = TRUE); s <- stats::mad(pool, na.rm = TRUE); (x - m) / s }
uid <- function(seed, scenario, sample) sprintf("seed%d/%s/sample%d", seed, scenario, sample)

# ---- Units and truth -----------------------------------------------------------
f <- list.files("results/05_dev/signals", pattern = "^sample[0-9]+\\.csv$", recursive = TRUE, full.names = TRUE)
x <- lapply(f, function(z) read.csv(z))
cols <- unique(unlist(lapply(x, names)))
for (i in seq_along(x)) { m <- setdiff(cols, names(x[[i]]))
  if (any(!grepl("^s_", m))) stop("signal CSV column mismatch in ", f[i], ": ", paste(m, collapse = ", "))
  x[[i]][m] <- NA; x[[i]] <- x[[i]][cols] }
sg <- do.call(rbind, x)
sg <- sg[order(sg$seed, match(sg$scenario, SIM$scenarios$name), sg$sample), ]
sg$unit <- uid(sg$seed, sg$scenario, sg$sample)
say(nrow(sg) == 474 && !anyDuplicated(sg$unit), "474 unique signal units")
i_sc <- match(sg$scenario, SIM$scenarios$name)
sh <- readRDS(shared_file())
sg$set <- ifelse(sg$scenario == "f0", "f0", SIM$scenarios$family[i_sc])
sg$f <- SIM$scenarios$f[i_sc]; sg$w_cell <- SIM$scenarios$w_cell[i_sc]
sg$pool <- sh$meta$pool[match(sg$sample, sh$meta$sample)]

sn <- function(s) { sp <- sh$soup_peak[[as.character(s)]]; sp / sum(sp) }
q_j <- function(s, w = SIM$w) (1 - w) * sn(s) + w * sh$e
tau <- setNames(vapply(SIM$samples, function(s) jsd(q_j(s, 0.25), q_j(s)), 0), SIM$samples)
sg$exposure_jsd <- ifelse(sg$set == "mm", mapply(function(s, w) if (is.na(w)) NA_real_ else jsd(q_j(s, w), q_j(s)), sg$sample, sg$w_cell), 0)
sg$tau_j <- tau[as.character(sg$sample)]
sg$label <- ifelse(sg$exposure_jsd == 0, "negative", ifelse(sg$exposure_jsd >= sg$tau_j, "positive", "excluded"))
sg$neg_type <- ifelse(sg$label != "negative", NA, ifelse(sg$set == "f0", "f0", "contaminated_matched"))
ex <- read.csv("results/checks/05a_test_set/exposure.csv")
ex <- ex[ex$family == "4b_mismatch", ]
mm <- sg$set == "mm"
e5 <- ex$jsd[match(paste(sg$sample[mm], sg$w_cell[mm]), paste(ex$sample, ex$level))]
say(isTRUE(all.equal(sg$exposure_jsd[mm], e5, tolerance = 1e-12)), "mm exposures = 05a exposure.csv (", sum(mm), " units)")
say(isTRUE(all.equal(unname(tau), ex$tau[match(SIM$samples, ex$sample)], tolerance = 1e-12)), "tau_j = 05a")
say(all(sg$label[sg$set == "mm" & sg$w_cell == 0.25] == "positive"), "mm_w0.25 units at tau_j are positive (same function)")

# ---- Depth (S4 implied rho) ------------------------------------------------------
dep <- do.call(rbind, lapply(SEEDS, function(k) read.csv(sprintf("results/05_dev/depth/seed%d.csv", k))))
dep$unit <- uid(dep$seed, dep$scenario, dep$sample)
say(setequal(dep$unit, sg$unit) && !anyDuplicated(dep$unit), "depth: one row per signal unit")
sg <- cbind(sg, dep[match(sg$unit, dep$unit), c("n_cells", "lib_total", "lib_median", "lib_mean")])

# ---- Data-cluster method CSVs (S4, baseline) -------------------------------------
mc <- lapply(seq_len(nrow(sg)), function(i) {
  p <- file.path("results/04b_datacl", sprintf("seed%d", sg$seed[i]), sg$scenario[i], sprintf("sample%d.csv", sg$sample[i]))
  if (file.exists(p)) read.csv(p) else NULL })
has_mc <- !vapply(mc, is.null, NA)
say(all(has_mc), "data-cluster method CSV for every unit (eq added 2026-10-24, uniform availability)")

# ---- Per-unit S1 / S2 from the RDS ---------------------------------------------
hb_genes <- sh$genes$ensembl[grepl("^Hb[ab]-", sh$genes$symbol)]
SET_LAB <- c("auto", "hb", "p1", "p2", "p3")
s1_cols <- c("peak", "npeaks", "peak2_ratio", "mass_lt_0.01")
prof_soupx <- prof_peak <- vector("list", nrow(sg)); names(prof_soupx) <- names(prof_peak) <- sg$unit
tot_soupx <- rep(NA_real_, nrow(sg))
feat <- vector("list", nrow(sg))
for (i in seq_len(nrow(sg))) {
  r <- readRDS(file.path("data/intermediate/05_dev/signals", sprintf("seed%d", sg$seed[i]), sg$scenario[i], sprintf("sample%d.rds", sg$sample[i])))
  s1 <- r$s1; o <- list()
  fe <- s1$features; ref <- s1$set_ref
  o$s1_state <- if (isTRUE(s1$ok)) "ok" else "soup_undefined"
  o$s1_rhoEst <- if (isTRUE(s1$ok)) s1$rhoEst else NA
  pf <- function(sig) { z <- fe[fe$signal == sig, ]
    c(peak = z$global_max_rho, npeaks = z$n_local_peaks, peak2_ratio = if (z$n_local_peaks == 1) 0 else z$peak2_over_peak1,
      mass_lt_0.01 = z$mass_below_0.01) }
  proto <- if (is.null(s1$prototype)) character(0) else s1$prototype
  for (lab in SET_LAB) {
    nm <- switch(lab, auto = "auto_flat", hb = "Hb", p1 = proto[1], p2 = proto[2], p3 = proto[3])
    st <- if (!isTRUE(s1$ok)) "not_computed" else if (lab == "auto") "ok" else if (is.na(nm)) {
      if (!is.null(s1$sets_state)) "none_qualify" else "no_set" } else {
      rr <- ref[ref$set == nm, ]
      if (!nrow(rr)) "no_genes" else if (is.na(rr$cells_passing)) "est_error" else if (rr$cells_passing == 0) "zero_cells" else "ok" }
    v <- if (st == "ok") pf(nm) else setNames(rep(NA_real_, 4), s1_cols)
    for (k in s1_cols) o[[sprintf("s1_%s_%s", lab, k)]] <- unname(v[k])
    if (lab != "auto") o[[sprintf("s1_%s_cells", lab)]] <- if (st %in% c("ok", "zero_cells")) ref$cells_passing[ref$set == nm] else NA
    o[[sprintf("s1_%s_state", lab)]] <- st
  }
  cs <- grep("^cl", fe$signal, value = TRUE)
  o$s1_n_candidate_sets <- if (isTRUE(s1$ok)) length(s1$candidate_sets) else NA
  o$s1_sets_n_posterior <- if (isTRUE(s1$ok)) length(cs) else NA
  pk <- fe$global_max_rho[fe$signal %in% cs]
  o$s1_sets_state <- if (!isTRUE(s1$ok)) "not_computed" else if (!is.null(s1$sets_state)) "none_qualify" else if (!length(pk)) "no_posterior" else "ok"
  o$s1_sets_peak_min <- if (length(pk)) min(pk) else NA; o$s1_sets_peak_median <- if (length(pk)) stats::median(pk) else NA
  o$s1_sets_peak_max <- if (length(pk)) max(pk) else NA
  ppk <- c(o$s1_p1_peak, o$s1_p2_peak, o$s1_p3_peak); ppk <- ppk[!is.na(ppk)]
  o$s1_proto_state <- if (length(ppk)) "ok" else o$s1_p1_state
  o$s1_hb_minus_auto <- o$s1_hb_peak - o$s1_auto_peak
  o$s1_protomed_minus_auto <- if (length(ppk)) stats::median(ppk) - o$s1_auto_peak else NA
  allpk <- c(o$s1_auto_peak, o$s1_hb_peak, ppk); allpk <- allpk[!is.na(allpk)]
  o$s1_spread <- if (length(allpk)) max(allpk) - min(allpk) else NA

  # S2
  s2 <- if (sg$set[i] == "mm") readRDS(file.path("data/intermediate/04b_datacl", sprintf("seed%d", sg$seed[i]), sg$scenario[i],
                                                 sprintf("sample%d.rds", sg$sample[i])))$s2 else r$s2
  sp <- r$s3$soupx_profile
  o$s2_state <- if (is.null(s2)) "tool_failure" else "ok"
  o$s2_removed_frac <- if (is.null(s2)) NA else 1 - sum(s2$pb_soupx_auto) / sum(s2$pb_none)
  if (!is.null(s2)) {
    if (length(sp) != nrow(s2$pb_none)) stop("S2 / S3 gene count mismatch: ", sg$unit[i])
    if (abs(sum(s2$pb_none) - sg$lib_total[i]) > 0.5) stop("S2 raw total != cell library total: ", sg$unit[i])
  }
  resid <- function(sets) {
    if (is.null(s2)) return(list(state = "not_computed"))
    tb <- s1$set_table; L <- O <- E <- 0; lg <- numeric(0)
    for (nm in sets) {
      g <- if (nm == "Hb") intersect(hb_genes, rownames(s2$pb_none)) else intersect(s1$candidate_sets[[nm]], rownames(s2$pb_none))
      t <- tb[tb$set == nm, ]
      if (!nrow(t)) next
      k <- match(as.character(t$cluster), s2$clusters)
      ob <- Matrix::colSums(s2$pb_none[g, k, drop = FALSE])
      if (!isTRUE(all.equal(unname(ob), t$obs))) stop("S1 set_table obs != S2 raw pseudo-bulk (", nm, "): ", sg$unit[i])
      lf <- Matrix::rowSums(s2$pb_soupx_auto[g, k, drop = FALSE])
      L <- L + sum(lf); O <- O + sum(t$obs); E <- E + sum(t$exp)
      lg <- c(lg, lf); names(lg)[length(lg) - length(lf) + seq_along(lf)] <- g
    }
    if (E == 0) return(list(state = "zero_cells"))
    if (L == 0) return(list(state = "no_leftover", rho = 0, frac = 0))
    lg <- tapply(lg, names(lg), sum); sv <- sp[match(names(lg), rownames(s2$pb_none))]
    list(state = "ok", rho = L / E, frac = L / O, jsd = jsd(lg / sum(lg), sv / sum(sv)))
  }
  hbr <- if (o$s1_hb_state %in% c("ok")) resid("Hb") else list(state = if (o$s1_hb_state == "not_computed" || is.null(s2)) "not_computed" else o$s1_hb_state)
  pnm <- proto[c(o$s1_p1_state, o$s1_p2_state, o$s1_p3_state)[seq_along(proto)] == "ok"]
  ser <- if (length(pnm)) resid(pnm) else list(state = if (is.null(s2) || o$s1_proto_state == "not_computed") "not_computed" else o$s1_proto_state)
  for (nm in c("hb", "sets")) { rr <- if (nm == "hb") hbr else ser
    o[[sprintf("s2_%s_resid_rho", nm)]] <- if (is.null(rr$rho)) NA else rr$rho
    o[[sprintf("s2_%s_resid_frac", nm)]] <- if (is.null(rr$frac)) NA else rr$frac
    o[[sprintf("s2_%s_resid_jsd", nm)]] <- if (is.null(rr$jsd)) NA else rr$jsd
    o[[sprintf("s2_%s_state", nm)]] <- rr$state }
  prof_soupx[i] <- list(if (sum(sp) > 0) sp / sum(sp) else NULL)   # list(NULL): keep the slot (a NULL assignment would drop it)
  pp <- r$s3$peak_profile; prof_peak[i] <- list(if (!is.null(pp) && sum(pp) > 0) pp / sum(pp) else NULL)
  tot_soupx[i] <- sum(sp)
  feat[[i]] <- as.data.frame(o)
  rm(r, s2); if (i %% 50 == 0) invisible(gc())
}
say(length(prof_soupx) == nrow(sg) && identical(names(prof_soupx), sg$unit) && identical(names(prof_peak), sg$unit),
    "S3 profile lists keep one slot per unit, in unit order")
say(identical(is.na(tot_soupx) | tot_soupx == 0, unname(vapply(prof_soupx, is.null, NA))) && isTRUE(all.equal(tot_soupx, sg$soupx_umis)),
    "S3: each stored soup profile belongs to its unit (totals = the unit's soupx_umis; NULL exactly where the total is 0)")
ft <- do.call(rbind, feat)
sg <- cbind(sg, ft)

# ---- Experiments (S3, S4 z): the 11 samples a user would have ---------------------
plans <- lapply(SEEDS, function(k) readRDS(plan_file(k)))
members <- function(k, scen) {
  if (scen %in% c("f0", "eq_c6_f0.05")) return(sg$unit[sg$seed == k & sg$scenario == scen])
  c(sg$unit[sg$seed == k & sg$scenario == scen], uid(k, "f0", plans[[k]]$group_A))
}
s3 <- function(prof, i, mem) {
  if (is.null(prof[[sg$unit[i]]])) return(c(jsd = NA, cos = NA))
  rest <- setdiff(mem, sg$unit[i]); rest <- rest[!vapply(prof[rest], is.null, NA)]
  pr <- Reduce(`+`, prof[rest]) / length(rest); p <- prof[[sg$unit[i]]]
  c(jsd = jsd(p, pr), cos = 1 - sum(p * pr) / sqrt(sum(p^2) * sum(pr^2)), n_rest = length(rest))
}
s3v <- matrix(NA_real_, nrow(sg), 5, dimnames = list(NULL, c("s3_jsd", "s3_cos", "s3_n_rest", "s3_peak_jsd", "s3_peak_cos")))
s3z <- matrix(NA_real_, nrow(sg), 2, dimnames = list(NULL, c("s3_z", "s3_peak_z")))
s4est <- data.frame(soupx_auto = sg$s1_rhoEst,
                    soupx_hb = vapply(seq_len(nrow(sg)), function(i) if (has_mc[i] && isTRUE(mc[[i]]$soupx_hb_ok)) mc[[i]]$soupx_hb_rho else NA_real_, 0),
                    decontx = vapply(seq_len(nrow(sg)), function(i) if (has_mc[i] && isTRUE(mc[[i]]$decontx_ok)) mc[[i]]$decontx_rho else NA_real_, 0))
sg$s4_implied_rho <- sg$peak_t / sg$lib_median
l2 <- log2(s4est / sg$s4_implied_rho)
s4z <- matrix(NA_real_, nrow(sg), 3, dimnames = list(NULL, names(s4est)))
for (k in SEEDS) for (scen in unique(sg$scenario[sg$seed == k])) {
  mem <- members(k, scen); idx <- which(sg$seed == k & sg$scenario == scen); mi <- match(mem, sg$unit)
  if (anyNA(mi) || length(mem) != 11) stop("Experiment ", k, " ", scen, ": members not found / not 11")
  for (i in mi) { a <- s3(prof_soupx, i, mem); b <- s3(prof_peak, i, mem)
    if (i %in% idx) s3v[i, ] <- c(a[c("jsd", "cos")], if (is.na(a["jsd"])) NA else a["n_rest"], b[c("jsd", "cos")]) }
  pool_j <- vapply(mi, function(i) s3(prof_soupx, i, mem)[["jsd"]], 0); pool_p <- vapply(mi, function(i) s3(prof_peak, i, mem)[["jsd"]], 0)
  for (i in idx) { s3z[i, ] <- c(rz(s3v[i, "s3_jsd"], pool_j), rz(s3v[i, "s3_peak_jsd"], pool_p))
    for (m in names(s4est)) s4z[i, m] <- rz(l2[i, m], l2[mi, m]) }
}
sg <- cbind(sg, s3v, s3z)
sg$s3_state <- ifelse(is.na(sg$s3_jsd), "soup_undefined", "ok")
sg$s3_peak_state <- ifelse(is.na(sg$s3_peak_jsd), "no_peak_profile", "ok")
for (m in names(s4est)) {
  st <- if (m == "soupx_auto") ifelse(sg$s1_state == "ok", "ok", "tool_failure") else
    ifelse(!has_mc, "not_run_eq", ifelse(vapply(seq_len(nrow(sg)), function(i) has_mc[i] && isTRUE(mc[[i]][[paste0(m, "_ok")]]), NA), "ok", "tool_failure"))
  sg[[sprintf("s4_%s_log2ratio", m)]] <- l2[[m]]; sg[[sprintf("s4_%s_z", m)]] <- s4z[, m]; sg[[sprintf("s4_%s_state", m)]] <- st
}
sg$b_auto_minus_hb <- vapply(seq_len(nrow(sg)), function(i) if (has_mc[i] && isTRUE(mc[[i]]$soupx_ok) && isTRUE(mc[[i]]$soupx_hb_ok))
  mc[[i]]$soupx_rho - mc[[i]]$soupx_hb_rho else NA_real_, 0)
sg$b_state <- ifelse(!has_mc, "not_run_eq", ifelse(!is.na(sg$b_auto_minus_hb), "ok", "tool_failure"))
sg$s5_peak_inside <- as.integer(sg$peak_inside_default_range)
for (v in c("peak_hi", "peak_mode", "peak_t", "soupx_bc", "soupx_umis")) sg[[paste0("s5_", v)]] <- sg[[v]]

keep <- c("unit", "seed", "scenario", "sample", "group", "set", "pool", "f", "w_cell", "exposure_jsd", "tau_j", "label", "neg_type",
          "cluster_source", "n_clusters", "n_cells", "lib_median",
          setdiff(grep("^(s1|s2|s3|s4|s5|b)_", names(sg), value = TRUE),
                  c("s1_ok", "s1_error", "s2_requested", "s2_ok", "s2_error", "s2_regression")))   # step-2 bookkeeping, not features
su <- sg[keep]
save_atomic(su, file.path(od, "sample_units.csv"), write.csv, row.names = FALSE)

# ---- Missingness -----------------------------------------------------------------
state_of <- function(col) {
  if (col %in% c("s1_rhoEst", "s1_n_candidate_sets", "s1_sets_n_posterior", "s1_spread")) return("s1_state")
  if (col == "s1_hb_minus_auto") return(c("s1_state", "s1_hb_state"))
  if (col == "s1_protomed_minus_auto") return(c("s1_state", "s1_proto_state"))
  if (grepl("^s1_sets_peak", col)) return("s1_sets_state")
  if (grepl("^s1_(auto|hb|p[123])_", col)) return(sub("^(s1_[a-z0-9]+)_.*$", "\\1_state", col))
  if (col == "s2_removed_frac") return("s2_state")
  if (grepl("^s2_hb_", col)) return("s2_hb_state")
  if (grepl("^s2_sets_", col)) return("s2_sets_state")
  if (col %in% c("s3_jsd", "s3_cos", "s3_n_rest", "s3_z")) return("s3_state")
  if (grepl("^s3_peak_", col)) return("s3_peak_state")
  for (m in c("soupx_auto", "soupx_hb", "decontx")) if (startsWith(col, paste0("s4_", m, "_"))) return(paste0("s4_", m, "_state"))
  if (col == "b_auto_minus_hb") return("b_state")
  character(0)
}
fcols <- setdiff(grep("^(s1|s2|s3|s4|s5|b)_", names(su), value = TRUE), grep("_state$", names(su), value = TRUE))
miss <- list(); unexpl <- 0
for (cl in fcols) {
  stc <- state_of(cl); na <- is.na(su[[cl]])
  bad <- if (length(stc)) Reduce(`|`, lapply(stc, function(s) su[[s]] != "ok")) else rep(FALSE, nrow(su))
  why <- if (length(stc)) apply(su[stc], 1, function(v) paste(paste0(stc, "=", v)[v != "ok"], collapse = "; ")) else rep("", nrow(su))
  why[na & !bad] <- "UNEXPLAINED"
  unexpl <- unexpl + sum(na & !bad)
  if (sum(na)) miss[[cl]] <- data.frame(unit = su$unit[na], column = cl, reason = why[na])
}
ms <- do.call(rbind, miss); if (is.null(ms)) ms <- data.frame(unit = character(), column = character(), reason = character())
save_atomic(ms, file.path(od, "missingness.csv"), write.csv, row.names = FALSE)
msum <- if (nrow(ms)) aggregate(n ~ column + reason, transform(ms, n = 1L), sum) else data.frame()
save_atomic(msum, file.path(od, "missingness_summary.csv"), write.csv, row.names = FALSE)
say(unexpl == 0, "every NA in sample_units.csv is explained by a non-ok state (", nrow(ms), " NA cells, ", unexpl, " unexplained)")
# Availability by scenario family (rule 2026-10-24: no feature whose availability differs by family enters a score;
# data-arising states - zero_cells, none_qualify, no_set, no_leftover, tool_failure, soup_undefined, not_computed - are allowed)
DATA_STATES <- c("zero_cells", "none_qualify", "no_set", "no_leftover", "tool_failure", "soup_undefined", "not_computed", "no_posterior", "est_error", "no_genes")
fams <- c("f0", "primary", "eq", "mm")
av <- do.call(rbind, lapply(fcols, function(cl) {
  r <- vapply(fams, function(fm) mean(!is.na(su[[cl]][su$set == fm])), 0)
  nd <- if (nrow(ms)) unique(unlist(strsplit(ms$reason[ms$column == cl], "; "))) else character(0)
  nd <- nd[!vapply(nd, function(z) sub("^.*=", "", z) %in% DATA_STATES, NA)]
  data.frame(feature = cl, t(round(r, 3)), non_data_reasons = paste(nd, collapse = "; "))
}))
save_atomic(av, file.path(od, "availability_by_family.csv"), write.csv, row.names = FALSE)
gone <- av[apply(av[fams], 1, function(v) any(v == 0)), ]
say(!any(nzchar(av$non_data_reasons)), "every NA arises from a data-arising state (no design-level gap such as not_run_eq): ",
    sum(nzchar(av$non_data_reasons)), " features with other reasons")
note("Features unavailable in a whole family: ", if (nrow(gone)) paste(gone$feature, collapse = ", ") else "none")
s5na <- sum(is.na(su[grep("^s5_", names(su))]))
say(s5na == 0, "S5 features have no NA")

# ---- Comparison units --------------------------------------------------------------
P7 <- c("c1_f0.02", "c1_f0.05", "c1_f0.10", "c6_f0.02", "c6_f0.05", "c6_f0.10", "c6_f0.20")
MM <- SIM$scenarios$name[SIM$scenarios$family == "mm"]
JUDGED <- c("soupx_auto", "soupx_hb", "decontx", "osca_subtract")
src_of <- function(scen, m) if (scen %in% MM) "results/05_dev/mm_datacl" else if (m == "osca_subtract") "results/04_methods" else "results/04b_de/datacl"
exc <- function(dir, k) { bt <- read.csv(file.path(dir, sprintf("seed%d", k), "scores_by_type.csv"))
  aggregate(B_FP_noHb_excess ~ seed + scenario + method, bt, sum) }
fl <- function(dir, k) read.csv(file.path(dir, sprintf("seed%d", k), "failures.csv"))
cache <- list()
get <- function(dir, k, what) { key <- paste(dir, k, what); if (is.null(cache[[key]])) cache[[key]] <<- if (what == "exc") exc(dir, k) else fl(dir, k); cache[[key]] }
for (k in SEEDS) { a <- get("results/04b_de/datacl", k, "exc"); b <- get("results/04_methods", k, "exc")
  na <- a[a$method == "none" & a$scenario %in% P7, ]; nb <- b[b$method == "none" & b$scenario %in% P7, ]
  say(identical(na$B_FP_noHb_excess[order(na$scenario)], nb$B_FP_noHb_excess[order(nb$scenario)]) && nrow(na) == 7,
      "seed ", k, ": None's class B excess identical in 04b datacl and Phase 4 on the 7 primary-grid scenarios") }
cu <- list()
for (k in SEEDS) for (scen in c(P7, MM)) for (m in JUDGED) {
  dir <- src_of(scen, m); e <- get(dir, k, "exc"); fx <- get(dir, k, "fail")
  ne <- e$B_FP_noHb_excess[e$method == "none" & e$scenario == scen]
  me <- e$B_FP_noHb_excess[e$method == m & e$scenario == scen]
  fr <- fx[fx$method == m & fx$scenario == scen, ]
  if (length(ne) != 1) stop("None missing: ", dir, " ", k, " ", scen)
  if (nrow(fr) && length(me)) stop("Both a failure and a score: ", dir, " ", k, " ", scen, " ", m)
  if (!nrow(fr) && length(me) != 1) stop("Neither a failure nor one score: ", dir, " ", k, " ", scen, " ", m)
  ok <- !nrow(fr)
  cu[[length(cu) + 1]] <- data.frame(comp = sprintf("seed%d/%s/%s", k, scen, m), seed = k, scenario = scen, method = m,
    set = if (scen %in% MM) "mm" else "primary", source = dir, state = if (ok) "ok" else "tool_failure",
    excess = if (ok) me else NA, none_excess = ne,
    s2_fails = if (ok) me > 0.10 * ne && me > 5 else NA,
    failed_samples = if (ok) "" else as.character(fr$failed_samples), failure_reason = if (ok) "" else fr$reason,
    n_B = length(plans[[k]]$group_B), B_samples = paste(sort(plans[[k]]$group_B), collapse = ";"))
}
cu <- do.call(rbind, cu)
say(nrow(cu) == 260, "260 comparison units (4 judged x 13 one-group scenarios x 5 seeds)")
link <- do.call(rbind, lapply(seq_len(nrow(cu)), function(i) { k <- cu$seed[i]
  rbind(data.frame(comp = cu$comp[i], unit = uid(k, cu$scenario[i], plans[[k]]$group_B), group = "B"),
        data.frame(comp = cu$comp[i], unit = uid(k, "f0", plans[[k]]$group_A), group = "A")) }))
say(all(link$unit %in% su$unit), "every linked unit is a sample unit")
s4s <- c(soupx_auto = "s4_soupx_auto_state", soupx_hb = "s4_soupx_hb_state", decontx = "s4_decontx_state")
av <- t(vapply(seq_len(nrow(cu)), function(i) { u <- su[match(link$unit[link$comp == cu$comp[i] & link$group == "B"], su$unit), ]
  c(B_s1_ok = sum(u$s1_state == "ok"), B_s1_hb_ok = sum(u$s1_hb_state == "ok"), B_s1_proto_ok = sum(u$s1_proto_state == "ok"),
    B_s2_ok = sum(u$s2_state == "ok"), B_s3_ok = sum(u$s3_state == "ok"),
    B_s4_method_ok = if (cu$method[i] %in% names(s4s)) sum(u[[s4s[cu$method[i]]]] == "ok") else NA,
    B_label_positive = sum(u$label == "positive"), B_label_excluded = sum(u$label == "excluded")) }, numeric(8)))
cu <- cbind(cu, av)
cu$B_s4_method_ok_note <- ifelse(cu$method == "osca_subtract", "no estimate (OSCA subtraction)", "")
save_atomic(cu, file.path(od, "comparison_units.csv"), write.csv, row.names = FALSE)
save_atomic(link, file.path(od, "comparison_samples.csv"), write.csv, row.names = FALSE)

# ---- Counts ------------------------------------------------------------------------
cs <- aggregate(cbind(units = 1, positive = su$label == "positive", negative_contaminated = su$neg_type %in% "contaminated_matched",
                      negative_f0 = su$neg_type %in% "f0", excluded = su$label == "excluded") ~ set + scenario, su, sum)
cs <- cs[order(match(cs$scenario, SIM$scenarios$name)), ]
cp <- aggregate(cbind(units = 1, positive = su$label == "positive", negative_contaminated = su$neg_type %in% "contaminated_matched",
                      negative_f0 = su$neg_type %in% "f0", excluded = su$label == "excluded") ~ sample + pool, su, sum)
cc <- aggregate(cbind(units = 1, s2_fails = cu$s2_fails %in% TRUE, s2_holds = cu$s2_fails %in% FALSE,
                      tool_failure = cu$state == "tool_failure") ~ method + scenario, cu, sum)
cc <- cc[order(cc$method, match(cc$scenario, SIM$scenarios$name)), ]
save_atomic(cs, file.path(od, "counts_sample.csv"), write.csv, row.names = FALSE)
save_atomic(cp, file.path(od, "counts_physical.csv"), write.csv, row.names = FALSE)
save_atomic(cc, file.path(od, "counts_comparison.csv"), write.csv, row.names = FALSE)
cu$kind <- ifelse(cu$set == "mm", "mismatch", "matched (primary grid)")
csp <- aggregate(cbind(units = 1, s2_fails = cu$s2_fails %in% TRUE, s2_holds = cu$s2_fails %in% FALSE,
                       tool_failure = cu$state == "tool_failure") ~ method + kind, cu, sum)
save_atomic(csp, file.path(od, "counts_comparison_split.csv"), write.csv, row.names = FALSE)
mf <- cu[cu$set == "primary" & cu$s2_fails %in% TRUE, c("comp", "excess", "none_excess")]
mf$excess_over_none <- round(mf$excess / mf$none_excess, 3)

note("", "# Phase 5 step 3a: development feature tables (no score, no performance)", "")
note("## Sample level: units per scenario and label"); show(cs)
tot <- colSums(cs[-(1:2)]); note(paste(names(tot), tot, sep = " ", collapse = "; "))
note("", "## Sample level: per physical sample"); show(cp)
note("", "## Comparison level: per method x scenario (S2 status)"); show(cc)
tc <- aggregate(cbind(units = 1, s2_fails = cu$s2_fails %in% TRUE, s2_holds = cu$s2_fails %in% FALSE, tool_failure = cu$state == "tool_failure") ~ method, cu, sum)
show(tc)
note("", "S2 failures, matched one-group (primary grid) vs mismatch scenarios (count only):"); show(csp)
note("Matched failures (no mismatch), excess vs None's (rule: > 10% of None's AND > 5):"); show(mf)
note("", "Tool failures (comparison level):"); show(cu[cu$state != "ok", c("comp", "failed_samples", "failure_reason")])
note("", "## States (sample units)")
for (s in grep("_state$", names(su), value = TRUE)) note(sprintf("  %-22s %s", s, paste(names(table(su[[s]])), table(su[[s]]), sep = " ", collapse = "; ")))
note("", "## Missingness (NA cells by column and reason)"); if (nrow(msum)) show(msum[order(msum$column), ])
note("", sprintf("sample_units.csv: %d rows x %d columns (%d feature columns); comparison_units.csv: %d rows; comparison_samples.csv: %d rows",
                 nrow(su), ncol(su), length(fcols), nrow(cu), nrow(link)))
writeLines(lines, file.path(od, "summary.txt"))
if (fail) { cat("CHECK FAILED\n"); quit(status = 1) }
cat("Done.\n")
