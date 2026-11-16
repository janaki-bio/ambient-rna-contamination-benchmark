# 04y_refactor_regression.R
# Phase 4b step 5 (docs/phase4b_design.md B, "Loader and generator
# refactor"; conditions agreed 2026-10-14): records taken before the
# refactor (TAG=r0) and after it (TAG=r1), then compared. Any difference
# stops the work (exit 1).
#   MODE=record TAG=<r0|r1> PART=files
#       md5 + size of every file under data/intermediate/04_base and
#       data/intermediate/04_sim (plans, planted and scenario files).
#   MODE=record TAG=<r0|r1> PART=seed SEED=<k>
#       for the 8 primary scenarios x 11 samples: md5 of the full
#       load_sim_sample() output and of each element (cells, noncell,
#       cell_meta, scenario_meta), or its error message;
#       method_file() decision (path, reused, or error) under
#       data/intermediate/04_methods and data/intermediate/04b_datacl;
#       the scenario layer's RNG seed rng_seed(seed, layer, sample).
#   MODE=record TAG=<r0|r1> PART=null
#       the same loader hashes for scenario "null" (base data), 11 samples.
#   MODE=compare
#       every r1 record identical to its r0 record (same rows, same
#       values); writes compare.txt.
#   MODE=guards SEED=<k> (added with the refactor; temporary stand-in files
#       only, nothing under data/ is written): scenario table (Phase 4 rows
#       unchanged, rng_layer 1-8 = row index; new rows' layers 9, 9, 10-15;
#       eq RNG seed independent of seed); load_sim_sample() for groups
#       "both" (missing file stops for group A and B; a present file is
#       used for group A), source "base" (seed must be NA; missing null
#       file stops; present file used), a mismatch row (groups "B": the
#       Phase 4 guard messages), a Phase 4 row (unchanged messages) and an
#       unknown name. layer_file() / null_file() are redirected for one
#       call at a time and restored. Writes guards_seed<k>.csv.
#       Added 2026-10-15 (Phase 4b step 7.0; author decision, an addition, not
#       a rewrite): cases 21-23 and 31 are STATE-DEPENDENT: superseded after
#       step 6a (eq / added data now exist; mm branch now implemented). They
#       still run and are recorded unchanged, but no longer decide the exit
#       status. New cases 32-36 test the current state: mm on a group A
#       sample prints the note and writes nothing; mm with its anchor path
#       redirected to a missing file stops; eq and eq_null with the
#       added-layer path redirected to a missing file stop; the new cases'
#       temporary OUT_FILE is absent and no file under 04_base, 04_sim or
#       results/04_sim was added or changed during the guards run. The
#       redirects reach the generator subprocess by wrapping source(): after
#       the generator sources analysis/sim_helpers.R, layer_file() (anchor
#       scenario only) or eq_added_file() is replaced; the expected error
#       must contain the missing path, so a redirect that did not take
#       effect fails. TAG=<t> (optional) writes guards_seed<k>_<t>.csv, so
#       the step-5 record guards_seed<k>.csv is kept.
#   MODE=units (after the R1 reruns listed in results/checks/04b_refactor/
#       steps/r1.txt): stored vs rerun, all under results/checks/04b_refactor/r1/:
#       plans (PLAN_OUT_ROOT) md5 = stored plan.rds, seeds 1-5;
#       generator (OUT_FILE) md5 = stored planted / scenario file (GEN below);
#       methods (atlas, seed 1 c6_f0.10 sample 37) rds md5 = stored, CSV
#       identical except seconds / soupx_auto_same_as_previous;
#       FastCAR (primary, seed 1 c6_f0.10 sample 34) rds md5 = stored, CSV
#       identical except describe_s / determine_s / remove_s / total_s;
#       DE (04_methods_de.R SET=refactor_r1, seed 1, f0 + c6_f0.10) every
#       CSV identical to the stored primary rows of those scenarios;
#       04k (seed 1 reruns) every rerun CSV identical to its backup except
#       seconds, summary.txt identical except the header line and the
#       trailing seconds column;
#       04p (seeds 1-5): cases 1-8 identical to the backup where one exists
#       (seed 2), and all cases pass. Writes units.txt.
#       In the 04k and 04p text comparisons only, R's per-process tempdir()
#       name (/tmp/Rtmp<random>, part of the guards' error messages) is
#       masked on both sides (2026-10-14: the first R1 units run failed on
#       it; everything else in those messages is still compared).
# The scenarios recorded are always the 8 Phase 4 scenarios, named here
# (own copy), so the r0 and r1 records cover the same rows whatever rows
# SIM$scenarios gains. The RNG layer of a scenario is SIM$scenarios$rng_layer
# when that column exists (after the refactor), else its row index (before).
# Output: results/checks/04b_refactor/<TAG>/{files,seed<k>,null}.csv and
# results/checks/04b_refactor/compare.txt (results/ is not tracked).
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e MODE=record -e TAG=r0 -e PART=seed -e SEED=1 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/checks/04y_refactor_regression.R

source("analysis/sim_helpers.R")
source("analysis/04_de_helpers.R")
source("analysis/04_method_helpers.R")
check_root()
od <- "results/checks/04b_refactor"
mode <- Sys.getenv("MODE")
PRIMARY <- c("f0", "c1_f0.02", "c1_f0.05", "c1_f0.10", "c6_f0.02", "c6_f0.05", "c6_f0.10", "c6_f0.20")
h <- function(x) digest::digest(x, algo = "md5")
t0 <- Sys.time()

loader_row <- function(seed, sc, s) {
  r <- tryCatch(load_sim_sample(seed, sc, s), error = function(e) conditionMessage(e))
  if (is.character(r)) {
    out <- data.frame(seed = seed, scenario = sc, sample = s, error = r, md5_all = NA, md5_cells = NA,
                      md5_noncell = NA, md5_cell_meta = NA, md5_scenario_meta = NA)
  } else {
    out <- data.frame(seed = seed, scenario = sc, sample = s, error = "", md5_all = h(r), md5_cells = h(r$cells),
                      md5_noncell = h(r$noncell), md5_cell_meta = h(r$cell_meta),
                      md5_scenario_meta = h(r$scenario_meta))
  }
  rm(r); invisible(gc())
  out
}

if (mode == "record") {
  tag <- Sys.getenv("TAG"); part <- Sys.getenv("PART")
  if (!tag %in% c("r0", "r1")) stop("Set TAG=r0 or r1.")
  dir.create(file.path(od, tag), recursive = TRUE, showWarnings = FALSE)
  if (part == "files") {
    f <- sort(list.files(c(SIM$base_dir, SIM$sim_dir), recursive = TRUE, full.names = TRUE, all.files = TRUE))
    res <- data.frame(path = f, bytes = file.size(f), md5 = unname(tools::md5sum(f)))
    out <- file.path(od, tag, "files.csv")
  } else if (part == "null") {
    res <- do.call(rbind, lapply(SIM$samples, function(s) loader_row(NA, "null", s)))
    out <- file.path(od, tag, "null.csv")
  } else if (part == "seed") {
    seed <- as.integer(Sys.getenv("SEED"))
    if (is.na(seed)) stop("Set SEED.")
    plan <- readRDS(plan_file(seed))
    layer_of <- function(sc) {
      i <- scenario_index(sc)
      if ("rng_layer" %in% names(SIM$scenarios)) SIM$scenarios$rng_layer[i] else i
    }
    mf <- function(root, sc, s) {
      r <- tryCatch(method_file(file.path(root, sprintf("seed%d", seed)), sc, s, plan$group_B),
                    error = function(e) conditionMessage(e))
      if (is.character(r)) paste("error:", r) else sprintf("%s (reused %s)", r$path, r$reused)
    }
    res <- do.call(rbind, lapply(PRIMARY, function(sc) do.call(rbind, lapply(SIM$samples, function(s) {
      x <- loader_row(seed, sc, s)
      x$group <- if (s %in% plan$group_B) "B" else "A"
      x$rng_seed <- rng_seed(seed, layer_of(sc), s)
      x$method_file_04_methods <- mf("data/intermediate/04_methods", sc, s)
      x$method_file_04b_datacl <- mf("data/intermediate/04b_datacl", sc, s)
      x
    }))))
    out <- file.path(od, tag, sprintf("seed%d.csv", seed))
  } else stop("Set PART=files, seed or null.")
  save_atomic(res, out, write.csv, row.names = FALSE)
  cat(sprintf("04y record %s %s: %d rows, %d loader errors (0 expected); %d s\n",
              tag, basename(out), nrow(res), if ("error" %in% names(res)) sum(nzchar(res$error)) else 0L,
              round(as.numeric(difftime(Sys.time(), t0, units = "secs")))))
  cat("Done.\n")
} else if (mode == "compare") {
  lines <- character(); fail <- FALSE
  say <- function(ok, ...) {
    l <- paste0(if (ok) "PASS  " else "FAIL  ", ...)
    lines <<- c(lines, l); cat(l, "\n")
    if (!ok) fail <<- TRUE
  }
  for (f in c("files.csv", "null.csv", sprintf("seed%d.csv", seq_len(SIM$n_seeds)))) {
    a <- file.path(od, "r0", f); b <- file.path(od, "r1", f)
    if (!file.exists(a) || !file.exists(b)) { say(FALSE, f, ": record missing (", a, " / ", b, ")"); next }
    x <- read.csv(a, colClasses = "character"); y <- read.csv(b, colClasses = "character")
    if (identical(x, y)) { say(TRUE, sprintf("%s identical (%d rows)", f, nrow(x))); next }
    n_diff <- if (identical(dim(x), dim(y)) && identical(names(x), names(y))) sum(rowSums(x != y | is.na(x) != is.na(y), na.rm = TRUE) > 0) else NA
    say(FALSE, sprintf("%s differs (r0 %d rows, r1 %d rows; rows differing %s)", f, nrow(x), nrow(y), n_diff))
  }
  save_atomic(c(format(Sys.time(), "%Y-%m-%d %H:%M:%S UTC", tz = "UTC"), lines), file.path(od, "compare.txt"), writeLines)
  if (fail) { message("04y compare: FAILED"); quit(status = 1) }
  cat("04y compare: all PASS\n")
} else if (mode == "guards") {
  seed <- as.integer(Sys.getenv("SEED", "1"))
  plan <- readRDS(plan_file(seed))
  a <- plan$group_A[1]; b <- plan$group_B[1]
  S <- SIM$scenarios
  tmpd <- file.path(tempdir(), "04y_guards"); dir.create(tmpd, showWarnings = FALSE)
  # Snapshot (2026-10-15) of the data the generator could write to, before any case runs.
  data_snapshot <- function() {
    f <- unlist(lapply(c(SIM$base_dir, SIM$sim_dir, SIM$res_dir), function(d) list.files(d, recursive = TRUE, full.names = TRUE)))
    i <- file.info(f)
    data.frame(file = f, size = i$size, mtime = as.numeric(i$mtime))
  }
  snap0 <- data_snapshot()
  stand_in <- function(s) {
    n <- nrow(readRDS(base_file(s))$cell_meta)
    f <- file.path(tmpd, sprintf("stand_in_%d.rds", s))
    saveRDS(list(cells = Matrix::Matrix(1, 2, 2, sparse = TRUE), noncell = Matrix::Matrix(2, 2, 2, sparse = TRUE),
                 cell_added = data.frame(stand_in_col = seq_len(n)), meta = data.frame(stand_in = TRUE)), f)
    f
  }
  missing_path <- file.path(tmpd, "no_such_dir", "sample0.rds")
  orig_lf <- layer_file; orig_nf <- null_file
  with_redirect <- function(scen, target, expr_fun) {
    layer_file <<- function(seed, layer, s) if (layer == scen) target else orig_lf(seed, layer, s)
    null_file <<- function(scenario, s) if (scenario == scen) target else orig_nf(scenario, s)
    r <- tryCatch(expr_fun(), error = function(e) conditionMessage(e))
    layer_file <<- orig_lf; null_file <<- orig_nf
    r
  }
  is_stand_in <- function(r) is.list(r) && isTRUE(r$scenario_meta$stand_in) && "stand_in_col" %in% names(r$cell_meta)
  err <- function(pattern) function(r) is.character(r) && grepl(pattern, r)
  sa <- stand_in(a); sb <- stand_in(b)
  # Generator refusals (step 5 writes no eq / mm data): a subprocess, as 04k
  # does, with OUT_FILE pointed at a temporary path that must stay absent.
  gen_out <- file.path(tmpd, "gen_out.rds")
  gen_run <- function(x) {
    env <- c(if (!is.na(x[1])) sprintf("SEED=%s", x[1]), sprintf("LAYER=%s", x[2]), sprintf("SAMPLE=%s", x[3]),
             sprintf("OUT_FILE=%s", gen_out))
    out <- suppressWarnings(system2("Rscript", "analysis/04_sim_generate.R", env = env, stdout = TRUE, stderr = TRUE))
    list(status = if (is.null(attr(out, "status"))) 0L else attr(out, "status"), text = paste(out, collapse = " | "))
  }
  gen_err <- function(pattern) function(r) is.list(r) && r$status != 0 && grepl(pattern, r$text, fixed = TRUE)
  # Current-state generator cases (32-36, 2026-10-15): own OUT_FILE; optional
  # redirect of one path function inside the generator subprocess.
  gen_out_new <- file.path(tmpd, "gen_out_new.rds")
  gen_run_new <- function(x, override = "") {
    env <- c(if (!is.na(x[1])) sprintf("SEED=%s", x[1]), sprintf("LAYER=%s", x[2]), sprintf("SAMPLE=%s", x[3]),
             sprintf("OUT_FILE=%s", gen_out_new))
    expr <- sprintf(paste0('source <- function(file, ...) { base::source(file, ...); ',
                           'if (identical(file, "analysis/sim_helpers.R")) { %s } }; base::source("analysis/04_sim_generate.R")'),
                    override)
    out <- suppressWarnings(system2("Rscript", c("-e", shQuote(expr)), env = env, stdout = TRUE, stderr = TRUE))
    list(status = if (is.null(attr(out, "status"))) 0L else attr(out, "status"), text = paste(out, collapse = " | "))
  }
  redirect_anchor <- sprintf('o <- layer_file; layer_file <<- function(seed, layer, s) if (layer == "c6_f0.10") "%s" else o(seed, layer, s)',
                             missing_path)
  redirect_added <- sprintf('eq_added_file <<- function(s) "%s"', missing_path)
  redirect_added_cp <- sprintf('eqcp_added_file <<- function(s) "%s"', missing_path)
  # Method-script refusals (they stop before loading any data or writing).
  script_run <- function(script, x, extra = character()) {
    out <- suppressWarnings(system2("Rscript", script, stdout = TRUE, stderr = TRUE,
      env = c(sprintf("SEED=%s", x[1]), sprintf("SCENARIO=%s", x[2]), sprintf("SAMPLE=%s", x[3]), extra,
              sprintf("OUT_DIR=%s", file.path(tmpd, "o")), sprintf("RES_DIR=%s", file.path(tmpd, "r")))))
    list(status = if (is.null(attr(out, "status"))) 0L else attr(out, "status"), text = paste(out, collapse = " | "))
  }
  cases <- list(
    list("table: Phase 4 rows unchanged (names, c, f) and rng_layer = row index 1-8",
         identical(S$name[1:8], c("f0", "c1_f0.02", "c1_f0.05", "c1_f0.10", "c6_f0.02", "c6_f0.05", "c6_f0.10", "c6_f0.20")) &&
           identical(S$c[1:8], c(NA, 1, 1, 1, 6, 6, 6, 6)) && isTRUE(all.equal(S$f[1:8], c(0, 0.02, 0.05, 0.10, 0.02, 0.05, 0.10, 0.20))) &&
           identical(S$rng_layer[1:8], 1:8) && all(S$groups[1:8] == "B") && all(S$family[1:8] == "primary"), function(r) isTRUE(r)),
    list("table: new rows eq / eq_null layer 9, mm layers 10-15, null_f0 (both, base, no layer), names unique",
         identical(S$rng_layer[9:17], c(9L, 9L, 10:15, NA)) && !anyDuplicated(S$name) && nrow(S) == 17 &&
           identical(unlist(S[17, c("name", "groups", "source", "family")], use.names = FALSE), c("null_f0", "both", "base", "null")) &&
           S$f[17] == 0 &&
           identical(S$groups[9:10], c("both", "both")) && identical(S$source[9:10], c("planted", "base")), function(r) isTRUE(r)),
    list("rng: Phase 4 rows scenario_rng_seed = rng_seed(seed, row index, s) for all seeds / samples",
         all(vapply(1:8, function(i) all(vapply(1:5, function(k)
           identical(scenario_rng_seed(k, S$name[i], SIM$samples), rng_seed(k, i, SIM$samples)), TRUE)), TRUE)), function(r) isTRUE(r)),
    list("rng: eq and eq_null seed = rng_seed(0, 9, s) for every seed",
         all(vapply(c(NA, 1:5), function(k) identical(scenario_rng_seed(k, "eq_c6_f0.05", SIM$samples), rng_seed(0, 9, SIM$samples)) &&
           identical(scenario_rng_seed(k, "eq_null_c6_f0.05", SIM$samples), rng_seed(0, 9, SIM$samples)), TRUE)), function(r) isTRUE(r)),
    list("rng: null_f0 has no draws -> scenario_rng_seed stops",
         tryCatch(scenario_rng_seed(seed, "null_f0", a), error = function(e) conditionMessage(e)), err("has no random draws")),
    list("null_f0: seed given -> stop", tryCatch(load_sim_sample(seed, "null_f0", a), error = function(e) conditionMessage(e)),
         err("is a null version .*seed = NA")),
    list(sprintf("null_f0: sample %d loads exactly what Phase 4's \"null\" loads (base data)", a),
         identical(load_sim_sample(NA, "null_f0", a), load_sim_sample(NA, "null", a)), function(r) isTRUE(r)),
    list(sprintf("both: group A %d, file missing -> stop", a),
         with_redirect("eq_c6_f0.05", missing_path, function() load_sim_sample(seed, "eq_c6_f0.05", a)),
         err("^Missing scenario file for sample .*group A; both groups contaminated")),
    list(sprintf("both: group B %d, file missing -> stop", b),
         with_redirect("eq_c6_f0.05", missing_path, function() load_sim_sample(seed, "eq_c6_f0.05", b)),
         err("^Missing scenario file for sample .*group B; both groups contaminated")),
    list(sprintf("both: group A %d, file present -> that file is used (not the planted cells)", a),
         with_redirect("eq_c6_f0.05", sa, function() load_sim_sample(seed, "eq_c6_f0.05", a)), is_stand_in),
    list(sprintf("both: group B %d, file present -> that file is used", b),
         with_redirect("eq_c6_f0.05", sb, function() load_sim_sample(seed, "eq_c6_f0.05", b)), is_stand_in),
    list("null version: seed given -> stop",
         with_redirect("eq_null_c6_f0.05", sa, function() load_sim_sample(seed, "eq_null_c6_f0.05", a)),
         err("is a null version .*seed = NA")),
    list(sprintf("null version: sample %d, file missing -> stop", a),
         with_redirect("eq_null_c6_f0.05", missing_path, function() load_sim_sample(NA, "eq_null_c6_f0.05", a)),
         err("^Missing null scenario file for sample")),
    list(sprintf("null version: sample %d, file present -> used", a),
         with_redirect("eq_null_c6_f0.05", sa, function() load_sim_sample(NA, "eq_null_c6_f0.05", a)), is_stand_in),
    list(sprintf("mm (groups B): group B %d, file missing -> Phase 4 message", b),
         with_redirect("mm_w0.00_c6_f0.10", missing_path, function() load_sim_sample(seed, "mm_w0.00_c6_f0.10", b)),
         err("^Missing scenario file for group B sample")),
    list(sprintf("mm (groups B): group A %d, stale file present -> Phase 4 message", a),
         with_redirect("mm_w0.00_c6_f0.10", sa, function() load_sim_sample(seed, "mm_w0.00_c6_f0.10", a)),
         err("^Unexpected scenario file for group A sample")),
    list(sprintf("Phase 4 c6_f0.10: group B %d, file missing -> unchanged message", b),
         with_redirect("c6_f0.10", missing_path, function() load_sim_sample(seed, "c6_f0.10", b)),
         err("^Missing scenario file for group B sample")),
    list(sprintf("Phase 4 c6_f0.10: group A %d, stale file present -> unchanged message", a),
         with_redirect("c6_f0.10", sa, function() load_sim_sample(seed, "c6_f0.10", a)),
         err("^Unexpected scenario file for group A sample")),
    list("unknown scenario name -> stop",
         tryCatch(load_sim_sample(seed, "c9_f0.99", a), error = function(e) conditionMessage(e)), err("Unknown scenario")),
    list("redirects restored", identical(layer_file, orig_lf) && identical(null_file, orig_nf), function(r) isTRUE(r)),
    list("generator: LAYER=mm_w0.00_c6_f0.10 stops (step 7)", gen_run(c(seed, "mm_w0.00_c6_f0.10", b)),
         gen_err("Mismatch layers are generated in Phase 4b step 7")),
    list("generator: LAYER=eq_c6_f0.05 without its added layer stops", gen_run(c(seed, "eq_c6_f0.05", a)),
         gen_err("run LAYER=eq_added first")),
    list("generator: LAYER=eq_null_c6_f0.05 without its added layer stops", gen_run(c(NA, "eq_null_c6_f0.05", a)),
         gen_err("run LAYER=eq_added first")),
    list("generator: unknown layer stops", gen_run(c(seed, "c9_f0.99", b)), gen_err("LAYER must be 'planted'")),
    list("generator: LAYER=null_f0 stops (nothing to generate)", gen_run(c(seed, "null_f0", b)), gen_err("LAYER must be 'planted'")),
    list("methods: SCENARIO=null_f0 with SEED=1 stops", script_run("analysis/04_methods_sample.R", c(1, "null_f0", a)),
         gen_err("SEED=0 exactly for the null versions")),
    list("methods: SCENARIO=f0 with SEED=0 stops", script_run("analysis/04_methods_sample.R", c(0, "f0", a)),
         gen_err("SEED=0 exactly for the null versions")),
    list("methods: null_f0 with CLUSTERS=data stops", script_run("analysis/04_methods_sample.R", c(0, "null_f0", a), "CLUSTERS=data"),
         gen_err("CLUSTERS=data is for the primary grid only")),
    list("FastCAR: SCENARIO=eq_null_c6_f0.05 with SEED=1 stops", script_run("analysis/04b_fastcar_sample.R", c(1, "eq_null_c6_f0.05", a), "VARIANT=primary"),
         gen_err("SEED=0 exactly for the null versions")),
    list("FastCAR: oracle demonstration refuses a Phase 4b scenario", script_run("analysis/04b_fastcar_sample.R", c(1, "eq_c6_f0.05", a), "VARIANT=oracle_informed"),
         gen_err("the oracle demonstration is seed 1, f0 and c = 6 only")),
    list("generator: nothing written (no stand-in output file, no eq / null folders under 04_sim)",
         !file.exists(gen_out) && !dir.exists(file.path(SIM$sim_dir, "eq_c6_f0.05")) && !dir.exists(file.path(SIM$sim_dir, "null")) &&
           !dir.exists(file.path(tmpd, "o")) && !dir.exists(file.path(tmpd, "r")),
         function(r) isTRUE(r)),
    # ---- Current state (added 2026-10-15; cases 32-36) ----
    list("generator (current): LAYER=mm_w0.00_c6_f0.10 on group A sample prints the note, writes nothing",
         gen_run_new(c(seed, "mm_w0.00_c6_f0.10", a)),
         function(r) is.list(r) && r$status == 0 && grepl("group A, no added soup", r$text, fixed = TRUE) && !file.exists(gen_out_new)),
    list("generator (current): LAYER=mm_w0.00_c6_f0.10 with its anchor (c6_f0.10) redirected to a missing file stops",
         gen_run_new(c(seed, "mm_w0.00_c6_f0.10", b), redirect_anchor),
         gen_err(paste("Missing anchor file", missing_path))),
    list("generator (current): LAYER=eq_c6_f0.05 with its added layer redirected to a missing file stops",
         gen_run_new(c(seed, "eq_c6_f0.05", a), redirect_added),
         gen_err(paste0("Missing ", missing_path, "; run LAYER=eq_added first"))),
    list("generator (current): LAYER=eq_null_c6_f0.05 with its added layer redirected to a missing file stops",
         gen_run_new(c(NA, "eq_null_c6_f0.05", a), redirect_added),
         gen_err(paste0("Missing ", missing_path, "; run LAYER=eq_added first"))),
    list("generator (current): new cases' OUT_FILE absent; nothing added or changed under 04_base, 04_sim, results/04_sim",
         !file.exists(gen_out_new) && identical(data_snapshot(), snap0), function(r) isTRUE(r)),
    # ---- Common-profile control (added 2026-10-17; cases 37-42) ----
    list("table (control): rows 1-17 as in case 2 (without its row count); row 18 eqcp_null_c6_f0.05 (c 6, f 0.05, both, base, eq, layer 16); 18 rows, names unique",
         nrow(S) == 18 && !anyDuplicated(S$name) && identical(S$rng_layer[9:18], c(9L, 9L, 10:15, NA, 16L)) &&
           identical(unlist(S[17, c("name", "groups", "source", "family")], use.names = FALSE), c("null_f0", "both", "base", "null")) &&
           S$f[17] == 0 && identical(S$groups[9:10], c("both", "both")) && identical(S$source[9:10], c("planted", "base")) &&
           identical(unlist(S[18, c("name", "groups", "source", "family")], use.names = FALSE), c("eqcp_null_c6_f0.05", "both", "base", "eq")) &&
           S$c[18] == 6 && S$f[18] == 0.05 && is.na(S$w_cell[18]) && is.na(S$anchor[18]), function(r) isTRUE(r)),
    list("rng (control): eqcp_null_c6_f0.05 seed = rng_seed(0, 16, s) for every seed",
         all(vapply(c(NA, 1:5), function(k) identical(scenario_rng_seed(k, "eqcp_null_c6_f0.05", SIM$samples), rng_seed(0, 16, SIM$samples)), TRUE)),
         function(r) isTRUE(r)),
    list("control null version: seed given -> stop",
         with_redirect("eqcp_null_c6_f0.05", sa, function() load_sim_sample(seed, "eqcp_null_c6_f0.05", a)),
         err("is a null version .*seed = NA")),
    list(sprintf("control null version: sample %d, file missing -> stop", a),
         with_redirect("eqcp_null_c6_f0.05", missing_path, function() load_sim_sample(NA, "eqcp_null_c6_f0.05", a)),
         err("^Missing null scenario file for sample")),
    list("generator (control): LAYER=eqcp_null_c6_f0.05 with its added layer redirected to a missing file stops",
         gen_run_new(c(NA, "eqcp_null_c6_f0.05", a), redirect_added_cp),
         gen_err(paste0("Missing ", missing_path, "; run LAYER=eqcp_added first"))),
    list("generator (control): OUT_FILE absent; nothing added or changed under 04_base, 04_sim, results/04_sim",
         !file.exists(gen_out_new) && identical(data_snapshot(), snap0), function(r) isTRUE(r)))
  # 21-23, 31: superseded after step 6a; 2: superseded by row 18 (its row
  # count 17; rows 1-17 re-checked by case 37). Recorded, not decisive.
  STATE_DEPENDENT <- c(2L, 21L, 22L, 23L, 31L)
  res <- do.call(rbind, lapply(seq_along(cases), function(j) {
    x <- cases[[j]]
    data.frame(seed = seed, case = j, what = x[[1]],
               result = if (is.character(x[[2]])) paste("error:", x[[2]]) else if (is.logical(x[[2]])) as.character(x[[2]]) else
                 if (!is.null(x[[2]]$status)) sprintf("exit %d: %s", x[[2]]$status, substr(x[[2]]$text, 1, 300)) else "loaded",
               pass = isTRUE(x[[3]](x[[2]])))
  }))
  unlink(tmpd, recursive = TRUE)
  tag <- Sys.getenv("TAG")
  save_atomic(res, file.path(od, sprintf("guards_seed%d%s.csv", seed, if (nzchar(tag)) paste0("_", tag) else "")),
              write.csv, row.names = FALSE)
  print(res, row.names = FALSE)
  cat(sprintf("State-dependent cases (superseded after step 6a, case 2 by row 18; not decisive): %s; their pass: %s\n",
              paste(STATE_DEPENDENT, collapse = ", "), paste(res$pass[STATE_DEPENDENT], collapse = ", ")))
  if (!all(res$pass[-STATE_DEPENDENT])) { message("04y guards: FAILED"); quit(status = 1) }
  cat("04y guards: all PASS\n")
} else if (mode == "units") {
  R1 <- file.path(od, "r1")
  lines <- character(); fail <- FALSE
  say <- function(ok, ...) {
    l <- paste0(if (ok) "PASS  " else "FAIL  ", ...)
    lines <<- c(lines, l); cat(l, "\n")
    if (!ok) fail <<- TRUE
  }
  md5 <- function(f) if (file.exists(f)) unname(tools::md5sum(f)) else NA_character_
  same_md5 <- function(a, b, what) { x <- md5(a); y <- md5(b); say(!is.na(x) && identical(x, y), what, " md5 ", y, " (stored ", x, ")") }
  mask_tmp <- function(x) gsub("/tmp/Rtmp[A-Za-z0-9]+", "/tmp/RtmpX", x)   # R's per-process tempdir(), random per run
  csv_same <- function(a, b, drop = character(), mask = FALSE) {
    if (!file.exists(a) || !file.exists(b)) return(FALSE)
    x <- read.csv(a, colClasses = "character"); y <- read.csv(b, colClasses = "character")
    if (mask) { x[] <- lapply(x, mask_tmp); y[] <- lapply(y, mask_tmp) }
    identical(x[setdiff(names(x), drop)], y[setdiff(names(y), drop)])
  }
  for (k in seq_len(SIM$n_seeds)) same_md5(plan_file(k), file.path(R1, "plans", sprintf("seed%d", k), "plan.rds"), sprintf("plan seed %d", k))
  GEN <- data.frame(seed = 1:5, sample = c(33, 29, 37, 17, 25), scenario = c("c6_f0.20", "c1_f0.02", "c6_f0.10", "c1_f0.05", "c6_f0.02"))
  for (j in seq_len(nrow(GEN))) for (lyr in c("planted", GEN$scenario[j])) {
    same_md5(layer_file(GEN$seed[j], lyr, GEN$sample[j]),
             file.path(R1, "gen", sprintf("seed%d_%s_sample%d.rds", GEN$seed[j], lyr, GEN$sample[j])),
             sprintf("generator seed %d %s sample %d", GEN$seed[j], lyr, GEN$sample[j]))
  }
  u <- "seed1/c6_f0.10/sample37"
  same_md5(file.path("data/intermediate/04_methods", paste0(u, ".rds")), file.path(R1, "methods/rds", paste0(u, ".rds")), "methods (atlas) rds")
  say(csv_same(file.path("results/04_methods", paste0(u, ".csv")), file.path(R1, "methods/csv", paste0(u, ".csv")),
               c("seconds", "soupx_auto_same_as_previous")), "methods (atlas) CSV identical except seconds / same_as_previous")
  u <- "primary/seed1/c6_f0.10/sample34"
  same_md5(file.path("data/intermediate/04b_fastcar", paste0(u, ".rds")), file.path(R1, "fastcar/rds", paste0(u, ".rds")), "FastCAR rds")
  say(csv_same(file.path("results/04b_fastcar", paste0(u, ".csv")), file.path(R1, "fastcar/csv", paste0(u, ".csv")),
               c("describe_s", "determine_s", "remove_s", "total_s")), "FastCAR CSV identical except timings")
  de_new <- "results/04_sens/refactor_r1/seed1"
  de_files <- list.files(de_new, pattern = "\\.csv$")
  say(length(de_files) >= 7, "DE rerun wrote ", length(de_files), " CSVs: ", paste(de_files, collapse = ", "))
  for (f in de_files) {
    x <- read.csv(file.path("results/04_methods/seed1", f), colClasses = "character")
    y <- read.csv(file.path(de_new, f), colClasses = "character")
    if ("scenario" %in% names(x)) x <- x[x$scenario %in% c("f0", "c6_f0.10"), , drop = FALSE]
    rownames(x) <- NULL; rownames(y) <- NULL
    say(identical(x, y), sprintf("DE %s identical (%d rows)", f, nrow(y)))
  }
  kb <- file.path(R1, "04k_backup/seed1"); kn <- "results/checks/04k_sim_checks/seed1"
  for (f in c("loader_guard_sample16.csv", "loader_guard_sample33.csv", "c6_f0.10_sample37.csv",
              "reproduce_planted_sample16.csv", "reproduce_c6_f0.10_sample33.csv", "storage.csv")) {
    say(file.exists(file.path(kb, f)) && file.mtime(file.path(kn, f)) > file.mtime(file.path(kb, f)) &&
          csv_same(file.path(kb, f), file.path(kn, f), "seconds", mask = TRUE), "04k ", f, " rerun, identical except seconds")
  }
  strip <- function(f) sub("[[:space:]]+[0-9]+[[:space:]]*$", "", mask_tmp(readLines(f)[-1]))
  say(identical(strip(file.path(kb, "summary.txt")), strip(file.path(kn, "summary.txt"))),
      "04k summary.txt identical except header line / trailing seconds")
  for (k in seq_len(SIM$n_seeds)) {
    y <- read.csv(sprintf("results/checks/04p_method_file_guard/seed%d.csv", k), colClasses = "character")
    ok <- nrow(y) == 14 && all(y$pass == "TRUE")
    b <- file.path(R1, "04p_backup", sprintf("seed%d.csv", k))
    if (file.exists(b)) {
      x <- read.csv(b, colClasses = "character")
      x[] <- lapply(x, mask_tmp); ym <- y; ym[] <- lapply(ym, mask_tmp)
      ok <- ok && identical(x, ym[1:8, ])
    }
    say(ok, sprintf("04p seed %d: 14 cases pass%s", k, if (file.exists(b)) "; cases 1-8 identical to the stored file" else ""))
  }
  # Smoke run of the new SEED=0 path (null_f0, sample 37): outputs under
  # seed0/, group NA, "none" pseudo-bulk = the native pseudo-bulk in
  # shared.rds (as 04_null.R requires), FastCAR completed.
  sm <- readRDS(file.path(R1, "null_smoke/rds/seed0/null_f0/sample37.rds"))
  smc <- read.csv(file.path(R1, "null_smoke/csv/seed0/null_f0/sample37.csv"))
  sh <- readRDS(shared_file())
  stored <- vapply(SIM$tested, function(ct) as.numeric(sh$types[[ct]]$pb[, "37"]), numeric(nrow(sm$pb$none)))
  say(sm$seed == 0 && is.na(sm$group) && is.na(smc$group) && isTRUE(all(sm$pb$none == stored)) &&
        smc$soupx_ok && smc$soupx_hb_ok && smc$decontx_ok,
      "null_f0 methods smoke (SEED=0, sample 37): seed 0, group NA, none pb = shared.rds, SoupX auto / Hb / DecontX ok")
  fc <- read.csv(file.path(R1, "null_smoke/fastcar_csv/primary/seed0/null_f0/sample37.csv"))
  say(is.na(fc$group) && fc$seed == 0 && nzchar(fc$outcome), "null_f0 FastCAR smoke (primary): seed 0, group NA, outcome '", fc$outcome, "'")
  save_atomic(c(format(Sys.time(), "%Y-%m-%d %H:%M:%S UTC", tz = "UTC"), lines), file.path(od, "units.txt"), writeLines)
  if (fail) { message("04y units: FAILED"); quit(status = 1) }
  cat("04y units: all PASS\n")
} else stop("Set MODE=record, compare, guards or units.")
