# 04p_method_file_guard_check.R
# Phase 4, Step 4.4 (full grid): method_file() (analysis/04_method_helpers.R)
# must take group membership from the seed's plan, like load_sim_sample()
# (check 04k loader_guard): the f0 fallback applies only to group A at
# f > 0, and a missing group B (or f0) result stops with an error.
# Uses seed SEED's plan and a temporary directory of stand-in result files
# (no real data). Cases (a group B sample b and a group A sample a):
#   1. b, c6_f0.10 file present           -> its own file, not reused
#   2. b, c1_f0.02 file missing (f0 exists) -> error "Missing method result for group B"
#   3. a, c6_f0.10 file missing, f0 present -> a's f0 file, reused
#   4. a, c6_f0.10 file present           -> its own file, not reused
#   5. a, c6_f0.10 and f0 missing          -> error "Missing f0 method result for group A"
#   6. b, f0 missing                      -> error "Missing f0 method result"
#   7. b, c6_f0.10 missing although b's f0 exists -> error (no fallback for group B)
#   8. unknown scenario name              -> error
# Added in Phase 4b step 5 (groups "both" = both groups contaminated):
#   9. a, eq_c6_f0.05 missing, f0 present  -> error "Missing method result for group A" (no f0 reuse)
#  10. a2, eq_c6_f0.05 file present        -> its own file, not reused
#  11. b, eq_c6_f0.05 missing              -> error "Missing method result for group B"
#  12. a, mm_w0.00_c6_f0.10 missing (groups "B"), f0 present -> a's f0 file, reused
#  13. a, null_f0 missing, f0 present      -> error "Missing method result for group A" (no f0 reuse)
#  14. a2, null_f0 file present            -> its own file, not reused
# Output: results/checks/04p_method_file_guard/seed<k>.csv; exits 1 on any failure.
#
#   docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -e SEED=2 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.3 Rscript analysis/checks/04p_method_file_guard_check.R

source("analysis/sim_helpers.R")
source("analysis/04_de_helpers.R")
source("analysis/04_method_helpers.R")
check_root()
seed <- as.integer(Sys.getenv("SEED", "2"))
plan <- readRDS(plan_file(seed))
b <- plan$group_B[1]
a <- plan$group_A[1]
a2 <- plan$group_A[2]
root <- file.path(tempdir(), "methods")
touch <- function(sc, s) {
  dir.create(file.path(root, sc), recursive = TRUE, showWarnings = FALSE)
  saveRDS(list(stand_in = TRUE), file.path(root, sc, sprintf("sample%d.rds", s)))
}
path <- function(sc, s) file.path(root, sc, sprintf("sample%d.rds", s))
touch("f0", a); touch("f0", b); touch("c6_f0.10", b)   # a: f0 only; b: f0 + scenario
touch("c6_f0.10", a2); touch("f0", a2)                 # a2: both
# (group A sample plan$group_A[3]: nothing; group B sample plan$group_B[2]: f0 only)
a3 <- plan$group_A[3]
b2 <- plan$group_B[2]
touch("f0", b2)
touch("eq_c6_f0.05", a2)
touch("null_f0", a2)

try_mf <- function(sc, s) tryCatch(method_file(root, sc, s, plan$group_B), error = function(e) conditionMessage(e))
cases <- list(
  list(id = 1, what = sprintf("group B %d, scenario file present", b), r = try_mf("c6_f0.10", b),
       ok = function(r) is.list(r) && identical(r$path, path("c6_f0.10", b)) && !r$reused),
  list(id = 2, what = sprintf("group B %d, scenario c1_f0.02 missing (its f0 exists)", b),
       r = try_mf("c1_f0.02", b), ok = function(r) is.character(r) && grepl("^Missing method result for group B", r)),
  list(id = 3, what = sprintf("group A %d, scenario missing, f0 present", a), r = try_mf("c6_f0.10", a),
       ok = function(r) is.list(r) && identical(r$path, path("f0", a)) && r$reused),
  list(id = 4, what = sprintf("group A %d, scenario file present", a2), r = try_mf("c6_f0.10", a2),
       ok = function(r) is.list(r) && identical(r$path, path("c6_f0.10", a2)) && !r$reused),
  list(id = 5, what = sprintf("group A %d, scenario and f0 missing", a3), r = try_mf("c6_f0.10", a3),
       ok = function(r) is.character(r) && grepl("^Missing f0 method result for group A", r)),
  list(id = 6, what = sprintf("f0 missing (group A %d)", a3), r = try_mf("f0", a3),
       ok = function(r) is.character(r) && grepl("^Missing f0 method result", r)),
  list(id = 7, what = sprintf("group B %d, scenario missing although its f0 exists", b2), r = try_mf("c6_f0.10", b2),
       ok = function(r) is.character(r) && grepl("^Missing method result for group B", r)),
  list(id = 8, what = "unknown scenario name", r = try_mf("c9_f0.99", a),
       ok = function(r) is.character(r) && grepl("Unknown scenario", r)),
  list(id = 9, what = sprintf("group A %d, eq_c6_f0.05 (both) missing, f0 present", a), r = try_mf("eq_c6_f0.05", a),
       ok = function(r) is.character(r) && grepl("^Missing method result for group A .*no f0 reuse", r)),
  list(id = 10, what = sprintf("group A %d, eq_c6_f0.05 (both) file present", a2), r = try_mf("eq_c6_f0.05", a2),
       ok = function(r) is.list(r) && identical(r$path, path("eq_c6_f0.05", a2)) && !r$reused),
  list(id = 11, what = sprintf("group B %d, eq_c6_f0.05 (both) missing", b), r = try_mf("eq_c6_f0.05", b),
       ok = function(r) is.character(r) && grepl("^Missing method result for group B", r)),
  list(id = 12, what = sprintf("group A %d, mm_w0.00_c6_f0.10 (groups B) missing, f0 present", a),
       r = try_mf("mm_w0.00_c6_f0.10", a), ok = function(r) is.list(r) && identical(r$path, path("f0", a)) && r$reused),
  list(id = 13, what = sprintf("group A %d, null_f0 missing, f0 present", a), r = try_mf("null_f0", a),
       ok = function(r) is.character(r) && grepl("^Missing method result for group A .*no f0 reuse", r)),
  list(id = 14, what = sprintf("group A %d, null_f0 file present", a2), r = try_mf("null_f0", a2),
       ok = function(r) is.list(r) && identical(r$path, path("null_f0", a2)) && !r$reused))
res <- do.call(rbind, lapply(cases, function(x) data.frame(
  seed = seed, case = x$id, what = x$what,
  result = if (is.list(x$r)) sprintf("path %s (reused %s)", sub(paste0(root, "/"), "", x$r$path), x$r$reused) else paste("error:", x$r),
  pass = isTRUE(x$ok(x$r)), stringsAsFactors = FALSE)))
unlink(root, recursive = TRUE)
out_dir <- "results/checks/04p_method_file_guard"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(res, file.path(out_dir, sprintf("seed%d.csv", seed)), row.names = FALSE)
print(res, row.names = FALSE)
if (!all(res$pass)) quit(save = "no", status = 1)
cat("All cases pass.\nDone.\n")
