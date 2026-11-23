# 04zi_step8_null_guard_controls.R
# Phase 4b step 8.1 (docs/decision_log.md, 2026-10-16): controls for 04b_null_de.R's
# pre-output guard (every non-failed method has all 40 split x type runs
# once; every run used the first run's sample (column) names). Evaluates
# the guard block exactly as it is in the script on synthetic run lists.
# Light; no data read, nothing written.
#   docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project:ro -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/checks/04zi_step8_null_guard_controls.R
if (!file.exists(".project-root")) stop("Run this script from the project root.")
src <- readLines("analysis/04b_null_de.R")
i0 <- grep("^# Guard before any output", src); i1 <- grep("^runs <- do.call\\(rbind, runs\\)", src) - 1
guard <- parse(text = src[i0:i1])
SIM <- list(tested = c("T1", "T2", "T3", "T4"))
splits <- lapply(1:10, function(i) list(split = i))
smp <- as.character(c(16, 17, 24, 25, 28, 29, 33, 34, 35, 36, 37))
mk <- function(ms) unlist(lapply(ms, function(m) unlist(lapply(1:10, function(s) lapply(SIM$tested, function(t)
  list(method = m, run = paste(s, t), cols = smp))), recursive = FALSE)), recursive = FALSE)
try_g <- function(name, pb_cols, methods, fails = list(), expect) {
  r <- tryCatch({ eval(guard, list2env(list(pb_cols = pb_cols, methods = methods, fails = fails, SIM = SIM, splits = splits))); "PASS" },
                error = function(e) paste("STOP:", conditionMessage(e)))
  cat(sprintf("%-28s expected %-4s got %s\n", name, expect, r))
}
M <- c("none", "osca_filter", "osca_subtract")
base <- mk(M)
try_g("complete", base, M, expect = "PASS")
x <- base; x[[45]] <- NULL; try_g("one run missing", x, M, expect = "STOP")
x <- base; x[[45]]$run <- x[[44]]$run; try_g("one run duplicated", x, M, expect = "STOP")
x <- base; x[[100]]$cols <- rev(smp); try_g("sample order swapped", x, M, expect = "STOP")
x <- base; x[[100]]$cols <- NULL; try_g("cols NULL (one run)", x, M, expect = "STOP")
x <- base; x[[1]]$cols <- NULL; try_g("cols NULL (first run)", x, M, expect = "STOP")
x <- mk(c("none", "osca_filter")); try_g("failed method skipped", x, M, fails = list(data.frame(method = "osca_subtract")), expect = "PASS")
try_g("method with no runs, not failed", x, M, expect = "STOP")
