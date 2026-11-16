# 05a_tal1_inputs_check.R
# Phase 5 feasibility check 5 (docs/phase5_design.md, DRAFT; 2026-10-23;
# read-only). What exists for the Tal1 real-data check (Tier 3 face
# validity): the Phase 2 / 3 files, their contents, and whether the raw
# droplets (needed for empty-droplet profiles, soup range and S1-S5) are in
# the local ExperimentHub cache. Nothing is computed beyond listing.
# Output: results/checks/05a_tal1/summary.txt
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.4 Rscript analysis/checks/05a_tal1_inputs_check.R

if (!file.exists(".project-root")) stop("Run this script from the project root.")
options(width = 200)
od <- "results/checks/05a_tal1"
dir.create(od, recursive = TRUE, showWarnings = FALSE)
txt <- character()
add <- function(x) { txt <<- c(txt, x); cat(x, sep = "\n") }
st <- function(x) capture.output(str(x, max.level = 1, give.attr = FALSE, list.len = 30))

files <- list.files(c("data/intermediate/03_soupx", "results/02_osca", "results/03_soupx", "results/checks/04zp_tal1_posterior"),
                    full.names = TRUE)
add(c("## Files", sprintf("%-60s %8.1f MB", files, file.size(files) / 2^20)))

f <- readRDS("data/intermediate/03_soupx/sample1_filtered.rds")
add(c("", "## sample1_filtered.rds", st(f), "meta columns:", paste(names(f$meta), collapse = ", ")))
for (s in 1:4) {
  g <- readRDS(sprintf("data/intermediate/03_soupx/sample%d_filtered.rds", s))
  add(sprintf("sample %d: %d genes x %d cells; celltype.mapped labels: %d distinct", s, nrow(g$toc), ncol(g$toc),
              length(unique(g$meta$celltype.mapped))))
  rm(g); invisible(gc())
}
rm(f); invisible(gc())
a <- readRDS("data/intermediate/03_soupx/sample1_soupx_auto.rds")
add(c("", "## sample1_soupx_auto.rds", st(a))); rm(a); invisible(gc())
add(c("", "## results/03_soupx/contamination_fraction.csv", capture.output(print(read.csv("results/03_soupx/contamination_fraction.csv")))))

eh <- suppressMessages(ExperimentHub::ExperimentHub(localHub = TRUE))
q <- AnnotationHub::query(eh, c("MouseGastrulationData", "tal1"))
add(c("", "## Local ExperimentHub cache: Tal1 records", capture.output(print(data.frame(id = names(q), path = q$rdatapath)))))
writeLines(txt, file.path(od, "summary.txt"))
cat("Done.\n")
