# 00_check_environment.R
# Phase 1: confirm the ambient-r container has every package and record
# versions. Run from the project root inside the container:
#   docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.1 Rscript analysis/00_check_environment.R

if (!file.exists(".project-root")) {
  stop("Run this script from the project root.")
}

pkgs <- c("DropletUtils", "scran", "scuttle", "edgeR",
          "MouseGastrulationData", "muscat")

out_file <- file.path("results", "00_environment.txt")
dir.create(dirname(out_file), showWarnings = FALSE)
con <- file(out_file, open = "wt")
sink(con, split = TRUE)

cat("Environment check:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n")
cat("Bioconductor version:", as.character(BiocManager::version()), "\n\n")

failed <- character(0)
for (p in pkgs) {
  ok <- suppressPackageStartupMessages(
    requireNamespace(p, quietly = TRUE) &&
      require(p, character.only = TRUE, quietly = TRUE)
  )
  if (ok) {
    cat(sprintf("%-22s %s\n", p, as.character(packageVersion(p))))
  } else {
    cat(sprintf("%-22s FAILED TO LOAD\n", p))
    failed <- c(failed, p)
  }
}

cat("\n")
print(sessionInfo())

sink()
close(con)

if (length(failed) > 0) {
  stop("Packages failed to load: ", paste(failed, collapse = ", "))
}
message("Wrote ", out_file)
