# 04zk_m2_direction_combine.R
# Combines the per-seed outputs of analysis/checks/04zk_m2_direction_posthoc.R
# (m2_direction_seed<k>.csv, seeds 1-5, written into its OUTD folder) into
# results/04b_de/posthoc/m2_direction.csv: seeds in order, rows as written,
# one header. Stops unless all five seed files are present, have the same
# columns, each holds only its own seed, and together give 1,920 rows
# (5 seeds x 384, as in the original combined file; 2026-10-17).
#   IN_DIR (required): folder holding m2_direction_seed1.csv ... seed5.csv
#   OUT (optional): output file; default results/04b_de/posthoc/m2_direction.csv
# Run in the container from the project root (light; no 10 GiB-scale memory).

if (!file.exists(".project-root")) stop("Run this script from the project root.")
in_dir <- Sys.getenv("IN_DIR")
if (!nzchar(in_dir)) stop("Set IN_DIR to the folder with m2_direction_seed<k>.csv.")
out <- Sys.getenv("OUT", "results/04b_de/posthoc/m2_direction.csv")
files <- file.path(in_dir, sprintf("m2_direction_seed%d.csv", 1:5))
if (!all(file.exists(files))) stop("Missing: ", paste(files[!file.exists(files)], collapse = ", "))
tabs <- lapply(files, read.csv, stringsAsFactors = FALSE)
cols <- names(tabs[[1]])
if (!all(vapply(tabs, function(t) identical(names(t), cols), TRUE))) stop("Seed files have different columns.")
for (k in 1:5) if (!all(tabs[[k]]$seed == k)) stop("File for seed ", k, " holds other seeds.")
comb <- do.call(rbind, tabs)
if (nrow(comb) != 1920) stop("Expected 1,920 rows (5 seeds x 384), found ", nrow(comb))
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
write.csv(comb, out, row.names = FALSE)
cat(sprintf("Combined %d rows (%s) into %s\n", nrow(comb), paste(vapply(tabs, nrow, 0), collapse = " + "), out))
