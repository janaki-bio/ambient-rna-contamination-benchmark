# 04d_atlas_soup_hb_check.R
# Phase 4, Step 4.1: is erythroid a sensible "lysed" cell type for the base
# dataset (atlas E8.0 + E8.25 + E8.5)? Per sample: hemoglobin (Hb, symbols
# ^Hb[ab]-, as in Phase 3) share of the native ambient (soup) profile, and
# for comparison the Hb share of all clean cells, of erythroid cells
# (Erythroid1/2/3) and of non-erythroid cells, plus erythroid cell counts.
# Soup profile: soup_profile() from analysis/soupx_helpers.R (droplets with
# 0 < UMIs < 100, SoupX default). Also: the erythroid profile's top genes, to
# judge what a lysed-erythroid extra soup would add.
#
# One sample per R process (raw droplet matrix, ~500-600k droplets). Cached
# files only (ExperimentHub localHub): raw matrix, colData, atlas rowdata;
# cell profiles are the raw columns of the colData barcodes. Where processed
# counts are cached, they are checked equal to those raw columns.
# Run from the project root, one call per sample, then SAMPLE=summary:
#   for s in 16 33 34 35 24 25 28 17 29 36 37 summary; do
#     docker run --rm --name ambient-04d --memory=10g --memory-swap=10g \
#       --user "$(id -u):$(id -g)" -e HOME=/tmp \
#       -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache -e SAMPLE=$s \
#       -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#       ambient-r:0.2 Rscript analysis/checks/04d_atlas_soup_hb_check.R
#   done
#
# Output: results/checks/04d_atlas_soup_hb/ (sample<N>.csv, sample<N>_ery_top.csv,
# summary.txt, soup_hb.csv)

if (!file.exists(".project-root")) {
  stop("Run this script from the project root.")
}
out_dir <- "results/checks/04d_atlas_soup_hb"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
samples_set <- c(16, 33, 34, 35, 24, 25, 28, 17, 29, 36, 37)
arg <- Sys.getenv("SAMPLE")

# ---- Summary mode: combine per-sample files --------------------------------
if (arg == "summary") {
  files <- file.path(out_dir, paste0("sample", samples_set, ".csv"))
  if (!all(file.exists(files))) stop("Missing: ", paste(files[!file.exists(files)], collapse = ", "))
  tab <- do.call(rbind, lapply(files, read.csv, stringsAsFactors = FALSE))
  write.csv(tab, file.path(out_dir, "soup_hb.csv"), row.names = FALSE)
  pct <- function(x) sprintf("%.2f%%", 100 * x)
  show <- data.frame(sample = tab$sample, stage = tab$stage,
                     droplets = tab$droplets, soup_droplets = tab$soup_droplets,
                     soup_umis = tab$soup_umis, soup_hb = pct(tab$soup_hb_frac),
                     cells_hb = pct(tab$cells_hb_frac), ery_cells = tab$ery_cells,
                     ery_share = pct(tab$ery_cells / tab$cells_clean),
                     ery_hb = pct(tab$ery_hb_frac), nonery_hb = pct(tab$nonery_hb_frac),
                     ery_umi_share = pct(tab$ery_umis / tab$cells_umis),
                     processed_match = tab$processed_match)
  txt <- c(paste0("# 04d atlas soup Hb check (", format(Sys.time(), tz = "UTC"), " UTC)"),
           "Hb genes: symbols ^Hb[ab]-. Soup = droplets with 0 < UMIs < 100.",
           "soup_hb = Hb share of soup UMIs; cells_hb / ery_hb / nonery_hb = Hb share of UMIs in",
           "clean cells / erythroid cells / non-erythroid clean cells; ery_umi_share = erythroid",
           "share of clean-cell UMIs. processed_match: raw cell columns == processed counts",
           "(NA = processed counts not cached, not checked).", "",
           capture.output(print(show, row.names = FALSE)), "",
           "Erythroid profile, top 10 genes per sample (share of erythroid UMIs):")
  for (s in samples_set) {
    top <- read.csv(file.path(out_dir, paste0("sample", s, "_ery_top.csv")), stringsAsFactors = FALSE)
    txt <- c(txt, paste0("  ", s, " (", tab$stage[tab$sample == s], "): ",
                         paste0(top$gene[1:10], " ", sprintf("%.1f%%", 100 * top$share[1:10]),
                                collapse = ", ")))
  }
  txt <- c(txt, "", "Done.")
  writeLines(txt, file.path(out_dir, "summary.txt"))
  cat(txt, sep = "\n")
  quit(save = "no")
}

# ---- Per-sample mode -------------------------------------------------------
s <- suppressWarnings(as.integer(arg))
if (is.na(s) || !(s %in% samples_set)) stop("Set SAMPLE to one of ", paste(samples_set, collapse = ", "), " or summary.")
if (!nzchar(Sys.getenv("EXPERIMENT_HUB_CACHE"))) {
  stop("Set EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache ",
       "(docker run -e ...) so the cached raw files are used.")
}
suppressPackageStartupMessages({
  library(ExperimentHub)
  library(scuttle)
})
source("analysis/soupx_helpers.R")

# Cached files only (localHub): raw matrix, per-sample colData and the
# atlas rowdata. The raw .rds has no row names; EmbryoAtlasData() attaches
# rowdata by position (29,452 rows in both), so we do the same.
eh <- ExperimentHub(localHub = TRUE)
q <- query(eh, c("MouseGastrulationData", "atlas"))
hub_id <- function(file) {
  hit <- names(q)[q$rdatapath == paste0("MouseGastrulationData/atlas/1.0.0/", file)]
  if (length(hit) != 1) stop(file, " is not cached; this check does not download.")
  hit
}

t0 <- Sys.time()
cd <- as.data.frame(eh[[hub_id(paste0("coldata-sample", s, ".rds"))]])
rd <- as.data.frame(eh[[hub_id("rowdata.rds")]])
genes <- uniquifyFeatureNames(rd$ENSEMBL, rd$SYMBOL)
tod <- as(eh[[hub_id(paste0("counts-raw-sample", s, ".rds"))]], "CsparseMatrix")
if (nrow(tod) != length(genes)) stop("raw rows (", nrow(tod), ") != rowdata rows (", length(genes), ")")
rownames(tod) <- genes
if (!all(cd$barcode %in% colnames(tod))) stop("colData barcodes missing from the raw matrix")

# Clean cells: not flagged doublet / stripped, cell type assigned (as 04a,
# which also drops NA cell types from its cell-type counts).
ct <- as.character(cd$celltype)
bad <- is.na(ct) | ct %in% c("Doublet", "Stripped") |
  (as.logical(cd$doublet) %in% TRUE) | (as.logical(cd$stripped) %in% TRUE)
stage <- unique(as.character(cd$stage))

# Validation where the processed counts happen to be cached (samples 16, 33):
# raw columns for the cell barcodes must equal the processed counts.
proc_file <- paste0("MouseGastrulationData/atlas/1.0.0/counts-processed-sample", s, ".rds")
proc_check <- NA
if (proc_file %in% q$rdatapath) {
  proc <- eh[[names(q)[q$rdatapath == proc_file]]]
  a <- tod[, cd$barcode]
  proc_check <- identical(dim(a), dim(proc)) && sum(abs(a - unname(as(proc, "CsparseMatrix")))) == 0
  cat("Validation: raw cell columns == processed counts:", proc_check, "\n")
  rm(proc, a)
}

toc <- tod[, cd$barcode[!bad]]
ct <- ct[!bad]
hb <- grep("^Hb[ab]-", genes, value = TRUE)
is_ery <- ct %in% c("Erythroid1", "Erythroid2", "Erythroid3")
ery_g <- Matrix::rowSums(toc[, is_ery, drop = FALSE])
non_g <- Matrix::rowSums(toc[, !is_ery, drop = FALSE])
all_g <- ery_g + non_g
ery_top <- sort(ery_g / sum(ery_g), decreasing = TRUE)[1:25]
write.csv(data.frame(gene = names(ery_top), share = unname(ery_top)),
          file.path(out_dir, paste0("sample", s, "_ery_top.csv")), row.names = FALSE)
rm(toc)

# Soup: one-pass profile over all raw droplets (0 < UMIs < 100).
soup <- soup_profile(tod)
n_drop <- ncol(tod)
rm(tod)
prof <- soup$profile
in_range <- soup$nDropUMIs > 0 & soup$nDropUMIs < 100

res <- data.frame(
  sample = s, stage = paste(stage, collapse = "|"),
  droplets = n_drop, soup_droplets = sum(in_range), soup_umis = sum(prof$counts),
  hb_genes = length(hb), soup_hb_umis = sum(prof[hb, "counts"]),
  soup_hb_frac = sum(prof[hb, "est"]),
  cells_clean = length(ct), cells_umis = sum(all_g), cells_hb_frac = sum(all_g[hb]) / sum(all_g),
  ery_cells = sum(is_ery), ery_umis = sum(ery_g), ery_hb_frac = sum(ery_g[hb]) / sum(ery_g),
  nonery_hb_frac = sum(non_g[hb]) / sum(non_g),
  processed_match = proc_check,
  seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs"))))
write.csv(res, file.path(out_dir, paste0("sample", s, ".csv")), row.names = FALSE)
print(res, row.names = FALSE)
cat("Done.\n")
