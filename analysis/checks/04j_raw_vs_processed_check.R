# 04j_raw_vs_processed_check.R
# Phase 4, Step 4.2 (docs/phase4_design.md, sections 2 and 9): the
# simulation builds cells from the raw droplet matrix (columns of the
# colData cell barcodes, genes by position from the atlas rowdata). Check
# that these equal the processed counts in all 11 base samples. Any
# mismatch stops Step 4.2.
#
# Per sample: processed counts (downloaded if not cached; the 9 missing
# files, ~0.4 GB, are approved), colData, rowdata and raw matrix.
# Pass criteria (all required):
#   - dimensions: processed = rowdata genes x colData cells, and the raw
#     matrix has the same number of genes;
#   - raw[, colData$barcode] equals the processed counts exactly (sum of
#     absolute differences 0) with the same number of non-zeros;
#   - same gene metadata for raw and processed:
#     (a) MouseGastrulationData's loader (.getRNAseqData) attaches
#         rd = "rowdata" in both its "raw" and "processed" branches and no
#         other gene metadata (source check);
#     (b) the hub holds exactly one atlas rowdata.rds (1.0.0), so both
#         resolve to the same file;
#     (c) runtime: the package's own raw object
#         (EmbryoAtlasData(type = "raw")) has row names identical, in order,
#         to rowdata.rds ENSEMBL.
# Gene and cell order: the raw and processed .rds files carry no row or
# column names (the package attaches rowdata / colData by position); then
# order is recorded as "by position" and the dimension check applies. If
# names are present they must match.
# Downloads use ExperimentHub::cache() explicitly (docs/decision_log.md, 2026-09-28), with retries
# after 10, 30 and 60 s, as in 04a.
#
# One sample per R process, then SAMPLE=summary:
#   for s in 16 33 34 35 24 25 28 17 29 36 37 summary; do
#     docker run --rm --name ambient-04j --memory=10g --memory-swap=10g \
#       --user "$(id -u):$(id -g)" -e HOME=/tmp \
#       -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache -e SAMPLE=$s \
#       -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#       ambient-r:0.2 Rscript analysis/checks/04j_raw_vs_processed_check.R
#   done
#
# Output: results/checks/04j_raw_vs_processed/ (sample<N>.csv,
# raw_vs_processed.csv, summary.txt)

if (!file.exists(".project-root")) {
  stop("Run this script from the project root.")
}
if (!nzchar(Sys.getenv("EXPERIMENT_HUB_CACHE"))) {
  stop("Set EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache (docker run -e ...).")
}
out_dir <- "results/checks/04j_raw_vs_processed"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
samples_set <- c(16, 33, 34, 35, 24, 25, 28, 17, 29, 36, 37)
arg <- Sys.getenv("SAMPLE")

# ---- Summary mode -----------------------------------------------------------
if (arg == "summary") {
  files <- file.path(out_dir, paste0("sample", samples_set, ".csv"))
  if (!all(file.exists(files))) stop("Missing: ", paste(files[!file.exists(files)], collapse = ", "))
  tab <- do.call(rbind, lapply(files, read.csv, stringsAsFactors = FALSE))
  write.csv(tab, file.path(out_dir, "raw_vs_processed.csv"), row.names = FALSE)
  all_ok <- all(tab$all_ok)
  txt <- c(paste0("# 04j raw vs processed check (", format(Sys.time(), tz = "UTC"), " UTC)"), "",
           capture.output(print(tab, row.names = FALSE)), "",
           if (all_ok) "All 11 samples: raw cell columns equal the processed counts." else
             "MISMATCH in at least one sample; Step 4.2 stops here.", "Done.")
  writeLines(txt, file.path(out_dir, "summary.txt"))
  cat(txt, sep = "\n")
  if (!all_ok) quit(save = "no", status = 1)
  quit(save = "no")
}

# ---- Per-sample mode ----------------------------------------------------------
s <- suppressWarnings(as.integer(arg))
if (is.na(s) || !(s %in% samples_set)) stop("Set SAMPLE to one of ", paste(samples_set, collapse = ", "), " or summary.")
suppressPackageStartupMessages({
  library(ExperimentHub)
  library(MouseGastrulationData)
})
setExperimentHubOption("ASK", FALSE)
eh <- ExperimentHub()
q <- query(eh, c("MouseGastrulationData", "atlas"))
hub_id <- function(file) {
  hit <- names(q)[q$rdatapath == paste0("MouseGastrulationData/atlas/1.0.0/", file)]
  if (length(hit) != 1) stop(file, ": expected 1 hub resource, found ", length(hit))
  hit
}
# Load, downloading if needed: ExperimentHub::cache() explicitly (Biobase
# masks cache()), retried after 10, 30 and 60 s; stop if all retries fail.
hub_load <- function(file) {
  id <- hub_id(file)
  path <- NULL
  last_err <- ""
  for (wait in c(0, 10, 30, 60)) {
    if (wait > 0) {
      message(sprintf("Download of %s (%s) failed (%s); retrying in %d s", id, file, last_err, wait))
      Sys.sleep(wait)
    }
    path <- tryCatch(unname(ExperimentHub::cache(eh[id])),
                     error = function(e) { last_err <<- conditionMessage(e); NULL })
    if (!is.null(path)) break
  }
  if (is.null(path)) stop("Download of ", id, " (", file, ") failed after 3 retries: ", last_err)
  if (!file.exists(path)) stop("cache() did not return a file for ", id, ": ", path)
  readRDS(path)
}

# (a) Package source: both loader branches use rd = "rowdata", nothing else.
src <- paste(deparse(get(".getRNAseqData", asNamespace("MouseGastrulationData"))), collapse = " ")
rd_args <- regmatches(src, gregexpr("rd = \"[^\"]*\"", src))[[1]]
src_ok <- length(rd_args) == 2 && all(rd_args == "rd = \"rowdata\"") &&
  grepl("type == \"processed\"", src) && grepl("type == \"raw\"", src)
# (b) Exactly one atlas rowdata.rds on the hub.
rd_files <- q$rdatapath[grepl("^MouseGastrulationData/atlas/[^/]+/rowdata\\.rds$", q$rdatapath)]
hub_rd_ok <- identical(rd_files, "MouseGastrulationData/atlas/1.0.0/rowdata.rds")

t0 <- Sys.time()
was_cached <- hub_id(sprintf("counts-processed-sample%d.rds", s)) %in% names(ExperimentHub(localHub = TRUE))
proc <- hub_load(sprintf("counts-processed-sample%d.rds", s))
cd <- as.data.frame(hub_load(sprintf("coldata-sample%d.rds", s)))
rd <- as.data.frame(hub_load("rowdata.rds"))
raw <- hub_load(sprintf("counts-raw-sample%d.rds", s))
# (c) Runtime: the package's raw object takes its gene IDs from the same
# rowdata, in the same order (raw file and rowdata are cached by now).
raw_sce_genes <- rownames(EmbryoAtlasData(type = "raw", samples = s)[[1]])
pkg_raw_genes_ok <- identical(as.character(raw_sce_genes), as.character(rd$ENSEMBL))
same_gene_meta <- src_ok && hub_rd_ok && pkg_raw_genes_ok

proc <- as(proc, "CsparseMatrix")
order_check <- function(nm, ref) {
  if (is.null(nm)) "by position" else if (identical(as.character(nm), as.character(ref))) "names match" else "MISMATCH"
}
gene_order <- order_check(rownames(proc), rd$ENSEMBL)
col_order <- order_check(colnames(proc), if ("cell" %in% names(cd)) cd$cell else cd$barcode)
dims_ok <- identical(dim(proc), c(nrow(rd), nrow(cd))) && nrow(raw) == nrow(rd)
bc_ok <- all(cd$barcode %in% colnames(raw))
a <- as(raw[, cd$barcode], "CsparseMatrix")
rm(raw)
dimnames(a) <- NULL
p <- proc
dimnames(p) <- NULL
abs_diff <- if (identical(dim(a), dim(p))) sum(abs(a - p)) else NA
nnz_ok <- length(a@x) == length(p@x)
all_ok <- dims_ok && gene_order != "MISMATCH" && col_order != "MISMATCH" && bc_ok &&
  isTRUE(abs_diff == 0) && nnz_ok && same_gene_meta

res <- data.frame(sample = s, processed_was_cached = was_cached,
                  genes = nrow(p), cells = ncol(p), nnz = length(p@x),
                  dims_ok = dims_ok, gene_order = gene_order, col_order = col_order,
                  loader_rowdata_both = src_ok, one_rowdata_on_hub = hub_rd_ok,
                  pkg_raw_genes_eq_rowdata = pkg_raw_genes_ok,
                  barcodes_in_raw = bc_ok, abs_diff = abs_diff, nnz_equal = nnz_ok,
                  all_ok = all_ok,
                  seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs"))))
write.csv(res, file.path(out_dir, sprintf("sample%d.csv", s)), row.names = FALSE)
print(res, row.names = FALSE)
if (!all_ok) stop("Sample ", s, ": raw cell columns do not equal the processed counts.")
cat("Done.\n")
