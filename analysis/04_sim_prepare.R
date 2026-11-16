# 04_sim_prepare.R
# Phase 4, Step 4.2 (docs/phase4_design.md v4): native base data for the
# simulation, from cached files only (04j showed the raw cell columns equal
# the processed counts in all 11 samples).
#
# SAMPLE=<N> (one sample per R process) writes
#   data/intermediate/04_base/sample<N>.rds:
#     cells    genes x all colData cells (doublets / stripped included: they
#              are called cells and stay cells), columns = barcodes
#     noncell  genes x non-cell barcodes with > 0 UMIs
#     cell_meta  barcode, celltype, clean, L (native library)
#     window   empty-droplet peak (04e rule): lo, hi, t, n in window
#     med_L    median native library of clean cells
#   data/intermediate/04_base/sample<N>_vectors.rds (small): soup_peak (base
#     soup s_j counts from the peak window), ery (erythroid counts), types
#     (tested-type pseudo-bulk counts), types_L, t, med_L.
#   Stops if t or the window differ from check 04e.
# SAMPLE=shared (after all 11) writes data/intermediate/04_base/shared.rds:
#   genes (ENSEMBL, symbol), e (pooled erythroid profile), p_T and
#   "expressed" per tested type (mean CPM >= 10 over the 11 pseudo-bulks and
#   edgeR::filterByExpr), sample metadata, and the 36 balanced splits (must
#   be 36, and equal to check 04c's batch-balanced splits).
#
# Run from the project root:
#   for s in 16 33 34 35 24 25 28 17 29 36 37 shared; do
#     docker run --rm --name ambient-sim --memory=10g --memory-swap=10g \
#       --user "$(id -u):$(id -g)" -e HOME=/tmp \
#       -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache -e SAMPLE=$s \
#       -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#       ambient-r:0.2 Rscript analysis/04_sim_prepare.R
#   done

source("analysis/sim_helpers.R")
check_root()
if (!nzchar(Sys.getenv("EXPERIMENT_HUB_CACHE"))) {
  stop("Set EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache (docker run -e ...).")
}
suppressPackageStartupMessages({
  library(Matrix)
  library(scuttle)
})
dir.create(SIM$base_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(SIM$res_dir, "base"), recursive = TRUE, showWarnings = FALSE)
arg <- Sys.getenv("SAMPLE")

# ---- Shared mode ----------------------------------------------------------------
if (arg == "shared") {
  vf <- vapply(SIM$samples, vectors_file, "")
  if (!all(file.exists(vf))) stop("Missing: ", paste(vf[!file.exists(vf)], collapse = ", "))
  v <- setNames(lapply(vf, readRDS), SIM$samples)
  rd <- as.data.frame(atlas_hub_get("rowdata.rds"))
  genes <- data.frame(ensembl = rd$ENSEMBL, symbol = uniquifyFeatureNames(rd$ENSEMBL, rd$SYMBOL))
  e_counts <- Reduce(`+`, lapply(v, `[[`, "ery"))
  e <- e_counts / sum(e_counts)
  types <- lapply(SIM$tested, function(ct) {
    pb <- sapply(v, function(x) x$types[[ct]])
    cpm <- t(t(pb) / colSums(pb)) * 1e6
    expressed <- rowMeans(cpm) >= SIM$cpm_min & edgeR::filterByExpr(edgeR::DGEList(pb))
    list(pb = pb, p_T = rowSums(pb) / sum(pb), expressed = unname(expressed), lib = colSums(pb))
  })
  names(types) <- SIM$tested
  meta <- do.call(rbind, lapply(v, `[[`, "meta"))
  meta <- meta[match(SIM$samples, meta$sample), ]
  splits <- balanced_splits(meta)
  if (length(splits) != 36) stop("Expected 36 balanced splits, found ", length(splits))
  c04 <- "results/checks/04c_design_rank/splits_primary.csv"
  if (file.exists(c04)) {
    sp <- read.csv(c04, stringsAsFactors = FALSE)
    sp <- sp[sp$batch_balanced, ]
    key <- function(x) paste(sort(as.integer(x)), collapse = ",")
    ours <- sort(vapply(splits, key, ""))
    theirs <- sort(c(vapply(strsplit(sp$group_A, ","), key, ""), vapply(strsplit(sp$group_B, ","), key, "")))
    if (!all(ours %in% theirs)) stop("Splits differ from check 04c.")
  }
  shared <- list(genes = genes, e = e, types = types, meta = meta, splits = splits,
                 t = vapply(v, `[[`, 0, "t"), med_L = vapply(v, `[[`, 0, "med_L"),
                 soup_peak = lapply(v, `[[`, "soup_peak"))
  saveRDS(shared, shared_file())
  summ <- data.frame(meta, t = shared$t, med_L = shared$med_L)
  write.csv(summ, file.path(SIM$res_dir, "base", "samples.csv"), row.names = FALSE)
  cat("Shared: ", nrow(genes), " genes; erythroid Hb share ",
      sprintf("%.1f%%", 100 * sum(e[grepl("^Hb[ab]-", genes$symbol)])), "; splits ", length(splits), "\n", sep = "")
  for (ct in SIM$tested) cat(sprintf("  %s: %d expressed genes\n", ct, sum(types[[ct]]$expressed)))
  print(summ, row.names = FALSE)
  cat("Done.\n")
  quit(save = "no")
}

# ---- Per-sample mode --------------------------------------------------------------
s <- suppressWarnings(as.integer(arg))
if (is.na(s) || !(s %in% SIM$samples)) stop("Set SAMPLE to one of ", paste(SIM$samples, collapse = ", "), " or shared.")
t0 <- Sys.time()
cd <- as.data.frame(atlas_hub_get(sprintf("coldata-sample%d.rds", s)))
rd <- as.data.frame(atlas_hub_get("rowdata.rds"))
raw <- as(atlas_hub_get(sprintf("counts-raw-sample%d.rds", s)), "CsparseMatrix")
if (nrow(raw) != nrow(rd)) stop("raw rows != rowdata rows")
dimnames(raw) <- list(NULL, colnames(raw))
n <- colSums(raw)
is_cell <- colnames(raw) %in% cd$barcode
if (sum(is_cell) != nrow(cd)) stop("colData barcodes missing from the raw matrix")
cells <- raw[, cd$barcode]
noncell <- raw[, !is_cell & n > 0]
rm(raw)
n_noncell <- colSums(noncell)

ct <- as.character(cd$celltype)
clean <- !(is.na(ct) | ct %in% c("Doublet", "Stripped") |
             (as.logical(cd$doublet) %in% TRUE) | (as.logical(cd$stripped) %in% TRUE))
cell_meta <- data.frame(barcode = cd$barcode, celltype = ct, clean = clean, L = colSums(cells),
                        stringsAsFactors = FALSE)
win <- empty_window(n_noncell)
med_L <- median(cell_meta$L[clean])

# Must reproduce check 04e (same rule, same data).
c04e <- sprintf("results/checks/04e_empty_droplet_rho/atlas_sample%d.csv", s)
if (file.exists(c04e)) {
  ref <- read.csv(c04e)
  if (!isTRUE(all.equal(c(win$lo, win$hi, win$t, med_L), c(ref$win_lo, ref$win_hi, ref$t_typical, ref$lib_median))))
    stop("Window / t / median library differ from check 04e for sample ", s)
}

sum_cols <- function(sel) as.vector(cells %*% as.numeric(sel))
vectors <- list(
  sample = s, t = win$t, med_L = med_L,
  soup_peak = as.vector(noncell %*% as.numeric(win$in_window)),
  ery = sum_cols(clean & ct %in% SIM$ery),
  types = setNames(lapply(SIM$tested, function(x) sum_cols(clean & ct == x)), SIM$tested),
  meta = data.frame(sample = s, stage = unique(as.character(cd$stage)), pool = unique(cd$pool),
                    seq_batch = unique(cd$sequencing.batch), cells = nrow(cd), clean = sum(clean),
                    noncell = ncol(noncell), win_lo = win$lo, win_hi = win$hi, t = win$t, med_L = med_L))
if (nrow(vectors$meta) != 1) stop("Sample ", s, " has more than one stage / pool / batch")
saveRDS(list(cells = cells, noncell = noncell, cell_meta = cell_meta,
             window = win[c("mode", "lo", "hi", "t")], med_L = med_L),
        base_file(s))
saveRDS(vectors, vectors_file(s))
cat(sprintf("Sample %d: %d cells (%d clean), %d non-cell barcodes; window %d-%d, t = %g, median L = %g; %d s\n",
            s, nrow(cd), sum(clean), ncol(noncell), win$lo, win$hi, win$t, med_L,
            round(as.numeric(difftime(Sys.time(), t0, units = "secs")))))
cat("Done.\n")
