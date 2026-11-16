# 04g_tail_vs_peak_check.R
# Phase 4, Step 4.1: do the low-count "tail" barcodes (non-cell, 1-10 UMIs)
# carry ambient RNA like the true empty droplets (the empty-droplet peak,
# 04e), or do they look like cells? Under the contamination model in
# docs/phase4_design.md (section 7), empty droplets move above the tools'
# soup ranges, so SoupX (0 < UMIs < 100) and OSCA (<= 100) profiles would
# come mostly from the tail.
#
# Per sample, four profiles (gene sums): tail (non-cell, 1 <= UMIs <= 10),
# peak (non-cell, inside the 04e window), soupx_range (all droplets with
# 0 < UMIs < 100, cells included as SoupX does; no cell has < 100), cells
# (clean cells pooled). Comparisons on genes with >= 50 UMIs in both tail and
# peak (same gene set for every comparison): Pearson correlation of
# log10(CPM + 1); and the mixing weight a in tail ~ a * peak + (1 - a) * cells
# (least squares on the proportion vectors, all genes, clipped to [0, 1]):
# a near 1 = soup-like, near 0 = cell-like. Also the Hb (^Hb[ab]-) and
# mitochondrial (^mt-) share of each profile.
#
# Cached files only. One sample per R process (needs 04e outputs), then
# SAMPLE=summary:
#   for s in 16 33 34 35 24 25 28 17 29 36 37 summary; do
#     docker run --rm --name ambient-04g --memory=10g --memory-swap=10g \
#       --user "$(id -u):$(id -g)" -e HOME=/tmp \
#       -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache -e SAMPLE=$s \
#       -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#       ambient-r:0.2 Rscript analysis/checks/04g_tail_vs_peak_check.R
#   done
#
# Output: results/checks/04g_tail_vs_peak/ (sample<N>.csv, tail_vs_peak.csv,
# summary.txt)

if (!file.exists(".project-root")) {
  stop("Run this script from the project root.")
}
out_dir <- "results/checks/04g_tail_vs_peak"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
samples_set <- c(16, 33, 34, 35, 24, 25, 28, 17, 29, 36, 37)
arg <- Sys.getenv("SAMPLE")

# ---- Summary mode -----------------------------------------------------------
if (arg == "summary") {
  files <- file.path(out_dir, paste0("sample", samples_set, ".csv"))
  if (!all(file.exists(files))) stop("Missing: ", paste(files[!file.exists(files)], collapse = ", "))
  tab <- do.call(rbind, lapply(files, read.csv, stringsAsFactors = FALSE))
  write.csv(tab, file.path(out_dir, "tail_vs_peak.csv"), row.names = FALSE)
  pct <- function(x) sprintf("%.2f%%", 100 * x)
  r3 <- function(x) sprintf("%.3f", x)
  show1 <- data.frame(sample = tab$sample, stage = tab$stage,
                      tail_bc = tab$tail_barcodes, tail_umis = tab$tail_umis,
                      peak_umis = tab$peak_umis, genes = tab$genes_compared,
                      r_tail_peak = r3(tab$r_tail_peak), r_tail_cells = r3(tab$r_tail_cells),
                      r_peak_cells = r3(tab$r_peak_cells), r_soupx_peak = r3(tab$r_soupx_peak),
                      a_tail = r3(tab$a_tail), a_soupx = r3(tab$a_soupx))
  show2 <- data.frame(sample = tab$sample,
                      hb_tail = pct(tab$hb_tail), hb_peak = pct(tab$hb_peak),
                      hb_soupx = pct(tab$hb_soupx), hb_cells = pct(tab$hb_cells),
                      mt_tail = pct(tab$mt_tail), mt_peak = pct(tab$mt_peak),
                      mt_soupx = pct(tab$mt_soupx), mt_cells = pct(tab$mt_cells))
  txt <- c(paste0("# 04g tail vs peak check (", format(Sys.time(), tz = "UTC"), " UTC)"),
           "tail = non-cell barcodes with 1-10 UMIs; peak = non-cell droplets in the 04e window;",
           "soupx = all droplets with 0 < UMIs < 100; cells = clean cells pooled.",
           "r_* = Pearson correlation of log10(CPM + 1) on genes with >= 50 UMIs in tail and peak;",
           "a_* = weight on peak in x ~ a * peak + (1 - a) * cells (1 = soup-like, 0 = cell-like).", "",
           capture.output(print(show1, row.names = FALSE)), "",
           "Hb and mitochondrial share of each profile:",
           capture.output(print(show2, row.names = FALSE)), "", "Done.")
  writeLines(txt, file.path(out_dir, "summary.txt"))
  cat(txt, sep = "\n")
  quit(save = "no")
}

# ---- Per-sample mode ----------------------------------------------------------
s <- suppressWarnings(as.integer(arg))
if (is.na(s) || !(s %in% samples_set)) stop("Set SAMPLE to one of ", paste(samples_set, collapse = ", "), " or summary.")
if (!nzchar(Sys.getenv("EXPERIMENT_HUB_CACHE"))) {
  stop("Set EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache (docker run -e ...).")
}
win_file <- sprintf("results/checks/04e_empty_droplet_rho/atlas_sample%d.csv", s)
if (!file.exists(win_file)) stop("Missing ", win_file, "; run 04e first.")
win <- read.csv(win_file)
suppressPackageStartupMessages({
  library(ExperimentHub)
  library(scuttle)
})
eh <- ExperimentHub(localHub = TRUE)
q <- query(eh, c("MouseGastrulationData", "atlas"))
hub_get <- function(file) {
  hit <- names(q)[q$rdatapath == paste0("MouseGastrulationData/atlas/1.0.0/", file)]
  if (length(hit) != 1) stop(file, " is not cached; this check does not download.")
  eh[[hit]]
}

t0 <- Sys.time()
cd <- as.data.frame(hub_get(sprintf("coldata-sample%d.rds", s)))
rd <- as.data.frame(hub_get("rowdata.rds"))
genes <- uniquifyFeatureNames(rd$ENSEMBL, rd$SYMBOL)
tod <- as(hub_get(sprintf("counts-raw-sample%d.rds", s)), "CsparseMatrix")
if (nrow(tod) != length(genes)) stop("raw rows != rowdata rows")
clean <- !(is.na(cd$celltype) | cd$celltype %in% c("Doublet", "Stripped") |
             (as.logical(cd$doublet) %in% TRUE) | (as.logical(cd$stripped) %in% TRUE))
n <- Matrix::colSums(tod)
is_cell <- colnames(tod) %in% cd$barcode
prof <- function(sel) as.vector(tod %*% as.numeric(sel))
tail_sel <- !is_cell & n >= 1 & n <= 10
p <- list(
  tail = prof(tail_sel),
  peak = prof(!is_cell & n >= win$win_lo & n <= win$win_hi),
  soupx = prof(n > 0 & n < 100),
  cells = prof(colnames(tod) %in% cd$barcode[clean]))
rm(tod)

norm <- function(x) x / sum(x)
lcpm <- function(x) log10(norm(x) * 1e6 + 1)
keep <- p$tail >= 50 & p$peak >= 50
r <- function(a, b) cor(lcpm(p[[a]])[keep], lcpm(p[[b]])[keep])
mix_a <- function(x) {   # weight on peak in norm(x) ~ a * peak + (1 - a) * cells
  d <- norm(p$peak) - norm(p$cells)
  min(1, max(0, sum((norm(p[[x]]) - norm(p$cells)) * d) / sum(d * d)))
}
share <- function(x, pat) sum(p[[x]][grepl(pat, genes)]) / sum(p[[x]])

res <- data.frame(
  sample = s, stage = paste(unique(as.character(cd$stage)), collapse = "|"),
  tail_barcodes = sum(tail_sel), tail_umis = sum(p$tail), peak_umis = sum(p$peak),
  genes_compared = sum(keep),
  r_tail_peak = r("tail", "peak"), r_tail_cells = r("tail", "cells"),
  r_peak_cells = r("peak", "cells"), r_soupx_peak = r("soupx", "peak"),
  a_tail = mix_a("tail"), a_soupx = mix_a("soupx"),
  hb_tail = share("tail", "^Hb[ab]-"), hb_peak = share("peak", "^Hb[ab]-"),
  hb_soupx = share("soupx", "^Hb[ab]-"), hb_cells = share("cells", "^Hb[ab]-"),
  mt_tail = share("tail", "^mt-"), mt_peak = share("peak", "^mt-"),
  mt_soupx = share("soupx", "^mt-"), mt_cells = share("cells", "^mt-"),
  seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs"))))
write.csv(res, file.path(out_dir, sprintf("sample%d.csv", s)), row.names = FALSE)
print(res, row.names = FALSE)
cat("Done.\n")
