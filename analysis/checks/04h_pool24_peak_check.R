# 04h_pool24_peak_check.R
# Phase 4, Step 4.1: is pool 24's empty-droplet peak (samples 33-35, ~500+
# UMIs per droplet, mt% close to its cells) ambient soup, or cell fragments /
# debris? Compared with the other 8 samples' peaks.
#
# Per sample (peak = non-cell droplets in the 04e window; cells = clean
# cells):
# 1. Profile level: correlation of log10(CPM + 1) between the peak and the
#    pooled cells (genes with >= 50 UMIs in the peak), mt, Hb and Malat1
#    (nuclear) shares, and cell-type marker enrichment: per cell type, the
#    peak's share of that type's markers (top 20 genes by specificity among
#    the sample's types with >= 20 cells) divided by the pooled cells' share.
#    A peak made of one cell type's fragments shows that type enriched; soup
#    follows the cell composition (ratios near 1 apart from leaky types).
# 2. Droplet level (the decisive test). Soup droplets are random draws from
#    one shared profile; fragments each carry one cell's content. For up to
#    5,000 peak droplets (seeded), LLR = max over cell types of the
#    multinomial log-likelihood under that type's profile minus the
#    log-likelihood under the pooled peak profile (top 3,000 peak genes plus
#    an "other" bin; type profiles shrunk 10% toward the peak profile).
#    Null: the same number of droplets drawn from the pooled peak profile
#    with the same UMI counts (soup). Positive control: clean cells
#    downsampled to the same UMI counts. Reported: share of droplets above
#    the null's 99th percentile, for peak droplets and for the control. A
#    "Stripped" profile (cells flagged as stripped nuclei) is included as a
#    candidate type if >= 20 such cells.
#
# Cached files only. One sample per R process (needs 04e outputs), then
# SAMPLE=summary:
#   for s in 16 33 34 35 24 25 28 17 29 36 37 summary; do
#     docker run --rm --name ambient-04h --memory=10g --memory-swap=10g \
#       --user "$(id -u):$(id -g)" -e HOME=/tmp \
#       -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache -e SAMPLE=$s \
#       -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#       ambient-r:0.2 Rscript analysis/checks/04h_pool24_peak_check.R
#   done
#
# Output: results/checks/04h_pool24_peak/ (sample<N>.csv,
# sample<N>_markers.csv, sample<N>_peak_profile.rds, peak_check.csv,
# summary.txt)

if (!file.exists(".project-root")) {
  stop("Run this script from the project root.")
}
out_dir <- "results/checks/04h_pool24_peak"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
samples_set <- c(16, 33, 34, 35, 24, 25, 28, 17, 29, 36, 37)
arg <- Sys.getenv("SAMPLE")
lcpm <- function(x) log10(x / sum(x) * 1e6 + 1)

# ---- Summary mode -----------------------------------------------------------
if (arg == "summary") {
  files <- file.path(out_dir, paste0("sample", samples_set, ".csv"))
  if (!all(file.exists(files))) stop("Missing: ", paste(files[!file.exists(files)], collapse = ", "))
  tab <- do.call(rbind, lapply(files, read.csv, stringsAsFactors = FALSE))
  write.csv(tab, file.path(out_dir, "peak_check.csv"), row.names = FALSE)
  # Peak-vs-peak correlations across samples (genes >= 50 UMIs in both).
  pk <- lapply(samples_set, function(s) readRDS(file.path(out_dir, sprintf("sample%d_peak_profile.rds", s))))
  names(pk) <- samples_set
  cm <- outer(seq_along(pk), seq_along(pk), Vectorize(function(i, j) {
    k <- pk[[i]] >= 50 & pk[[j]] >= 50
    cor(lcpm(pk[[i]])[k], lcpm(pk[[j]])[k])
  }))
  dimnames(cm) <- list(samples_set, samples_set)
  pool24 <- c("33", "34", "35")
  others <- setdiff(names(pk), pool24)
  mean_off <- function(rows, cols) {
    v <- cm[rows, cols, drop = FALSE]
    mean(v[outer(rows, cols, `!=`)])
  }
  pct <- function(x) sprintf("%.2f%%", 100 * x)
  r3 <- function(x) sprintf("%.3f", x)
  show <- data.frame(sample = tab$sample, stage = tab$stage, peak_med_umis = tab$peak_median_umis,
                     r_peak_cells = r3(tab$r_peak_cells),
                     mt_peak = pct(tab$mt_peak), mt_cells = pct(tab$mt_cells),
                     malat1_peak = pct(tab$malat1_peak), malat1_cells = pct(tab$malat1_cells),
                     llr_droplets = tab$llr_n, peak_above_null99 = pct(tab$peak_above_null99),
                     control_above_null99 = pct(tab$control_above_null99),
                     peak_llr_median = sprintf("%.1f", tab$peak_llr_median),
                     null_llr_median = sprintf("%.1f", tab$null_llr_median),
                     control_llr_median = sprintf("%.1f", tab$control_llr_median))
  txt <- c(paste0("# 04h pool 24 peak check (", format(Sys.time(), tz = "UTC"), " UTC)"),
           "peak = non-cell droplets in the 04e window; r = Pearson log10(CPM+1), genes >= 50 peak UMIs.",
           "Droplet LLR = best cell-type profile vs pooled peak profile (multinomial); null = droplets",
           "drawn from the pooled peak profile (soup); control = cells downsampled to the same UMIs.",
           "*_above_null99 = share of droplets above the null's 99th percentile (soup: ~1%).", "",
           capture.output(print(show, row.names = FALSE)), "",
           "Peak-vs-peak correlation (log10 CPM + 1):",
           capture.output(print(round(cm, 3))), "",
           sprintf("Mean within pool 24: %.3f; pool 24 vs others: %.3f; among others: %.3f",
                   mean_off(pool24, pool24), mean(cm[pool24, others]), mean_off(others, others)), "",
           "Cell-type marker enrichment in the peak (peak marker share / cells marker share), top 5 and bottom 3:")
  for (s in samples_set) {
    m <- read.csv(file.path(out_dir, sprintf("sample%d_markers.csv", s)), stringsAsFactors = FALSE)
    m <- m[order(-m$enrichment), ]
    fmt <- function(x) paste0(x$celltype, " ", sprintf("%.2f", x$enrichment), collapse = ", ")
    txt <- c(txt, paste0("  ", s, ": top ", fmt(head(m, 5)), " | bottom ", fmt(tail(m, 3))))
  }
  txt <- c(txt, "", "Done.")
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

set.seed(20261003 + s)
t0 <- Sys.time()
cd <- as.data.frame(hub_get(sprintf("coldata-sample%d.rds", s)))
rd <- as.data.frame(hub_get("rowdata.rds"))
genes <- uniquifyFeatureNames(rd$ENSEMBL, rd$SYMBOL)
tod <- as(hub_get(sprintf("counts-raw-sample%d.rds", s)), "CsparseMatrix")
if (nrow(tod) != length(genes)) stop("raw rows != rowdata rows")
rownames(tod) <- genes
n <- Matrix::colSums(tod)
is_cell <- colnames(tod) %in% cd$barcode
peak_bc <- colnames(tod)[!is_cell & n >= win$win_lo & n <= win$win_hi]

ct <- as.character(cd$celltype)
stripped <- as.logical(cd$stripped) %in% TRUE
clean <- !(is.na(ct) | ct %in% c("Doublet", "Stripped") | stripped | (as.logical(cd$doublet) %in% TRUE))
X_peak <- tod[, peak_bc]
X_cells <- tod[, cd$barcode[clean]]
ct_clean <- ct[clean]
X_strip <- tod[, cd$barcode[stripped], drop = FALSE]
rm(tod)

peak <- Matrix::rowSums(X_peak)
cells <- Matrix::rowSums(X_cells)
share <- function(x, sel) sum(x[sel]) / sum(x)
k50 <- peak >= 50

# Cell-type profiles (types with >= 20 clean cells), plus stripped nuclei.
tab_ct <- table(ct_clean)
types <- names(tab_ct)[tab_ct >= 20]
prof <- sapply(types, function(t) Matrix::rowSums(X_cells[, ct_clean == t, drop = FALSE]))
if (ncol(X_strip) >= 20) prof <- cbind(prof, Stripped = Matrix::rowSums(X_strip))

# Marker enrichment: top 20 genes per type by specificity (type CPM / mean
# CPM of the other types), among genes with >= 50 UMIs in that type.
cpm <- t(t(prof) / colSums(prof)) * 1e6
markers <- lapply(colnames(prof), function(t) {
  other <- rowMeans(cpm[, colnames(cpm) != t, drop = FALSE])
  spec <- ifelse(prof[, t] >= 50, (cpm[, t] + 1) / (other + 1), 0)
  names(sort(spec, decreasing = TRUE))[1:20]
})
names(markers) <- colnames(prof)
mk <- data.frame(celltype = names(markers),
                 cells = c(as.integer(tab_ct[types]), if ("Stripped" %in% colnames(prof)) ncol(X_strip)),
                 peak_share = vapply(markers, function(g) share(peak, g), 0),
                 cells_share = vapply(markers, function(g) share(cells, g), 0))
mk$enrichment <- mk$peak_share / mk$cells_share
write.csv(mk, file.path(out_dir, sprintf("sample%d_markers.csv", s)), row.names = FALSE)

# Droplet-level LLR on the top 3,000 peak genes plus an "other" bin.
top <- order(peak, decreasing = TRUE)[1:3000]
collapse <- function(X) {
  Y <- as.matrix(X[top, , drop = FALSE])
  rbind(Y, other = Matrix::colSums(X) - colSums(Y))
}
p0 <- c(peak[top], other = sum(peak) - sum(peak[top]))
p0 <- p0 / sum(p0)
P <- apply(rbind(prof[top, , drop = FALSE], other = colSums(prof) - colSums(prof[top, , drop = FALSE])), 2,
           function(v) 0.9 * v / sum(v) + 0.1 * p0)
llr <- function(Y) {
  ll <- crossprod(Y, log(P))                      # droplets x types
  apply(ll, 1, max) - as.vector(crossprod(Y, log(p0)))
}
m <- min(5000, length(peak_bc))
pick <- sample(length(peak_bc), m)
Y_peak <- collapse(X_peak[, pick, drop = FALSE])
umis <- colSums(Y_peak)
Y_null <- vapply(umis, function(u) as.numeric(rmultinom(1, u, p0)), numeric(length(p0)))
# Control: random clean cells downsampled to the same UMI counts.
cc <- sample(ncol(X_cells), m, replace = ncol(X_cells) < m)
Y_cell_full <- collapse(X_cells[, cc, drop = FALSE])
Y_ctrl <- vapply(seq_len(m), function(i) {
  x <- Y_cell_full[, i]
  as.numeric(table(factor(sample(rep(seq_along(x), x), min(umis[i], sum(x))), levels = seq_along(x))))
}, numeric(length(p0)))
l_peak <- llr(Y_peak)
l_null <- llr(Y_null)
l_ctrl <- llr(Y_ctrl)
thr <- quantile(l_null, 0.99)
best <- colnames(P)[apply(crossprod(Y_peak, log(P)), 1, which.max)]
best_tab <- sort(table(best), decreasing = TRUE)

res <- data.frame(
  sample = s, stage = paste(unique(as.character(cd$stage)), collapse = "|"),
  peak_droplets = length(peak_bc), peak_median_umis = median(n[peak_bc]),
  r_peak_cells = cor(lcpm(peak)[k50], lcpm(cells)[k50]),
  mt_peak = share(peak, grepl("^mt-", genes)), mt_cells = share(cells, grepl("^mt-", genes)),
  hb_peak = share(peak, grepl("^Hb[ab]-", genes)), hb_cells = share(cells, grepl("^Hb[ab]-", genes)),
  malat1_peak = share(peak, genes == "Malat1"), malat1_cells = share(cells, genes == "Malat1"),
  llr_n = m, peak_above_null99 = mean(l_peak > thr), control_above_null99 = mean(l_ctrl > thr),
  peak_llr_median = median(l_peak), null_llr_median = median(l_null), control_llr_median = median(l_ctrl),
  peak_best_types = paste0(names(best_tab)[1:3], " ", round(100 * as.numeric(best_tab[1:3]) / m), "%",
                           collapse = "; "),
  seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs"))))
write.csv(res, file.path(out_dir, sprintf("sample%d.csv", s)), row.names = FALSE)
saveRDS(peak, file.path(out_dir, sprintf("sample%d_peak_profile.rds", s)))
print(res, row.names = FALSE)
cat("Done.\n")
