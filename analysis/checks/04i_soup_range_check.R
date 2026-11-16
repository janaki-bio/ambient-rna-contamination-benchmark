# 04i_soup_range_check.R
# Phase 4, Step 4.1: under the contamination model (docs/phase4_design.md,
# section 7) each non-cell barcode with n UMIs gains round(k_j * n), so at
# high k every barcode can move above the tools' default soup ranges. Per
# sample and scenario (c, f), how many barcodes and UMIs are left in
#   SoupX default: 0 < UMIs < 100 (estimateSoup soupRange = c(0, 100))
#   OSCA default:  UMIs <= 100 (ambientProfileEmpty lower = 100; zero-count
#                  barcodes add nothing to the profile, so they are not
#                  counted)
# after the addition? k_j from 04e (results/checks/04e_empty_droplet_rho/
# k_empty_by_c.csv). Cells (>= 5,001 UMIs) are never in either range.
# Expected counts: the added total for a barcode is round(k_j * n), so the
# new count n + round(k_j * n) is deterministic given n.
#
# Cached files only. One sample per R process (writes the non-cell UMI
# count table), then SAMPLE=summary:
#   for s in 16 33 34 35 24 25 28 17 29 36 37 summary; do
#     docker run --rm --name ambient-04i --memory=10g --memory-swap=10g \
#       --user "$(id -u):$(id -g)" -e HOME=/tmp \
#       -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache -e SAMPLE=$s \
#       -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#       ambient-r:0.2 Rscript analysis/checks/04i_soup_range_check.R
#   done
#
# Output: results/checks/04i_soup_range/ (sample<N>_ncounts.csv,
# soup_range.csv, summary.txt)

if (!file.exists(".project-root")) {
  stop("Run this script from the project root.")
}
out_dir <- "results/checks/04i_soup_range"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
samples_set <- c(16, 33, 34, 35, 24, 25, 28, 17, 29, 36, 37)
arg <- Sys.getenv("SAMPLE")

# ---- Summary mode -----------------------------------------------------------
if (arg == "summary") {
  kfile <- "results/checks/04e_empty_droplet_rho/k_empty_by_c.csv"
  if (!file.exists(kfile)) stop("Missing ", kfile, "; run 04e first.")
  kt <- read.csv(kfile)
  kt <- kt[kt$c == 6 | kt$f <= 0.10, ]          # c = 1 runs only at f <= 0.10
  nc <- lapply(samples_set, function(s) read.csv(file.path(out_dir, sprintf("sample%d_ncounts.csv", s))))
  names(nc) <- samples_set
  in_ranges <- function(tab, k) {
    n_new <- tab$n + round(k * tab$n)
    sx <- n_new > 0 & n_new < 100
    os <- n_new > 0 & n_new <= 100
    c(soupx_bc = sum(tab$barcodes[sx]), soupx_umis = sum(tab$barcodes[sx] * n_new[sx]),
      osca_bc = sum(tab$barcodes[os]), osca_umis = sum(tab$barcodes[os] * n_new[os]),
      max_n_soupx = if (any(sx)) max(tab$n[sx]) else 0)
  }
  native <- t(vapply(nc, in_ranges, numeric(5), k = 0))
  rows <- lapply(seq_len(nrow(kt)), function(i) {
    s <- as.character(kt$sample[i])
    v <- in_ranges(nc[[s]], kt$k[i])
    data.frame(c = kt$c[i], f = kt$f[i], sample = kt$sample[i], k = kt$k[i], t(v),
               soupx_umis_native = native[s, "soupx_umis"], osca_umis_native = native[s, "osca_umis"])
  })
  tab <- do.call(rbind, rows)
  tab$soupx_umi_frac <- tab$soupx_umis / tab$soupx_umis_native
  write.csv(tab, file.path(out_dir, "soup_range.csv"), row.names = FALSE)
  fmt <- function(bc, umis) ifelse(bc == 0, "EMPTY", paste0(formatC(bc, big.mark = ",", format = "d"), " / ",
                                                            formatC(round(umis / 1e3), big.mark = ",", format = "d"), "k"))
  txt <- c(paste0("# 04i soup range check (", format(Sys.time(), tz = "UTC"), " UTC)"),
           "Barcodes / UMIs (thousands) left in each tool's default soup range in a group B sample",
           "after adding round(k_j * n) to every non-cell barcode. SoupX: 0 < UMIs < 100; OSCA: 1-100.",
           "max_n = largest native count still inside the SoupX range (100 / (1 + k) roughly).", "",
           "Native (no addition):",
           capture.output(print(data.frame(sample = samples_set,
                                           soupx = fmt(native[, "soupx_bc"], native[, "soupx_umis"]),
                                           osca = fmt(native[, "osca_bc"], native[, "osca_umis"])),
                                row.names = FALSE)), "")
  for (cc in unique(tab$c)) for (f in unique(tab$f[tab$c == cc])) {
    x <- tab[tab$c == cc & tab$f == f, ]
    txt <- c(txt, sprintf("c = %g, f = %g:", cc, f),
             capture.output(print(data.frame(sample = x$sample, k = round(x$k, 1), max_n = x$max_n_soupx,
                                             soupx = fmt(x$soupx_bc, x$soupx_umis),
                                             soupx_umis_vs_native = sprintf("%.2f", x$soupx_umi_frac),
                                             osca = fmt(x$osca_bc, x$osca_umis)), row.names = FALSE)), "")
  }
  txt <- c(txt, "Done.")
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
suppressPackageStartupMessages(library(ExperimentHub))
eh <- ExperimentHub(localHub = TRUE)
q <- query(eh, c("MouseGastrulationData", "atlas"))
hub_get <- function(file) {
  hit <- names(q)[q$rdatapath == paste0("MouseGastrulationData/atlas/1.0.0/", file)]
  if (length(hit) != 1) stop(file, " is not cached; this check does not download.")
  eh[[hit]]
}
cd <- as.data.frame(hub_get(sprintf("coldata-sample%d.rds", s)))
raw <- hub_get(sprintf("counts-raw-sample%d.rds", s))
n <- Matrix::colSums(raw)
noncell <- !(colnames(raw) %in% cd$barcode)
rm(raw)
# Only barcodes that can ever be inside a range (native n <= 100) matter.
tab <- as.data.frame(table(n = n[noncell & n >= 1 & n <= 100]))
tab$n <- as.integer(as.character(tab$n))
names(tab)[2] <- "barcodes"
write.csv(tab, file.path(out_dir, sprintf("sample%d_ncounts.csv", s)), row.names = FALSE)
cat(sprintf("Sample %d: %d non-cell barcodes with 1-100 UMIs (%d UMIs)\n", s,
            sum(tab$barcodes), sum(tab$barcodes * tab$n)))
cat("Done.\n")
