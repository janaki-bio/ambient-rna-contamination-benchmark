# 04f_class_sizes_check.R
# Phase 4, Step 4.1: gene-class sizes per tested cell type
# (docs/phase4_design.md, section 8), before any method is run.
#
# Extra soup for group B sample j: q_j = (1 - w) * s_j + w * e, where s_j is
# sample j's own native soup profile (per-sample base soup) and e the
# erythroid (Erythroid1/2/3) profile pooled over all 11 samples. For a split,
# q_B = mean of q_j over the group B samples. For tested type T, p_T = T's
# profile pooled over all 11 samples; r_g = q_B,g / p_T,g.
#   Expressed: mean CPM >= 10 over T's 11 pseudo-bulk samples and passes
#     edgeR::filterByExpr() (defaults, no design) on them.
#   A pool: expressed, r <= 1.   C pool: expressed, r >= 3.
#   B: r >= 10 (p_T,g = 0 counts as infinite) and expected added pseudo-bulk
#     count per group B sample at f = 0.10 >= 10, i.e.
#     mean over B samples of T's library * 0.1 / 0.9 * q_B,g >= 10.
#     B genes that are also expressed could be drawn as class C; reported
#     separately ("B, not expressed" can never be planted).
# Computed for all 72 group B choices (36 batch-balanced splits from 04c x 2
# sides): min / median / max per type. w = 0.5 is the drafted value; w = 0.75
# and 1 are shown only as options. Two base-soup definitions: the SoupX range
# (0 < UMIs < 100, drafted) and the empty-droplet window from 04e.
#
# Cached files only (raw matrix, colData, atlas rowdata). One sample per R
# process, then SAMPLE=summary (needs 04c and 04e outputs):
#   for s in 16 33 34 35 24 25 28 17 29 36 37 summary; do
#     docker run --rm --name ambient-04f --memory=10g --memory-swap=10g \
#       --user "$(id -u):$(id -g)" -e HOME=/tmp \
#       -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache -e SAMPLE=$s \
#       -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#       ambient-r:0.2 Rscript analysis/checks/04f_class_sizes_check.R
#   done
#
# Output: results/checks/04f_class_sizes/ (sample<N>_vectors.rds,
# class_sizes.csv, class_b_genes.csv, summary.txt)

if (!file.exists(".project-root")) {
  stop("Run this script from the project root.")
}
out_dir <- "results/checks/04f_class_sizes"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
samples_set <- c(16, 33, 34, 35, 24, 25, 28, 17, 29, 36, 37)
tested <- c("Paraxial mesoderm", "Surface ectoderm", "Mesenchyme", "Pharyngeal mesoderm")
ery_types <- c("Erythroid1", "Erythroid2", "Erythroid3")
arg <- Sys.getenv("SAMPLE")

# ---- Summary mode -----------------------------------------------------------
if (arg == "summary") {
  files <- file.path(out_dir, paste0("sample", samples_set, "_vectors.rds"))
  if (!all(file.exists(files))) stop("Missing: ", paste(files[!file.exists(files)], collapse = ", "))
  v <- setNames(lapply(files, readRDS), samples_set)
  genes <- v[[1]]$genes
  hb <- grep("^Hb[ab]-", genes, value = TRUE)
  sp <- read.csv("results/checks/04c_design_rank/splits_primary.csv", stringsAsFactors = FALSE)
  sp <- sp[sp$batch_balanced, ]
  b_sets <- c(strsplit(sp$group_B, ","), strsplit(sp$group_A, ","))   # both sides
  stopifnot(length(b_sets) == 72)

  norm <- function(x) x / sum(x)
  e <- norm(Reduce(`+`, lapply(v, `[[`, "ery")))
  soups <- list(
    soupx_range = lapply(v, function(x) norm(x$soup_range)),
    empty_window = lapply(v, function(x) norm(x$soup_window)))

  rows <- list()
  b_gene_rows <- list()
  for (ct in tested) {
    pb <- sapply(v, function(x) x$types[[ct]])              # genes x 11 pseudo-bulk
    lib_T <- colSums(pb)
    cpm <- t(t(pb) / lib_T) * 1e6
    expressed <- rowMeans(cpm) >= 10 & edgeR::filterByExpr(edgeR::DGEList(pb))
    p_T <- norm(rowSums(pb))
    for (soup_def in names(soups)) {
      for (w in c(0.5, 0.75, 1)) {
        q_j <- lapply(soups[[soup_def]], function(s) (1 - w) * s + w * e)
        per <- t(vapply(b_sets, function(bs) {
          q_B <- Reduce(`+`, q_j[bs]) / length(bs)
          r <- ifelse(p_T > 0, q_B / p_T, Inf)
          added <- mean(lib_T[bs]) * 0.1 / 0.9 * q_B
          is_b <- r >= 10 & added >= 10
          c(A = sum(expressed & r <= 1), C = sum(expressed & r >= 3),
            C_3_10 = sum(expressed & r >= 3 & r < 10), B = sum(is_b),
            B_not_expr = sum(is_b & !expressed), B_hb = sum(is_b & genes %in% hb))
        }, numeric(6)))
        for (cl in colnames(per)) {
          rows[[length(rows) + 1]] <- data.frame(
            celltype = ct, soup = soup_def, w = w, class = cl,
            min = min(per[, cl]), median = median(per[, cl]), max = max(per[, cl]))
        }
        if (w == 0.5 && soup_def == "soupx_range") {
          # Class B genes for the split with the median B size (first such).
          k <- which(per[, "B"] == sort(per[, "B"])[ceiling(nrow(per) / 2)])[1]
          bs <- b_sets[[k]]
          q_B <- Reduce(`+`, q_j[bs]) / length(bs)
          r <- ifelse(p_T > 0, q_B / p_T, Inf)
          is_b <- r >= 10 & mean(lib_T[bs]) * 0.1 / 0.9 * q_B >= 10
          o <- order(-q_B[is_b])
          b_gene_rows[[ct]] <- data.frame(celltype = ct, group_B = paste(bs, collapse = ","),
                                          gene = genes[is_b][o], r = round(r[is_b][o], 1),
                                          q_share = signif(q_B[is_b][o], 3),
                                          expressed = expressed[is_b][o])
        }
      }
    }
  }
  tab <- do.call(rbind, rows)
  write.csv(tab, file.path(out_dir, "class_sizes.csv"), row.names = FALSE)
  bg <- do.call(rbind, b_gene_rows)
  write.csv(bg, file.path(out_dir, "class_b_genes.csv"), row.names = FALSE)

  fmt <- function(sub) {
    w <- reshape(sub[, c("celltype", "class", "min", "median", "max")],
                 idvar = "celltype", timevar = "class", direction = "wide")
    out <- data.frame(celltype = w$celltype)
    for (cl in c("A", "C", "C_3_10", "B", "B_not_expr", "B_hb")) {
      out[[cl]] <- paste0(w[[paste0("median.", cl)]], " (", w[[paste0("min.", cl)]], "-",
                          w[[paste0("max.", cl)]], ")")
    }
    out
  }
  txt <- c(paste0("# 04f class sizes check (", format(Sys.time(), tz = "UTC"), " UTC)"),
           "Median (min-max) over 72 group B choices (36 batch-balanced splits x 2 sides).",
           "A: expressed, r <= 1. C: expressed, r >= 3 (C_3_10: 3 <= r < 10). B: r >= 10 and",
           ">= 10 expected added counts per B pseudo-bulk at f = 0.10 (B_not_expr: B genes not",
           "expressed in T, never plantable; B_hb: Hb genes in B).", "")
  for (soup_def in names(soups)) {
    for (w in c(0.5, 0.75, 1)) {
      txt <- c(txt, paste0("## Base soup: ", soup_def, ", w = ", w,
                           if (w == 0.5 && soup_def == "soupx_range") " (drafted)" else " (option)"),
               capture.output(print(fmt(tab[tab$soup == soup_def & tab$w == w, ]), row.names = FALSE)), "")
    }
  }
  txt <- c(txt, "Class B genes, drafted settings, split with the median B size (top 40 by q share):")
  for (ct in tested) {
    g <- bg[bg$celltype == ct, ]
    txt <- c(txt, paste0("  ", ct, " (B = ", g$group_B[1], "; ", nrow(g), " genes): ",
                         paste0(head(g$gene, 40), ifelse(head(g$expressed, 40), "*", ""), collapse = ", ")))
  }
  txt <- c(txt, "  (* = also expressed in the tested type, so it could be drawn as class C)", "", "Done.")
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
ct <- as.character(cd$celltype)
clean <- !(is.na(ct) | ct %in% c("Doublet", "Stripped") |
             (as.logical(cd$doublet) %in% TRUE) | (as.logical(cd$stripped) %in% TRUE))
sum_cols <- function(cols) as.vector(tod %*% as.numeric(colnames(tod) %in% cols))
n <- Matrix::colSums(tod)
noncell <- !(colnames(tod) %in% cd$barcode)
out <- list(
  sample = s, genes = genes,
  soup_range = as.vector(tod %*% as.numeric(n > 0 & n < 100)),            # SoupX default range
  soup_window = as.vector(tod %*% as.numeric(noncell & n >= win$win_lo & n <= win$win_hi)),
  ery = sum_cols(cd$barcode[clean & ct %in% ery_types]),
  types = setNames(lapply(tested, function(x) sum_cols(cd$barcode[clean & ct == x])), tested))
saveRDS(out, file.path(out_dir, sprintf("sample%d_vectors.rds", s)))
cat(sprintf("Sample %d: soup_range %d UMIs, soup_window %d UMIs, erythroid %d UMIs; %s; %d s\n",
            s, sum(out$soup_range), sum(out$soup_window), sum(out$ery),
            paste0(tested, " ", vapply(out$types, sum, 0), collapse = ", "),
            round(as.numeric(difftime(Sys.time(), t0, units = "secs")))))
cat("Done.\n")
