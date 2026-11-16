# 04t_cluster_feasibility.R
# Phase 4b, Step 4b.1 feasibility check for D (data-derived clusters;
# docs/phase4b_design.md, DRAFT). One sample per R process (run with
# scripts/run_steps.sh for the memory log).
#
# SAMPLE=<N>, SEED (default 1), SCENARIO (default f0 = the seed's planted
# layer; load_sim_sample()). Clusters every cell the methods see (all
# colData cells, as in 04_methods_sample.R) with fixed Seurat settings
# (design D):
#   NormalizeData (LogNormalize, scale 1e4); FindVariableFeatures (vst,
#   2,000 genes); ScaleData (variable genes); RunPCA (30 PCs, seed.use =
#   rng); FindNeighbors (dims 1:30, k.param 20); FindClusters (Louvain,
#   algorithm 1, resolution 0.8, random.seed = rng).
#   rng = rng_seed(seed, 63, sample) (layer 63: unused elsewhere; 60-62
#   are the methods' seeds).
# Reports runtime, number of clusters, cluster sizes and agreement with the
# atlas labels the Phase 4 methods used (NA -> "unlabelled"; Doublet and
# Stripped kept as labels): adjusted Rand index (bluster::pairwiseRand) over
# all cells and over clean cells (atlas types only). Peak memory comes from
# the poller (scripts/run_steps.sh).
# Outputs: results/checks/04t_cluster_feasibility/seed<k>_<scenario>_sample<N>.csv
# and _clusters.csv (cluster x atlas label table).
#
#   bash scripts/run_steps.sh results/checks/04t_cluster_feasibility/steps.txt \
#     results/checks/04t_cluster_feasibility/logs

source("analysis/sim_helpers.R")
check_root()
suppressPackageStartupMessages({ library(Matrix); library(Seurat) })
seed <- as.integer(Sys.getenv("SEED", "1"))
scenario <- Sys.getenv("SCENARIO", "f0")
s <- as.integer(Sys.getenv("SAMPLE"))
if (is.na(s) || !(s %in% SIM$samples)) stop("Set SAMPLE.")
od <- "results/checks/04t_cluster_feasibility"
dir.create(od, recursive = TRUE, showWarnings = FALSE)
rng <- rng_seed(seed, 63, s)
sh <- readRDS(shared_file())

t0 <- Sys.time()
x <- load_sim_sample(seed, scenario, s)
cells <- x$cells
rownames(cells) <- make.unique(sh$genes$symbol)
colnames(cells) <- x$cell_meta$barcode
labels <- ifelse(is.na(x$cell_meta$celltype), "unlabelled", x$cell_meta$celltype)
t_load <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

t1 <- Sys.time()
so <- CreateSeuratObject(cells)
so <- NormalizeData(so, normalization.method = "LogNormalize", scale.factor = 1e4, verbose = FALSE)
so <- FindVariableFeatures(so, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
so <- ScaleData(so, verbose = FALSE)
so <- RunPCA(so, npcs = 30, seed.use = rng, verbose = FALSE)
so <- FindNeighbors(so, dims = 1:30, k.param = 20, verbose = FALSE)
so <- FindClusters(so, resolution = 0.8, algorithm = 1, random.seed = rng, verbose = FALSE)
cl <- as.character(Idents(so))
t_clust <- as.numeric(difftime(Sys.time(), t1, units = "secs"))

ari <- function(a, b) bluster::pairwiseRand(a, b, mode = "index", adjusted = TRUE)
clean <- x$cell_meta$clean
res <- data.frame(seed = seed, scenario = scenario, sample = s, cells = ncol(cells), clean = sum(clean),
                  atlas_labels = length(unique(labels)), atlas_types_clean = length(unique(labels[clean])),
                  clusters = length(unique(cl)), smallest_cluster = min(table(cl)), largest_cluster = max(table(cl)),
                  ari_all = ari(labels, cl), ari_clean = ari(labels[clean], cl[clean]),
                  load_s = round(t_load), cluster_s = round(t_clust), rng_seed = rng,
                  seurat = as.character(packageVersion("Seurat")))
tag <- sprintf("seed%d_%s_sample%d", seed, scenario, s)
write.csv(res, file.path(od, paste0(tag, ".csv")), row.names = FALSE)
write.csv(as.data.frame.matrix(table(cluster = cl, atlas = labels)), file.path(od, paste0(tag, "_clusters.csv")))
print(res, row.names = FALSE)
cat("Done.\n")
