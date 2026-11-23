# ambient-r: R/Bioconductor environment for the ambient-RNA DE benchmark.
# Bioconductor 3.23 (current release as of 2026-09-26), R 4.6.1.
# Image tags: 0.1 = Phase 1 packages; 0.2 = + SoupX (Phase 3);
# 0.3 = + celda / DecontX (Phase 4, Step 4.3); 0.4 = + qlcMatrix, FastCAR
# (Phase 4b, Step 4b.1); 0.5 = the same packages, with the November 2026
# Bioconductor 3.23 patch releases DropletUtils 1.32.1 and edgeR 4.10.7.
# All reported results were produced with images up to 0.4 (DropletUtils 1.32.0,
# edgeR 4.10.5).
FROM bioconductor/bioconductor_docker:RELEASE_3_23-R-4.6.1

# Phase 1 packages only. Add packages when a phase needs them.
# BiocManager::install() only warns when a package fails, so the second
# step checks that every package loads and fails the build otherwise.
RUN Rscript -e 'BiocManager::install(c( \
        "DropletUtils", \
        "scran", \
        "scuttle", \
        "edgeR", \
        "MouseGastrulationData", \
        "muscat" \
      ), ask = FALSE, update = FALSE, Ncpus = parallel::detectCores())' \
 && Rscript -e 'pkgs <- c("DropletUtils", "scran", "scuttle", "edgeR", "MouseGastrulationData", "muscat"); \
      ok <- vapply(pkgs, requireNamespace, logical(1), quietly = TRUE); \
      if (!all(ok)) stop("Failed to install: ", paste(pkgs[!ok], collapse = ", "))'

# Phase 3 (image 0.2): SoupX for count-based ambient correction.
# Pinned to 1.6.2; the build fails if a different version is installed.
# SoupX imports Seurat, which comes in as a dependency.
RUN Rscript -e 'BiocManager::install("SoupX", ask = FALSE, update = FALSE, \
        Ncpus = parallel::detectCores())' \
 && Rscript -e 'if (!requireNamespace("SoupX", quietly = TRUE)) stop("SoupX failed to install"); \
      v <- as.character(packageVersion("SoupX")); \
      if (v != "1.6.2") stop("Expected SoupX 1.6.2, got ", v)'

# Phase 4, Step 4.3 (image 0.3): celda for DecontX. Pinned to 1.28.0
# (Bioconductor 3.23); the build fails if a different version is installed.
RUN Rscript -e 'BiocManager::install("celda", ask = FALSE, update = FALSE, \
        Ncpus = parallel::detectCores())' \
 && Rscript -e 'if (!requireNamespace("celda", quietly = TRUE)) stop("celda failed to install"); \
      v <- as.character(packageVersion("celda")); \
      if (v != "1.28.0") stop("Expected celda 1.28.0, got ", v)'

# Phase 4b, Step 4b.1 (image 0.4): FastCAR (Berg et al. 2023). No CRAN or
# Bioconductor release; installed from the author's RUG git repository,
# pinned to commit 42b2d34 (2021-11-01, DESCRIPTION version 0.1.0). The
# GitHub copy LungCellAtlas/FastCAR @ 37444a2 is an older snapshot (same R
# code as RUG f4b6748) without the Biobase rowMax fix (a620b4e).
# FastCAR imports Matrix, Seurat (present) and qlcMatrix (CRAN 0.9.9, pulls
# slam and sparsesvd); its R file also attaches pheatmap, ggplot2 and
# gridExtra (present, not declared in DESCRIPTION). The build fails if the
# commit or either version differs.
RUN Rscript -e 'install.packages("qlcMatrix", Ncpus = parallel::detectCores())' \
 && Rscript -e 'v <- as.character(packageVersion("qlcMatrix")); \
      if (v != "0.9.9") stop("Expected qlcMatrix 0.9.9, got ", v)' \
 && git clone https://git.web.rug.nl/P278949/FastCAR /tmp/FastCAR \
 && cd /tmp/FastCAR && git checkout 42b2d340c53e5bf9fb1a4e1a9a4c4905199ad432 \
 && test "$(git rev-parse HEAD)" = "42b2d340c53e5bf9fb1a4e1a9a4c4905199ad432" \
 && cd / && R CMD INSTALL /tmp/FastCAR && rm -rf /tmp/FastCAR \
 && Rscript -e 'if (!requireNamespace("FastCAR", quietly = TRUE)) stop("FastCAR failed to install"); \
      v <- as.character(packageVersion("FastCAR")); \
      if (v != "0.1.0") stop("Expected FastCAR 0.1.0, got ", v)'

# Version check for the Phase 1 packages, which BiocManager installs at
# whatever Bioconductor 3.23 serves. The build stops if any differs, so a
# rebuild cannot silently change edgeR's or scran's behaviour. Image 0.4
# (all reported results) had DropletUtils 1.32.0 and edgeR 4.10.5
# (docs/decision_log.md, 2026-09-27); Bioconductor now serves 1.32.1 and
# 4.10.7, which image 0.5 expects. A seed-1 rerun with 0.5 matched the
# reference outputs exactly (docs/decision_log.md, 2026-11-19).
# Seurat comes in as a dependency of SoupX and FastCAR and is checked here
# too: image 0.4 had Seurat 5.5.1, image 0.5 has 6.0.0 (full package lists of
# both images in containers/r-env/packages/). The data-derived-cluster stress
# test used Seurat 5.5.1 and has not been rerun under 0.5.
# Base image: to pin it fully, replace the FROM tag with its digest, from
#   docker inspect --format '{{index .RepoDigests 0}}' bioconductor/bioconductor_docker:RELEASE_3_23-R-4.6.1
RUN Rscript -e 'want <- c(DropletUtils = "1.32.1", scran = "1.40.0", scuttle = "1.22.0", \
        edgeR = "4.10.7", MouseGastrulationData = "1.26.0", muscat = "1.26.0", \
        Seurat = "6.0.0", SeuratObject = "5.4.0"); \
      got <- vapply(names(want), function(p) as.character(packageVersion(p)), ""); \
      bad <- got != want; \
      if (any(bad)) stop("Version differs from the recorded image: ", \
        paste0(names(want)[bad], " ", got[bad], " (expected ", want[bad], ")", collapse = "; "))'
