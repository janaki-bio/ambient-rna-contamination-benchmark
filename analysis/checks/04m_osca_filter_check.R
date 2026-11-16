# 04m_osca_filter_check.R
# Phase 4, Step 4.4: why does the OSCA 10% filter remove planted class A
# genes (first pass, seed 1: 296 of 540 planted genes at c6_f0.10, 96 at
# f0)? Compares, per planted gene and tested type, ambientContribMaximum's
# proportion (mean over samples, as the filter uses) with the true ambient
# share of the gene's pseudo-bulk counts, known from the simulation:
#   native ambient in sample j = n_T,j x c x t_j x s_j,g (the model's
#     native rho_c = c t_j / L_c, with s_j the sample's peak-window soup
#     profile; design section 7), times p_thin in the samples where the
#     planted gene was thinned (thinning includes the native ambient
#     share, section 6). c is a design factor: at f = 0 it is undefined,
#     so both c = 1 and c = 6 are shown;
#   added (group B at f > 0) = the scenario pseudo-bulk minus the f = 0
#     pseudo-bulk (same planted cells; exact);
#   true share = (native + added) / pseudo-bulk count, capped at 1;
#     averaged over the 11 samples like the filter.
# A planted gene removed by the filter (mean estimate > 0.10) is
# attributed to "true share > 10%" if its mean true share > 0.10, else to
# "upper bound only".
# Inputs (no count matrices): data/intermediate/04_methods/seed<k>/
# {f0,<scenario>}/sample<N>.rds (pseudo-bulks, OSCA profiles), clean cell
# numbers per type (data/intermediate/04_null/pb_sample<N>.rds), t and soup
# profiles (shared.rds). One light R process.
# Output: results/checks/04m_osca_filter/seed<k>_genes.csv, summary.txt
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp -e SEED=1 -e SCENARIO=c6_f0.10 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.2 Rscript analysis/checks/04m_osca_filter_check.R

source("analysis/sim_helpers.R")
source("analysis/04_de_helpers.R")
source("analysis/04_method_helpers.R")
check_root()
seed <- as.integer(Sys.getenv("SEED", "1"))
scen <- Sys.getenv("SCENARIO", "c6_f0.10")
c_scen <- SIM$scenarios$c[SIM$scenarios$name == scen]
out_dir <- "results/checks/04m_osca_filter"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
sh <- readRDS(shared_file())
plan <- readRDS(plan_file(seed))
S <- as.character(SIM$samples)
rd <- function(sc) setNames(lapply(SIM$samples, function(s)
  readRDS(file.path("data/intermediate/04_methods", sprintf("seed%d", seed), sc, sprintf("sample%d.rds", s)))), S)
f0 <- rd("f0")
sc <- rd(scen)
n_T <- sapply(SIM$samples, function(s) readRDS(sprintf("data/intermediate/04_null/pb_sample%d.rds", s))$n_cells)
colnames(n_T) <- S
soup <- sapply(S, function(s) sh$soup_peak[[s]] / sum(sh$soup_peak[[s]]))

rows <- list()
for (ct in SIM$tested) {
  pl <- plan$planted[plan$planted$celltype == ct, ]
  g <- pl$gene_index
  for (case in list(list(name = "f0", d = f0, c = 1), list(name = "f0", d = f0, c = 6),
                    list(name = scen, d = sc, c = c_scen))) {
    pb <- vapply(case$d, function(y) y$pb$none[, ct], numeric(nrow(sh$genes)))
    amb <- vapply(case$d, function(y) y$ambient_osca, numeric(nrow(sh$genes)))
    colnames(pb) <- colnames(amb) <- S
    est <- osca_filter_keep(pb, amb)
    native <- sweep(soup, 2, n_T[ct, ] * case$c * sh$t[S], `*`)[g, , drop = FALSE]
    # Planting thins every count of a planted gene in the thinned group's
    # cells, its native ambient share included (design section 6), so the
    # native ambient there is scaled by p_thin; added soup comes after.
    thinned_B <- pl$direction == "down"
    native[thinned_B, as.character(plan$group_B)] <- native[thinned_B, as.character(plan$group_B)] * pl$p_thin[thinned_B]
    native[!thinned_B, as.character(plan$group_A)] <- native[!thinned_B, as.character(plan$group_A)] * pl$p_thin[!thinned_B]
    added <- if (case$name == "f0") 0 * pb else {
      pb0 <- vapply(f0, function(y) y$pb$none[, ct], numeric(nrow(sh$genes)))
      pb - pb0
    }
    true_share <- pmin((native + added[g, , drop = FALSE]) / pmax(pb[g, , drop = FALSE], 1), 1)
    true_mean <- rowMeans(true_share)
    rows[[length(rows) + 1]] <- data.frame(
      celltype = ct, scenario = case$name, c = case$c, gene_index = g, symbol = pl$symbol, class = pl$class,
      r = pl$r, osca_est = est$contamination[g], removed = !est$keep[g], true_share = true_mean,
      true_share_B = rowMeans(true_share[, as.character(plan$group_B), drop = FALSE]),
      true_share_A = rowMeans(true_share[, as.character(plan$group_A), drop = FALSE]),
      stringsAsFactors = FALSE)
  }
}
x <- do.call(rbind, rows)
x$cause <- ifelse(!x$removed, "kept", ifelse(x$true_share > OSCA_MAX_PROP, "true share > 10%", "upper bound only"))
write.csv(x, file.path(out_dir, sprintf("seed%d_genes.csv", seed)), row.names = FALSE)

x$case <- sprintf("%s (c = %g)", x$scenario, x$c)
tab <- as.data.frame.matrix(table(paste(x$case, x$class), x$cause))
med <- aggregate(cbind(osca_est, true_share, ratio = osca_est / pmax(true_share, 1e-6)) ~ case + class, x, median)
by_type <- aggregate(cbind(removed, true_gt_10 = true_share > OSCA_MAX_PROP) ~ case + class + celltype, x, sum)
pr <- function(z) capture.output(print(z, row.names = FALSE))
txt <- c(sprintf("# 04m OSCA 10%% filter vs true ambient share, seed %d (%s UTC)", seed, format(Sys.time(), tz = "UTC")),
         "Planted genes (100 A + 35 C per type). Mean over the 11 samples of each share (as the filter averages).",
         "", "## Removed planted genes by cause (rows: case x class)", capture.output(print(tab)), "",
         "## Medians: OSCA estimate (max proportion), true share, ratio estimate / true", pr(med), "",
         "## Removed vs true share > 10%, per type", pr(by_type), "",
         "## Removed class A genes with the largest true share (top 15 per case)",
         unlist(lapply(unique(x$case), function(cs) {
           z <- x[x$case == cs & x$class == "A" & x$removed, ]
           z <- z[order(-z$true_share), ][seq_len(min(15, nrow(z))), c("celltype", "symbol", "r", "osca_est", "true_share", "true_share_B", "true_share_A")]
           c(paste0("### ", cs), if (nrow(z)) pr(transform(z, osca_est = round(osca_est, 3), true_share = round(true_share, 3),
                                                     true_share_B = round(true_share_B, 3), true_share_A = round(true_share_A, 3))) else "  none")
         })), "Done.")
writeLines(txt, file.path(out_dir, "summary.txt"))
cat(txt, sep = "\n")
