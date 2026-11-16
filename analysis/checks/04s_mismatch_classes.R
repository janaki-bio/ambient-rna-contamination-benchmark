# 04s_mismatch_classes.R
# Phase 4b, Step 4b.1 feasibility check for C (composition mismatch;
# docs/phase4b_design.md, DRAFT). Seed 1 only; no counts are generated.
# Light: shared.rds and the seed plan only.
#
# Empty droplets keep the plan's extra soup q_j = (1 - w) s_j + w e with
# w = 0.5; cells would get q_cell_j = (1 - w_cell) s_j + w_cell e. For
# w_cell in {0, 0.25, 0.5, 0.75, 1} (0.5 = the existing primary scenarios,
# the anchor):
#   1. exposure per group B sample (and for the group B mean): delta w,
#      cosine similarity and Jensen-Shannon divergence (log2, bits) between
#      q_cell_j and q_j, overlap of the top 100 genes;
#   2. classes under two scoring sets, per tested type:
#      scenario truth: the 04_sim_plan.R rule with q_B replaced by the mean
#        of q_cell_j over group B (r = q_B,cell / p_T; class B also needs
#        mean group B library * 0.1 / 0.9 * q_B,cell >= 10); the planted
#        genes are the plan's (planting does not depend on w_cell), and each
#        planted gene is binned by its scenario-truth r (A band r <= 1,
#        C band 3 <= r < 10, between, r >= 10);
#      anchor: the plan's classes (w = 0.5), unchanged;
#      and their overlap (class B in both, only truth, only anchor).
# Classes do not depend on f (class B uses the fixed f = 0.10 reference,
# as in the plan), so one table covers f 0.05 and 0.10.
# Check: at w_cell = 0.5 the scenario-truth classes equal the plan's
# (stops otherwise).
# Outputs: results/checks/04s_mismatch_classes/exposure.csv, classes.csv,
# planted_bands.csv, summary.txt.
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.3 Rscript analysis/checks/04s_mismatch_classes.R

source("analysis/sim_helpers.R")
check_root()
options(width = 200)
seed <- 1L
W_CELL <- c(0, 0.25, 0.5, 0.75, 1)
od <- "results/checks/04s_mismatch_classes"
dir.create(od, recursive = TRUE, showWarnings = FALSE)
sh <- readRDS(shared_file())
plan <- readRDS(plan_file(seed))
B <- plan$group_B
q_of <- function(s, w) { sp <- sh$soup_peak[[as.character(s)]]; (1 - w) * sp / sum(sp) + w * sh$e }

cosine <- function(a, b) sum(a * b) / sqrt(sum(a^2) * sum(b^2))
jsd <- function(p, q) {
  m <- (p + q) / 2
  kl <- function(a, b) { i <- a > 0; sum(a[i] * log2(a[i] / b[i])) }
  0.5 * kl(p, m) + 0.5 * kl(q, m)
}
top_overlap <- function(a, b, n = 100) length(intersect(order(a, decreasing = TRUE)[1:n], order(b, decreasing = TRUE)[1:n]))

# Sanity: the plan's q_j are the w = 0.5 profiles.
for (s in B) if (max(abs(q_of(s, SIM$w) - plan$q_j[[as.character(s)]])) > 1e-12) stop("q_j differs from the plan, sample ", s)

ex <- list()
for (w in W_CELL) {
  for (s in c(B, NA)) {
    if (is.na(s)) {
      qc <- Reduce(`+`, lapply(B, q_of, w = w)) / length(B); qe <- Reduce(`+`, plan$q_j) / length(B); lab <- "group B mean"
    } else { qc <- q_of(s, w); qe <- plan$q_j[[as.character(s)]]; lab <- as.character(s) }
    ex[[length(ex) + 1]] <- data.frame(w_cell = w, delta_w = w - SIM$w, sample = lab, cosine = cosine(qc, qe),
                                       jsd_bits = jsd(qc, qe), top100_overlap = top_overlap(qc, qe))
  }
}
ex <- do.call(rbind, ex)

cl_rows <- list(); band_rows <- list()
for (w in W_CELL) {
  qB <- Reduce(`+`, lapply(B, q_of, w = w)) / length(B)
  for (ct in SIM$tested) {
    ty <- sh$types[[ct]]
    r <- ifelse(ty$p_T > 0, qB / ty$p_T, Inf)
    added_ref <- mean(ty$lib[as.character(B)]) * SIM$B_ref_f / (1 - SIM$B_ref_f) * qB
    anchor <- plan$classes[[ct]]
    pl <- plan$planted[plan$planted$celltype == ct, ]
    B_truth <- setdiff(which(r >= SIM$r_B & added_ref >= SIM$B_min_added), pl$gene_index)
    B_anchor <- which(anchor$class == "B")
    Cpool_truth <- setdiff(which(ty$expressed & r >= SIM$r_C[1] & r < SIM$r_C[2]), pl$gene_index)
    if (w == SIM$w) {
      if (!setequal(B_truth, B_anchor)) stop("w_cell = 0.5: class B differs from the plan (", ct, ")")
      if (!setequal(Cpool_truth, which(anchor$class == "Cpool_unplanted"))) stop("w_cell = 0.5: C-pool differs (", ct, ")")
      fin <- is.finite(r)
      if (!identical(fin, is.finite(anchor$r)) || max(abs(r[fin] - anchor$r[fin])) > 1e-9) stop("w_cell = 0.5: r differs (", ct, ")")
    }
    band <- function(x) as.character(cut(x, c(-Inf, SIM$r_A_max, SIM$r_C[1], SIM$r_C[2], Inf), right = FALSE,
                                         labels = c("A band (r <= 1)", "between (1 < r < 3)", "C band (3 <= r < 10)", "r >= 10")))
    # r <= 1 must be closed on the right: fix the boundary case r == 1.
    rb <- band(r[pl$gene_index]); rb[r[pl$gene_index] == SIM$r_A_max] <- "A band (r <= 1)"
    cl_rows[[length(cl_rows) + 1]] <- data.frame(
      w_cell = w, celltype = ct,
      B_truth = length(B_truth), B_anchor = length(B_anchor), B_both = length(intersect(B_truth, B_anchor)),
      B_truth_only = length(setdiff(B_truth, B_anchor)), B_anchor_only = length(setdiff(B_anchor, B_truth)),
      B_truth_hb = sum(anchor$hb[B_truth]),
      Cpool_unpl_truth = length(Cpool_truth), Cpool_unpl_anchor = sum(anchor$class == "Cpool_unplanted"),
      A_planted = sum(pl$class == "A"), A_truth_A_band = sum(pl$class == "A" & rb == "A band (r <= 1)"),
      C_planted = sum(pl$class == "C"), C_truth_C_band = sum(pl$class == "C" & rb == "C band (3 <= r < 10)"),
      stringsAsFactors = FALSE)
    band_rows[[length(band_rows) + 1]] <- data.frame(w_cell = w, celltype = ct,
                                                     as.data.frame(table(anchor_class = pl$class, truth_band = rb), stringsAsFactors = FALSE))
  }
}
cl <- do.call(rbind, cl_rows)
bands <- do.call(rbind, band_rows); bands <- bands[bands$Freq > 0, ]
tot <- aggregate(. ~ w_cell, cl[, setdiff(names(cl), "celltype")], sum)
bt <- aggregate(Freq ~ w_cell + anchor_class + truth_band, bands, sum)
bt <- bt[order(bt$w_cell, bt$anchor_class, bt$truth_band), ]

write.csv(ex, file.path(od, "exposure.csv"), row.names = FALSE)
write.csv(cl, file.path(od, "classes.csv"), row.names = FALSE)
write.csv(bands, file.path(od, "planted_bands.csv"), row.names = FALSE)
pr <- function(x) capture.output(print(x, row.names = FALSE, digits = 4))
txt <- c(sprintf("# 04s composition-mismatch feasibility, seed 1 (%s UTC)", format(Sys.time(), tz = "UTC")),
         sprintf("Group B: %s. Empty droplets keep w = 0.5; cells get w_cell. Classes do not depend on f.", paste(B, collapse = ", ")),
         "Check passed: at w_cell = 0.5 the scenario-truth classes, C-pool and r equal the plan's.", "",
         "## Exposure (cell-added vs empty-added soup)", pr(ex), "",
         "## Classes, summed over the 4 tested types (truth = scenario truth; anchor = plan, w = 0.5)", pr(tot), "",
         "## Classes per type", pr(cl), "",
         "## Planted genes (anchor class) by scenario-truth r band, summed over types", pr(bt), "", "Done.")
writeLines(txt, file.path(od, "summary.txt"))
cat(txt, sep = "\n")
