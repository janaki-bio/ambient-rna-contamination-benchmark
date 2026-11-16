# 04_false_calls_by_class.R
# Phase 4, Step 4.6 addendum (2026-10-10): false calls by class for None and
# the two post-DE OSCA filters at chosen c = 6 scenarios, with exactly the
# categories of the data pack's 5b tables (analysis/04_report_pack.R, same
# code). Post hoc, descriptive. Light; reads the per-gene DE detail
# (data/intermediate/04_report/de_detail_seed<k>.rds, analysis/04_report_de_detail.R)
# and the seed plans only; no DE is refitted.
#
# SCENARIOS (default "c6_f0.05,c6_f0.20"; c6_f0.20 reproduces the pack's
# table and serves as the check). Per seed, the total false calls must equal
# false_calls summed over types in results/04_methods/seed<k>/scores_by_type.csv
# (stops otherwise).
# Outputs: results/04_addendum/false_calls_by_class/<scenario>.csv (per seed),
# summary.csv, summary.md.
#
#   docker run --rm --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.3 Rscript analysis/04_false_calls_by_class.R

source("analysis/sim_helpers.R")
check_root()
SEEDS <- 1:5
SC <- strsplit(Sys.getenv("SCENARIOS", "c6_f0.05,c6_f0.20"), ",")[[1]]
METHODS <- c("none", "osca_filter", "osca_control")
LABEL <- c(none = "None", osca_filter = "OSCA 10% filter", osca_control = "OSCA control genes")
od <- "results/04_addendum/false_calls_by_class"
dir.create(od, recursive = TRUE, showWarnings = FALSE)
f3 <- function(x, d = 3) ifelse(is.na(x), "NA", formatC(round(x, d), format = "f", digits = d))
mdtab <- function(df) c(paste0("| ", paste(names(df), collapse = " | "), " |"),
                        paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
                        apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))

plans <- lapply(SEEDS, function(s) readRDS(plan_file(s)))
dd <- do.call(rbind, lapply(SEEDS, function(s) readRDS(sprintf("data/intermediate/04_report/de_detail_seed%d.rds", s))))
if (!all(SC %in% dd$scenario)) stop("Scenario not in the DE detail: ", paste(setdiff(SC, dd$scenario), collapse = ", "))

# Same categorisation as 04_report_pack.R section 5b.
band <- function(r) cut(r, c(-Inf, 1, 3, 10, Inf), right = FALSE, labels = c("r < 1", "1 <= r < 3", "3 <= r < 10", "r >= 10"))
pl_key <- unique(do.call(rbind, lapply(SEEDS, function(s) cbind(seed = s, plans[[s]]$planted[, c("celltype", "gene_index", "direction")]))))
x <- dd[dd$method == "none" & dd$scenario %in% SC, ]
x <- merge(x, pl_key, by = c("seed", "celltype", "gene_index"), all.x = TRUE)
x$called <- x$tested & x$FDR <= 0.05
x$planted <- x$class %in% c("A", "C")
x$wrong <- x$planted & sign(x$logFC) != ifelse(x$direction == "up", 1, -1)
x$false <- x$called & (!x$planted | x$wrong)
x$cat <- ifelse(x$planted, "planted, wrong sign", ifelse(x$hb, "Hb (any class)", ifelse(x$class == "B", "class B (not Hb)",
           ifelse(x$class == "Cpool_unplanted", "C-pool unplanted", paste0("other null, ", band(x$r_native))))))
cats <- c("class B (not Hb)", "Hb (any class)", "C-pool unplanted", "other null, r >= 10", "other null, 3 <= r < 10",
          "other null, 1 <= r < 3", "other null, r < 1", "planted, wrong sign")

per_seed <- list()
for (m in METHODS) {
  keep <- switch(m, none = rep(TRUE, nrow(x)), osca_filter = x$keep_osca_filter, osca_control = x$keep_osca_control)
  y <- x[x$called & keep, ]
  for (sc in SC) for (s in SEEDS) {
    z <- y[y$scenario == sc & y$seed == s, ]
    r <- data.frame(method = m, scenario = sc, seed = s, calls = nrow(z), false = sum(z$false))
    for (ca in cats) r[[ca]] <- sum(z$false & z$cat == ca)
    per_seed[[length(per_seed) + 1]] <- r
  }
}
ps <- do.call(rbind, per_seed)
if (any(rowSums(ps[cats]) != ps$false)) stop("Categories do not add up to the false calls")

# Check against the grid's own scores.
for (s in SEEDS) {
  sb <- read.csv(sprintf("results/04_methods/seed%d/scores_by_type.csv", s), stringsAsFactors = FALSE)
  for (m in METHODS) for (sc in SC) {
    ref <- sum(sb$false_calls[sb$method == m & sb$scenario == sc])
    got <- ps$false[ps$method == m & ps$scenario == sc & ps$seed == s]
    if (ref != got) stop(sprintf("Seed %d %s %s: false calls %d vs scores_by_type %d", s, m, sc, got, ref))
  }
}

for (sc in SC) write.csv(ps[ps$scenario == sc, ], file.path(od, paste0(sc, ".csv")), row.names = FALSE)
summ <- list(); txt <- c(sprintf("# False calls by class, None and OSCA filters (%s UTC) - post hoc, descriptive", format(Sys.time(), tz = "UTC")), "")
for (sc in SC) {
  tb <- data.frame(category = c(cats, "TOTAL false calls", "all calls", "FDP (false / calls per seed, seed mean)"), stringsAsFactors = FALSE)
  for (m in METHODS) {
    z <- ps[ps$scenario == sc & ps$method == m, ]
    v <- vapply(cats, function(ca) if (all(z[[ca]] == 0)) "0" else paste0(f3(mean(z[[ca]]), 1), " [", min(z[[ca]]), ", ", max(z[[ca]]), "]"), "")
    tb[[LABEL[m]]] <- c(v, f3(mean(z$false), 1), f3(mean(z$calls), 1), f3(mean(z$false / z$calls), 3))
    summ[[length(summ) + 1]] <- data.frame(scenario = sc, method = m, category = c(cats, "TOTAL", "calls"),
                                           mean = c(colMeans(z[cats]), mean(z$false), mean(z$calls)),
                                           min = c(apply(z[cats], 2, min), min(z$false), min(z$calls)),
                                           max = c(apply(z[cats], 2, max), max(z$false), max(z$calls)))
  }
  txt <- c(txt, sprintf("## %s (mean [min, max] per seed, summed over the 4 types)", sc), mdtab(tb), "")
}
write.csv(do.call(rbind, summ), file.path(od, "summary.csv"), row.names = FALSE)
txt <- c(txt, "Categories as in the data pack 5b (exclusive: planted first, then Hb wide flag, class B, C-pool unplanted, other nulls by native r band).",
         "Per-seed totals verified equal to false_calls in results/04_methods/seed<k>/scores_by_type.csv.", "Done.")
writeLines(txt, file.path(od, "summary.md"))
cat(txt, sep = "\n")
