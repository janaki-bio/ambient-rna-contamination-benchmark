# 04a_dataset_candidates_check.R
# Phase 4, Step 4.1: which candidate base datasets have at least 8
# comparable samples (4 per fake group) AND raw droplet matrices?
# Metadata and lightweight queries only; no raw matrix is loaded into R.
#
# Part A (metadata): for WTChimeraData ("wt-chimera") and EmbryoAtlasData
#   ("atlas") in MouseGastrulationData, with Tal1 ("tal1-chimera") as the
#   reference: which ExperimentHub resources exist per sample (processed,
#   raw, coldata), the raw file size (HTTP HEAD, nothing downloaded), and
#   per-sample stage, embryo pool, tomato status (chimeras), sequencing
#   batch (atlas) and cell counts from the per-sample colData files (small
#   downloads into data/cache). Cell-type x sample counts are saved to
#   help choose the cell type(s) that receive planted changes.
# Part B (droplets per sample): read_rds_dims() streams a gzipped .rds of a
#   sparse matrix and returns its dimensions and number of non-zeros by
#   parsing the serialization format, skipping the data vectors in chunks,
#   so the matrix is never built in memory. Validated on a synthetic
#   dgCMatrix, then on cached Tal1 sample 1, read first: the script stops
#   unless it gives 679,262 droplets (docs/decision_log.md, 2026-09-27). Candidate raw files are
#   only read if they are already in the cache, or named by
#   RAW_DIMS_DATASETS (whole datasets) or RAW_DIMS_SAMPLES (e.g.
#   "atlas:16,17;wt-chimera:1,2"); those are downloaded first, and the
#   script stops if the download exceeds MAX_DOWNLOAD_GB (default 2). Each
#   failed download is retried after 10, 30 and 60 s; the script stops if
#   all 3 retries fail.
#
# Run from the project root (container named so the memory poller can see it):
#   docker run --rm --name ambient-04a --memory=10g --memory-swap=10g \
#     --user "$(id -u):$(id -g)" -e HOME=/tmp \
#     -e EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache \
#     -e RAW_DIMS_DATASETS="" -e RAW_DIMS_SAMPLES="" -e MAX_DOWNLOAD_GB=2 \
#     -v "$PWD":/home/rstudio/project -w /home/rstudio/project \
#     ambient-r:0.2 Rscript analysis/checks/04a_dataset_candidates_check.R &
#   bash scripts/poll_container_memory.sh ambient-04a \
#     results/checks/04a_dataset_candidates/memory.log
#
#   Also: separate 10x runs? Shared cell barcodes between samples of one
#   pool (0 shared where ~n1*n2/737,280 are expected by chance = one
#   demultiplexed run; Tal1 is the control). Verdict per dataset and stage:
#   samples, raw availability and download size, number of balanced 4-vs-4
#   splits (tomato, pool, sequencing batch), shared cell types at >= 50 and
#   >= 100 cells per sample.
#
# Output: results/checks/04a_dataset_candidates/ (summary.txt, resources.csv,
# samples.csv, celltype_counts.csv, barcode_collisions.csv, verdict.csv,
# raw_dims.csv)

if (!file.exists(".project-root")) {
  stop("Run this script from the project root.")
}
if (!nzchar(Sys.getenv("EXPERIMENT_HUB_CACHE"))) {
  stop("Set EXPERIMENT_HUB_CACHE=/home/rstudio/project/data/cache ",
       "(docker run -e ...) so downloads persist in data/cache.")
}

suppressPackageStartupMessages({
  library(ExperimentHub)
  library(MouseGastrulationData)
})
setExperimentHubOption("ASK", FALSE)

out_dir <- "results/checks/04a_dataset_candidates"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
summary_file <- file.path(out_dir, "summary.txt")
cat("", file = summary_file)
say <- function(...) {
  txt <- paste0(...)
  cat(txt, "\n", sep = "")
  cat(txt, "\n", sep = "", file = summary_file, append = TRUE)
}
say_table <- function(x) {
  txt <- capture.output(print(x, row.names = FALSE))
  cat(txt, sep = "\n")
  cat(txt, sep = "\n", file = summary_file, append = TRUE)
}

datasets <- c("wt-chimera", "atlas", "tal1-chimera")
raw_dims_datasets <- strsplit(Sys.getenv("RAW_DIMS_DATASETS"), ",")[[1]]
raw_dims_datasets <- intersect(trimws(raw_dims_datasets), datasets)
# RAW_DIMS_SAMPLES="atlas:16,17;wt-chimera:1,2" selects single samples.
raw_dims_samples <- character()
for (part in strsplit(Sys.getenv("RAW_DIMS_SAMPLES"), ";")[[1]]) {
  kv <- strsplit(part, ":")[[1]]
  if (length(kv) == 2) {
    raw_dims_samples <- c(raw_dims_samples,
                          paste0(trimws(kv[1]), "/", trimws(strsplit(kv[2], ",")[[1]])))
  }
}
max_download_gb <- as.numeric(Sys.getenv("MAX_DOWNLOAD_GB", "2"))

say("# 04a dataset candidates check (", format(Sys.time(), tz = "UTC"),
    " UTC)")
say("MouseGastrulationData ", as.character(packageVersion("MouseGastrulationData")),
    ", ExperimentHub ", as.character(packageVersion("ExperimentHub")))

# ---- Part A: resources per sample ------------------------------------------

eh <- ExperimentHub()
q <- query(eh, "MouseGastrulationData")
res <- data.frame(id = names(q), rdatapath = q$rdatapath,
                  stringsAsFactors = FALSE)
res$dataset <- sub("^MouseGastrulationData/([^/]+)/.*", "\\1", res$rdatapath)
res <- res[res$dataset %in% datasets, ]
res$version <- sub("^MouseGastrulationData/[^/]+/([^/]+)/.*", "\\1", res$rdatapath)
res$kind <- sub("-sample[0-9]+\\.rds$|\\.rds$", "", basename(res$rdatapath))
res$sample <- ifelse(grepl("-sample[0-9]+\\.rds$", res$rdatapath),
                     sub(".*-sample([0-9]+)\\.rds$", "\\1", res$rdatapath), NA)

# Raw file sizes without downloading: HEAD on the hub's fetch URL (checked
# against the cached Tal1 sample 1 file: 141,146,295 bytes both ways).
fetch_ids <- asNamespace("AnnotationHub")$.datapathIds(q[res$id])
raw_rows <- which(res$kind == "counts-raw")
res$bytes <- NA_real_
for (k in raw_rows) {
  u <- paste0(hubUrl(eh), "/fetch/", fetch_ids[[res$id[k]]])
  res$bytes[k] <- tryCatch({
    r <- httr::HEAD(u)
    if (httr::status_code(r) != 200) NA_real_ else
      as.numeric(httr::headers(r)[["content-length"]])
  }, error = function(e) NA_real_)
}
res$cached <- FALSE
cached_ids <- names(ExperimentHub(localHub = TRUE))
res$cached <- res$id %in% cached_ids
write.csv(res, file.path(out_dir, "resources.csv"), row.names = FALSE)

say("\n## Resources per dataset (number of samples with each file)")
say_table(as.data.frame.matrix(table(res$dataset, res$kind)))
say("Versions: ", paste(unique(paste(res$dataset, res$version)), collapse = "; "))
say("Raw files with unknown size (HEAD failed): ",
    sum(is.na(res$bytes[raw_rows])))
for (d in datasets) {
  b <- res$bytes[res$dataset == d & res$kind == "counts-raw"]
  say(sprintf("%s raw: %d files, %.2f GB total, %.0f-%.0f MB each", d,
              length(b), sum(b, na.rm = TRUE) / 1e9,
              min(b, na.rm = TRUE) / 1e6, max(b, na.rm = TRUE) / 1e6))
}

# ---- Part A: per-sample metadata from colData ------------------------------

first_col <- function(cd, choices) {
  hit <- intersect(choices, names(cd))
  if (length(hit)) hit[1] else NA_character_
}
one_value <- function(v) {
  u <- unique(as.character(v))
  if (length(u) == 1) u else paste(sort(u), collapse = "|")
}

sample_rows <- list()
ct_rows <- list()
barcodes <- list()   # per "dataset/sample": cell barcode sequences
for (d in datasets) {
  cd_ids <- res[res$dataset == d & res$kind == "coldata", ]
  cd_ids <- cd_ids[order(as.integer(cd_ids$sample)), ]
  first <- TRUE
  for (k in seq_len(nrow(cd_ids))) {
    cd <- as.data.frame(eh[[cd_ids$id[k]]])
    if (first) {
      say("\n", d, " colData columns: ", paste(names(cd), collapse = ", "))
      first <- FALSE
    }
    ct_col <- first_col(cd, c("celltype.mapped", "celltype"))
    ct <- if (is.na(ct_col)) rep(NA_character_, nrow(cd)) else as.character(cd[[ct_col]])
    # Cells not flagged as doublets or stripped nuclei (flag columns if
    # present, otherwise the cell-type labels).
    bad <- ct %in% c("Doublet", "Stripped")
    for (flag in intersect(c("doublet", "stripped"), names(cd))) {
      bad <- bad | (as.logical(cd[[flag]]) %in% TRUE)
    }
    ok_ct <- table(ct[!bad])
    stage_col <- first_col(cd, c("stage"))
    pool_col <- first_col(cd, c("pool"))
    tom_col <- first_col(cd, c("tomato"))
    sample_rows[[length(sample_rows) + 1]] <- data.frame(
      dataset = d, sample = as.integer(cd_ids$sample[k]),
      stage = if (is.na(stage_col)) NA else one_value(cd[[stage_col]]),
      pool = if (is.na(pool_col)) NA else one_value(cd[[pool_col]]),
      tomato = if (is.na(tom_col)) NA else one_value(cd[[tom_col]]),
      cells = nrow(cd), cells_clean = sum(!bad),
      celltypes_50plus = sum(ok_ct >= 50),
      celltypes_100plus = sum(ok_ct >= 100),
      stringsAsFactors = FALSE)
    bc_col <- first_col(cd, c("barcode", "cell"))
    if (!is.na(bc_col)) {
      bc <- regmatches(cd[[bc_col]], regexpr("[ACGT]{10,}", cd[[bc_col]]))
      barcodes[[paste0(d, "/", cd_ids$sample[k])]] <- unique(bc)
    }
    if (length(ok_ct)) {
      ct_rows[[length(ct_rows) + 1]] <- data.frame(
        dataset = d, sample = as.integer(cd_ids$sample[k]),
        celltype = names(ok_ct), cells = as.integer(ok_ct),
        stringsAsFactors = FALSE)
    }
    rm(cd)
  }
}
samples <- do.call(rbind, sample_rows)
ct_counts <- do.call(rbind, ct_rows)

# Atlas sequencing batch comes from the package's bundled sample table.
asm <- AtlasSampleMetadata
samples$seq_batch <- NA
is_atlas <- samples$dataset == "atlas"
samples$seq_batch[is_atlas] <- asm$seq_batch[match(samples$sample[is_atlas], asm$sample)]
raw_b <- res[res$kind == "counts-raw", c("dataset", "sample", "bytes")]
raw_b$sample <- as.integer(raw_b$sample)
samples <- merge(samples, raw_b, by = c("dataset", "sample"), all.x = TRUE)
samples$raw_MB <- round(samples$bytes / 1e6)
samples$bytes <- NULL
samples <- samples[order(match(samples$dataset, datasets), samples$sample), ]
write.csv(samples, file.path(out_dir, "samples.csv"), row.names = FALSE)
write.csv(ct_counts, file.path(out_dir, "celltype_counts.csv"), row.names = FALSE)

# Cell types with >= thr clean cells in every one of the given samples;
# returns the minimum count per sample, largest first.
shared_celltypes <- function(d, ss, thr) {
  cs <- ct_counts[ct_counts$dataset == d & ct_counts$sample %in% ss, ]
  per <- tapply(cs$cells, cs$celltype,
                function(v) if (length(v) < length(ss)) 0L else min(v))
  sort(per[per >= thr], decreasing = TRUE)
}

for (d in datasets) {
  s <- samples[samples$dataset == d, ]
  say("\n## ", d, ": samples")
  say_table(s[, setdiff(names(s), "dataset")])
  if (d == "atlas") {
    say("\nSamples per stage (distinct embryo pools):")
    tab <- aggregate(pool ~ stage, s, function(p) length(unique(p)))
    tab$samples <- as.integer(table(s$stage)[tab$stage])
    say_table(tab[, c("stage", "samples", "pool")])
  } else {
    say("\nSamples per stage x tomato:")
    say_table(as.data.frame.matrix(table(s$stage, s$tomato)))
    say("\nSamples per pool (stage, tomato):")
    by_pool <- split(s, paste(s$pool, s$stage))
    say_table(do.call(rbind, lapply(by_pool, function(p) data.frame(
      pool = p$pool[1], stage = p$stage[1],
      samples = paste(p$sample, collapse = ","),
      tomato = paste(p$tomato, collapse = ",")))))
  }
  for (st in sort(unique(s$stage))) {
    ss <- s$sample[s$stage == st]
    if (length(ss) < 2) next
    for (thr in c(50, 100)) {
      per <- shared_celltypes(d, ss, thr)
      say(sprintf("Stage %s (%d samples): %d cell types with >= %d cells in every sample (min per sample): %s",
                  st, length(ss), length(per), thr,
                  if (length(per)) paste0(names(per), " (", per, ")", collapse = ", ") else "-"))
    }
  }
}

# ---- Part A: separate 10x runs? Cell-barcode collisions within pools --------

# Two samples demultiplexed from one 10x channel cannot share a cell barcode
# (one barcode = one droplet). Separate channels share barcodes by chance:
# about n1 * n2 / W with W = 737,280 (10x whitelist size; approximate).
# Tal1 (separate runs per sample, soup profiles differ ~27x in Hb) is the
# positive control. Sequences are taken from the colData barcode column.
W <- 737280
say("\n## Separate 10x runs? Shared cell barcodes between samples of the same pool")
bc_rows <- list()
for (d in datasets) {
  s <- samples[samples$dataset == d, ]
  for (pl in unique(s$pool)) {
    ss <- s$sample[s$pool == pl]
    if (length(ss) < 2) next
    for (pr in combn(ss, 2, simplify = FALSE)) {
      a <- barcodes[[paste0(d, "/", pr[1])]]
      b <- barcodes[[paste0(d, "/", pr[2])]]
      if (is.null(a) || is.null(b)) next
      bc_rows[[length(bc_rows) + 1]] <- data.frame(
        dataset = d, pool = pl, sample_a = pr[1], sample_b = pr[2],
        tomato_a = s$tomato[s$sample == pr[1]], tomato_b = s$tomato[s$sample == pr[2]],
        cells_a = length(a), cells_b = length(b),
        shared_barcodes = length(intersect(a, b)),
        expected_if_separate = round(length(a) * length(b) / W, 1))
    }
  }
}
bc_tab <- do.call(rbind, bc_rows)
if (!is.null(bc_tab)) {
  bc_tab$verdict <- ifelse(bc_tab$shared_barcodes == 0 & bc_tab$expected_if_separate >= 5,
                           "same run (demultiplexed)",
                           ifelse(bc_tab$shared_barcodes > 0, "separate runs", "unclear"))
  write.csv(bc_tab, file.path(out_dir, "barcode_collisions.csv"), row.names = FALSE)
  say_table(bc_tab)
}

# ---- Verdict: comparable samples at a single stage --------------------------

# Number of unordered 4-vs-4 splits of the samples that are balanced: equal
# tomato+ counts in both groups (chimeras), and for each embryo pool and
# (atlas) sequencing batch the two groups differ by at most one sample.
balanced_splits <- function(s) {
  n <- nrow(s)
  if (n < 8) return(0L)
  if (choose(n, 4) * choose(n - 4, 4) > 2e6) return(NA_integer_)
  diff_ok <- function(v, a, b) all(abs(table(factor(v[a], unique(v))) -
                                         table(factor(v[b], unique(v)))) <= 1)
  count <- 0L
  for (a in combn(n, 4, simplify = FALSE)) {
    rest <- setdiff(seq_len(n), a)
    for (b in combn(rest, 4, simplify = FALSE)) {
      if (min(a) > min(b)) next          # count each unordered split once
      if (!all(is.na(s$tomato)) &&
          sum(s$tomato[a] == "TRUE") != sum(s$tomato[b] == "TRUE")) next
      if (!diff_ok(s$pool, a, b)) next
      if (!all(is.na(s$seq_batch)) && !diff_ok(s$seq_batch, a, b)) next
      count <- count + 1L
    }
  }
  count
}

raw_res <- res[res$kind == "counts-raw", ]
verdict <- list()
for (d in datasets) {
  s <- samples[samples$dataset == d, ]
  s <- s[!grepl("\\|", s$stage) & s$stage != "mixed_gastrulation", ]
  for (st in sort(unique(s$stage))) {
    ss <- s[s$stage == st, ]
    rr <- raw_res[raw_res$dataset == d & as.integer(raw_res$sample) %in% ss$sample, ]
    verdict[[length(verdict) + 1]] <- data.frame(
      dataset = d, stage = st, samples = nrow(ss),
      pools = length(unique(ss$pool)),
      tomato_pos_neg = if (all(is.na(ss$tomato))) "-" else
        paste0(sum(ss$tomato == "TRUE"), "/", sum(ss$tomato == "FALSE")),
      raw_available = if (nrow(rr) == nrow(ss)) "yes" else
        paste0("no (", nrow(rr), " of ", nrow(ss), ")"),
      raw_download_GB = round(sum(rr$bytes[!rr$cached], na.rm = TRUE) / 1e9, 2),
      balanced_4v4_splits = balanced_splits(ss),
      shared_ct_50 = length(shared_celltypes(d, ss$sample, 50)),
      shared_ct_100 = length(shared_celltypes(d, ss$sample, 100)))
  }
}
verdict <- do.call(rbind, verdict)
verdict$qualifies <- ifelse(verdict$samples >= 8 & grepl("^yes", verdict$raw_available) &
                              !is.na(verdict$balanced_4v4_splits) &
                              verdict$balanced_4v4_splits >= 1, "yes", "no")
write.csv(verdict, file.path(out_dir, "verdict.csv"), row.names = FALSE)
say("\n## Verdict per dataset and single stage (qualifies = >= 8 samples, raw for all, >= 1 balanced 4-vs-4 split)")
say_table(verdict)

# ---- Part B: droplets per sample from raw .rds headers ---------------------

# Streams an XDR-serialized, gzipped .rds and returns the Dim, the number of
# non-zeros (length of the x slot) and the class of a top-level S4 sparse
# matrix. Data vectors are skipped in chunks, never kept.
read_rds_dims <- function(path, chunk = 16L * 1024L^2) {
  con <- gzfile(path, "rb")
  on.exit(close(con))
  rd_int <- function(n = 1L) readBin(con, "integer", n, size = 4L, endian = "big")
  skip <- function(nbytes) {
    while (nbytes > 0) {
      got <- length(readBin(con, "raw", min(nbytes, chunk)))
      if (got == 0) stop("unexpected end of file")
      nbytes <- nbytes - got
    }
  }
  rd_len <- function() {
    n <- rd_int()
    if (n == -1L) {
      hi <- rd_int(); lo <- rd_int()
      n <- hi * 2^32 + (if (lo < 0) lo + 2^32 else lo)
    }
    n <- as.numeric(n)
    # A length read from a misaligned stream could be huge; data vectors are
    # only skipped, but anything materialised below is capped.
    if (n < 0 || n > 2^40) stop("implausible vector length ", n)
    n
  }
  syms <- character()
  rd_chars <- function() {  # CHARSXP body after its flags
    n <- rd_int()
    if (n == -1L) return(NA_character_)
    if (n < 0 || n > 1e6) stop("implausible string length ", n)
    rawToChar(readBin(con, "raw", n))
  }
  # Reads one item; returns its value for small vectors/symbols, else a
  # list(type, length) summary.
  rd_item <- function(keep = TRUE) {
    flags <- rd_int()
    type <- bitwAnd(flags, 255L)
    has_attr <- bitwAnd(flags, 512L) != 0
    has_tag <- bitwAnd(flags, 1024L) != 0
    val <- switch(as.character(type),
      "254" = NULL,                                     # NILVALUE_SXP
      "255" = {                                         # REFSXP
        idx <- bitwShiftR(flags, 8L)
        if (idx == 0L) idx <- rd_int()
        syms[idx]
      },
      "1" = { rd_int(); s <- rd_chars(); syms[length(syms) + 1] <<- s; s },  # SYMSXP
      "9" = rd_chars(),                                  # CHARSXP
      "10" = , "13" = {                                  # LGLSXP, INTSXP
        n <- rd_len()
        if (keep && n <= 16) rd_int(n) else { skip(4 * n); list(type = type, length = n) }
      },
      "14" = {                                           # REALSXP
        n <- rd_len()
        if (keep && n <= 16) readBin(con, "double", n, size = 8L, endian = "big")
        else { skip(8 * n); list(type = type, length = n) }
      },
      "16" = {                                           # STRSXP
        n <- rd_len()
        if (n > 1e8) stop("implausible character vector length ", n)
        if (keep && n <= 16) {
          vapply(seq_len(n), function(i) { rd_int(); rd_chars() }, "")
        } else {
          for (i in seq_len(n)) { rd_int(); rd_chars() }   # read and discard
          list(type = type, length = n)
        }
      },
      "19" = {                                           # VECSXP
        n <- rd_len()
        if (n > 1e6) stop("implausible list length ", n)
        lapply(seq_len(n), function(i) rd_item(keep = FALSE))
      },
      "2" = {                                            # LISTSXP (pairlist)
        out <- list()
        repeat {
          if (has_attr) rd_item(keep = FALSE)
          tag <- if (has_tag) rd_item() else ""
          out[[tag]] <- rd_item()
          flags <- rd_int()
          type <- bitwAnd(flags, 255L)
          if (type == 254L) break
          if (type != 2L) stop("unsupported pairlist tail, type ", type)
          has_attr <- bitwAnd(flags, 512L) != 0
          has_tag <- bitwAnd(flags, 1024L) != 0
        }
        has_attr <- FALSE
        out
      },
      "25" = list(),                                     # S4SXP: slots are attributes
      stop("unsupported SEXP type ", type))
    if (has_attr) {
      attrs <- rd_item()
      val <- if (is.list(val) && !length(val)) attrs else list(value = val, attributes = attrs)
    }
    val
  }
  if (!identical(readBin(con, "raw", 2L), charToRaw("X\n"))) stop("not an XDR rds file")
  ver <- rd_int(3L)
  if (ver[1] == 3L) readBin(con, "raw", rd_int())       # native encoding
  obj <- rd_item()
  cls <- obj[["class"]]
  if (is.list(cls)) cls <- cls$value
  nnz <- if (is.list(obj$x)) obj$x$length else length(obj$x)
  data.frame(class = as.character(cls[1]), nrow = obj$Dim[1], ncol = obj$Dim[2],
             nnz = nnz)
}

say("\n## Part B: droplets per sample from raw .rds headers")

# Validation 1: synthetic dgCMatrix with dimnames, written like the hub files.
set.seed(20260928)
m <- Matrix::rsparsematrix(300, 1234, density = 0.05)
m@x <- round(abs(m@x) * 10) + 1
dimnames(m) <- list(paste0("g", 1:300), paste0("c", 1:1234))
tmp <- tempfile(fileext = ".rds")
saveRDS(m, tmp)
v <- read_rds_dims(tmp)
ok1 <- identical(v$class, "dgCMatrix") && v$nrow == 300 && v$ncol == 1234 &&
  v$nnz == length(m@x)
say(sprintf("Synthetic dgCMatrix (300 x 1234, %d non-zeros): parsed %s %d x %d, %d non-zeros -> %s",
            length(m@x), v$class, v$nrow, v$ncol, v$nnz, if (ok1) "OK" else "MISMATCH"))
unlink(tmp)
if (!ok1) stop("read_rds_dims() failed on the synthetic matrix; stopping.")

want_raw <- res$kind == "counts-raw" &
  (res$cached | res$dataset %in% raw_dims_datasets |
     paste0(res$dataset, "/", res$sample) %in% raw_dims_samples)
dl_gb <- sum(res$bytes[want_raw & !res$cached], na.rm = TRUE) / 1e9
say(sprintf("Raw files to read: %d (%d to download, %.2f GB; cap %.1f GB)",
            sum(want_raw), sum(want_raw & !res$cached), dl_gb, max_download_gb))
if (dl_gb > max_download_gb) stop("Raw download exceeds MAX_DOWNLOAD_GB; stopping.")

# Validation 2 first: Tal1 sample 1 (cached) must give 679,262 droplets
# (Phase 3), otherwise stop before downloading anything.
tal1_k <- which(want_raw & res$dataset == "tal1-chimera" & res$sample == "1")
if (length(tal1_k) != 1) stop("Tal1 sample 1 raw file not available for validation; stopping.")
read_order <- c(tal1_k, setdiff(which(want_raw), tal1_k))

dims_rows <- list()
n_read_errors <- 0L
last_err <- ""
for (k in read_order) {
  d <- res$dataset[k]
  # ExperimentHub::cache explicitly: Biobase (attached by MouseGastrulationData)
  # masks cache() with an unrelated function that writes tmp_R_cache_*.RData.
  # Downloads only if not cached. The hub's storage server has dropped a
  # transfer mid-file (docs/decision_log.md, 2026-09-28); BiocFileCache removes the
  # partial file, so retry after 10, 30 and 60 s, and stop if all 3 fail.
  path <- NULL
  for (wait in c(0, 10, 30, 60)) {
    if (wait > 0) {
      say(sprintf("Download of %s failed (%s); retrying in %d s", res$id[k], last_err, wait))
      Sys.sleep(wait)
    }
    path <- tryCatch(unname(ExperimentHub::cache(eh[res$id[k]])),
                     error = function(e) { last_err <<- conditionMessage(e); NULL })
    if (!is.null(path)) break
  }
  if (is.null(path)) stop("Download of ", res$id[k], " failed after 3 retries: ", last_err)
  t0 <- Sys.time()
  if (!file.exists(path)) stop("cache() did not return a file for ", res$id[k], ": ", path)
  v <- tryCatch(read_rds_dims(path), error = function(e) {
    say("ERROR reading ", res$rdatapath[k], ": ", conditionMessage(e))
    n_read_errors <<- n_read_errors + 1L
    NULL
  })
  if (k == tal1_k) {
    ok2 <- !is.null(v) && v$ncol == 679262
    say("Validation 2: Tal1 sample 1 raw droplets ", if (is.null(v)) "unreadable" else v$ncol,
        " (Phase 3 recorded 679,262) -> ", if (ok2) "OK" else "MISMATCH")
    if (!ok2) stop("Validation 2 failed; stopping before reading candidate raw files.")
  }
  if (is.null(v)) next
  dims_rows[[length(dims_rows) + 1]] <- data.frame(
    dataset = d, sample = as.integer(res$sample[k]), v,
    seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1))
}
dims <- do.call(rbind, dims_rows)
if (!is.null(dims)) {
  write.csv(dims, file.path(out_dir, "raw_dims.csv"), row.names = FALSE)
  say_table(dims)
}
not_read <- setdiff(datasets, unique(dims$dataset))
if (length(not_read)) {
  say("Raw files not read (not cached; set RAW_DIMS_DATASETS to download): ",
      paste(not_read, collapse = ", "))
}

if (n_read_errors > 0) stop(n_read_errors, " raw file(s) could not be read; see above.")
say("\nDone.")
