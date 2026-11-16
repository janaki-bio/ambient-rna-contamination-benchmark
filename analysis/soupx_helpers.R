# soupx_helpers.R
# Low-memory SoupX setup, sourced by 02_soupx_comparison.R and its
# verification check. Stock SoupChannel(calcSoupProfile = TRUE) keeps the
# full raw droplet matrix and estimateSoup() subsets it three times
# (tod[, w]), which needs > 10 GiB for a 679k-droplet Tal1 sample.

# Soup profile computed exactly as SoupX::estimateSoup() does (droplets with
# soupRange[1] < UMIs < soupRange[2], default 0-100), but in one pass: a
# sparse matrix-vector product with a 0/1 droplet indicator, so the droplet
# columns are never copied. Returns the profile (est, counts; rows = genes)
# and the per-droplet UMI totals.
soup_profile <- function(tod, soupRange = c(0, 100)) {
  n_drop_umis <- Matrix::colSums(tod)
  in_range <- as.numeric(n_drop_umis > soupRange[1] & n_drop_umis < soupRange[2])
  counts <- as.vector(tod %*% in_range)
  list(profile = data.frame(row.names = rownames(tod),
                            est = counts / sum(counts), counts = counts),
       nDropUMIs = n_drop_umis)
}

# Build a SoupChannel without the raw matrix. SoupChannel() requires a tod;
# with calcSoupProfile = FALSE it is only stored and used for nDropUMIs, and
# nothing after estimateSoup() reads either. We pass the cells (a subset of
# the droplets), then set the profile and restore the object to what stock
# SoupX leaves after estimateSoup(): tod dropped (keepDroplets = FALSE) and
# nDropUMIs over all raw droplets.
soupx_channel <- function(toc, soup) {
  sc <- SoupX::SoupChannel(tod = toc, toc = toc, calcSoupProfile = FALSE)
  sc <- SoupX::setSoupProfile(sc, soup$profile)
  sc$tod <- NULL
  sc$nDropUMIs <- soup$nDropUMIs
  sc
}
