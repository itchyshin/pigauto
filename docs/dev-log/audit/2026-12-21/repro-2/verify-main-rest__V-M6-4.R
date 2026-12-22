# Verify M6-4: rgbif::name_backbone() (as called in .gbif_fetch_one) returns a higher-rank
# usageKey for a name with no species-level match; pigauto only checks usageKey for NULL.
b <- tryCatch(rgbif::name_backbone(name = "Quercus fictitiaxyz"), error = function(e) e)
if (inherits(b, "error")) { cat("live GBIF unavailable:", conditionMessage(b), "\n") } else {
  keep <- intersect(c("usageKey", "matchType", "rank", "scientificName", "canonicalName", "genus"), names(b))
  print(as.data.frame(b)[, keep, drop = FALSE])
  cat("usageKey is NULL (pigauto's only guard)?", is.null(b$usageKey), "\n")
}
# Offline check of the code path with mocks: a HIGHERRANK match proceeds to the occurrence fetch
suppressMessages(pkgload::load_all(".", quiet = TRUE))
seen <- NULL
res <- testthat::with_mocked_bindings(
  testthat::with_mocked_bindings(
    withCallingHandlers(
      pull_gbif_centroids("Quercus fictitiaxyz", cache_dir = file.path(tempdir(), "m64"),
                          sleep_ms = 0L, verbose = FALSE),
      warning = function(w) cat("WARNING:", conditionMessage(w), "\n")),
    .gbif_fetch_page = function(taxon_key, offset, limit) {
      seen <<- c(seen, taxon_key)
      if (offset > 0) return(data.frame())
      data.frame(decimalLatitude = c(40, 35, 50), decimalLongitude = c(-80, 10, 120),
                 hasGeospatialIssues = FALSE, basisOfRecord = "HUMAN_OBSERVATION")
    }, .package = "pigauto"),
  name_backbone = function(...) list(usageKey = 2877951L, matchType = "HIGHERRANK", rank = "GENUS"),
  .package = "rgbif")
cat("taxonKey used for occurrence fetch:", unique(seen), "\n"); print(res)
