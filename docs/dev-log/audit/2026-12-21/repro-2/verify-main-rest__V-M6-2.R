# Verify M6-2: a missing GBIF cache is written to the WorldClim extract cache as an all-NA
# result and reused after the GBIF cache appears (refresh_cache = FALSE).
suppressMessages(pkgload::load_all(".", quiet = TRUE))
root <- tempfile("v_m62_"); gdir <- file.path(root, "gbif_typo"); edir <- file.path(root, "extracts")
sp <- "Puffinus tenuirostris"
r1 <- .wc_extract_one(sp, gbif_cache_dir = gdir, wc_extracts_dir = edir)
cat("call 1 (no GBIF cache): n_extracted =", r1$n_extracted, " reason cached =",
    readRDS(file.path(edir, paste0(.wc_cache_key(sp), ".rds")))$reason, "\n")
# Now the GBIF cache exists with 4 valid points
dir.create(gdir, recursive = TRUE)
saveRDS(list(species = sp, centroid_lat = -38, centroid_lon = 146, n_occurrences = 4L,
             points = data.frame(lat = c(-38, -39, -37.5, -40), lon = c(146, 147, 145.5, 148))),
        file.path(gdir, paste0(.gbif_cache_key(sp), ".rds")))
# Tiny synthetic 19-layer raster covering SE Australia
rs <- terra::rast(nrows = 10, ncols = 10, xmin = 140, xmax = 150, ymin = -45, ymax = -35, nlyrs = 19)
terra::values(rs) <- rep(seq_len(19), each = 100)
r2 <- .wc_extract_one(sp, gbif_cache_dir = gdir, wc_extracts_dir = edir, rast_stack = rs)
cat("call 2 (GBIF cache now valid, refresh=FALSE): n_extracted =", r2$n_extracted,
    " all NA:", all(is.na(r2$bio_median)), "\n")
r3 <- .wc_extract_one(sp, gbif_cache_dir = gdir, wc_extracts_dir = edir, rast_stack = rs, refresh_cache = TRUE)
cat("call 3 (refresh_cache=TRUE): n_extracted =", r3$n_extracted, " bio1 median =", r3$bio_median[1], "\n")
