# WorldClim extract caches an all-NA row when the GBIF cache is absent; it is never revisited.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
g <- tempfile(); w <- tempfile(); dir.create(g); dir.create(w)
r1 <- pigauto:::.wc_extract_one("Quercus alba", g, w, rast_stack = NULL)
cat("first call n_extracted:", r1$n_extracted, "\n")
# GBIF cache now appears (e.g. user fixed the cache path / ran pull_gbif_centroids afterwards)
saveRDS(list(species = "Quercus alba", centroid_lat = 40, centroid_lon = -80, n_occurrences = 3L,
             points = data.frame(lat = c(40, 41, 39), lon = c(-80, -81, -79))),
        file.path(g, "Quercus_alba.rds"))
r2 <- pigauto:::.wc_extract_one("Quercus alba", g, w, rast_stack = NULL)   # no error, no re-extraction
cat("second call n_extracted:", r2$n_extracted, " all NA:", all(is.na(r2$bio_median)), "\n")
