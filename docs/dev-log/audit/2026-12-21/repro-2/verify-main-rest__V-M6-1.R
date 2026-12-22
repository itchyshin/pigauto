# Verify M6-1: plain median longitude for records straddling the antimeridian.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
mk <- function(lat, lon) data.frame(decimalLatitude = lat, decimalLongitude = lon,
                                    hasGeospatialIssues = FALSE, basisOfRecord = "HUMAN_OBSERVATION")
# Aleutian-like cluster, even n, balanced split (3 east of 180, 3 west)
a <- .gbif_centroid_one(mk(rep(52, 6), c(177.2, 178.4, 179.6, -179.7, -178.9, -177.5)))
cat("balanced even split  centroid_lon =", a$centroid_lon, "\n")
# Same cluster, unbalanced (4 west, 2 east)
b <- .gbif_centroid_one(mk(rep(52, 6), c(178.4, 179.6, -179.7, -178.9, -177.5, -176.8)))
cat("unbalanced (4W/2E)   centroid_lon =", b$centroid_lon, "\n")
# Odd n, split 2E/1W
c3 <- .gbif_centroid_one(mk(rep(52, 3), c(179.2, 179.8, -179.6)))
cat("odd n (2E/1W)        centroid_lon =", c3$centroid_lon, "\n")
# How often does a random straddling cluster land > 10 degrees from every record?
set.seed(99)
bad <- replicate(5000, {
  n <- sample(2:40, 1)
  lon <- ((180 + rnorm(n, 0, 1.5)) + 180) %% 360 - 180     # cluster centred on 180
  cl <- .gbif_centroid_one(mk(rep(0, n), lon))$centroid_lon
  d <- abs(((lon - cl) + 180) %% 360 - 180)
  c(far = min(d) > 10, n_even = n %% 2 == 0, balanced = sum(lon < 0) == n / 2)
})
cat("fraction of straddling clusters with centroid >10 deg from all records:", mean(bad["far", ]), "\n")
cat("all such failures are even-n balanced splits:", all(bad["balanced", bad["far", ] == 1] == 1), "\n")
