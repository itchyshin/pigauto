# GBIF "centroid" uses separate medians of lat and lon: wrong across the antimeridian.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
rec <- data.frame(decimalLatitude = c(-17.7, -17.8, -17.6, -17.9),
                  decimalLongitude = c(179.5, 179.9, -179.8, -179.6),   # Fiji, all within ~1 degree
                  hasGeospatialIssues = FALSE, basisOfRecord = "HUMAN_OBSERVATION")
print(pigauto:::.gbif_centroid_one(rec))
