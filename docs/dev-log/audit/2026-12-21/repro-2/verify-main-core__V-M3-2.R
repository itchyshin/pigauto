# M3-2: split_val_cal_conf() halves each latent column independently; for zi_count
# calibration reads the gate column lc[1] of val_mask_cal, conformal reads lc[2] of val_mask_conf.
pkgload::load_all(".", quiet = TRUE)
set.seed(424); n <- 220
tr <- ape::rcoal(n); tr$tip.label <- paste0("w", 1:n)
lat <- ape::rTraitCont(tr, "BM")[tr$tip.label]
cnt <- as.integer(ifelse(lat > 0, rpois(n, 6) + 1L, 0L))
pd <- preprocess_traits(data.frame(k = cnt, row.names = tr$tip.label), tr, trait_types = c(k = "zi_count"))
sp <- make_missing_splits(pd$X_scaled, missing_frac = 0.5, val_frac = 0.5, seed = 77, trait_map = pd$trait_map)
lc <- pd$trait_map[[1]]$latent_cols
vm <- matrix(FALSE, n, 2); vm[sp$val_idx] <- TRUE
cat("val rows gate col:", sum(vm[, lc[1]]), " mag col:", sum(vm[, lc[2]]),
    " same rows:", identical(vm[, lc[1]], vm[, lc[2]]), "\n")
s <- split_val_cal_conf(vm, conformal_split_val = TRUE, min_val_cells = 10L, seed = 9L)
cal_rows  <- which(s$val_mask_cal[, lc[1]])     # rows calibrate_gates() uses (gate column)
conf_rows <- which(s$val_mask_conf[, lc[2]])    # rows compute_conformal_scores() uses (magnitude column)
cat(sprintf("calibration rows %d, conformal rows %d, rows in BOTH %d (expected 0)\n",
            length(cal_rows), length(conf_rows), length(intersect(cal_rows, conf_rows))))
nz <- which(pd$X_scaled[, lc[1]] == 1)
cat(sprintf("of the conformal rows that actually score (non-zero), %d also chose the gate\n",
            length(intersect(intersect(cal_rows, conf_rows), nz))))
