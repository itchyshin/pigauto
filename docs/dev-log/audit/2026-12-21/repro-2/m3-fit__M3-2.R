# Run from repo root. conformal_split_val = TRUE: cal half and conformal half are drawn
# independently per latent column, but zi_count calibration reads column 1 (gate) and
# conformal scoring reads column 2 (magnitude), so the "disjoint" halves overlap.
pkgload::load_all(".", quiet = TRUE)
set.seed(1)
n <- 400
tree <- ape::rcoal(n); tree$tip.label <- paste0("s", seq_len(n))
x <- ape::rTraitCont(tree, sigma = 1)[tree$tip.label]
cnt <- as.integer(ifelse(x > median(x) - 1, rpois(n, 20), 0L))
df <- data.frame(zc = cnt, row.names = tree$tip.label)
pd <- preprocess_traits(df, tree, trait_types = c(zc = "zi_count"))
sp <- make_missing_splits(pd$X_scaled, missing_frac = 0.6, val_frac = 0.6, seed = 2, trait_map = pd$trait_map)
vm <- matrix(FALSE, n, 2); vm[sp$val_idx] <- TRUE
cat("val cells col1/col2:", sum(vm[,1]), sum(vm[,2]), "\n")
r <- split_val_cal_conf(vm, TRUE, 10L, 5L)
cal_rows  <- which(r$val_mask_cal[, 1])    # rows calibrate_gates() uses (lc[1])
conf_rows <- which(r$val_mask_conf[, 2])   # rows compute_conformal_scores() scores (lc[2])
cat("cal rows:", length(cal_rows), " conf rows:", length(conf_rows),
    " overlap:", length(intersect(cal_rows, conf_rows)), "\n")
