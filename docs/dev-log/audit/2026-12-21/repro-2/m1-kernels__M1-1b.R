# End-to-end: joint solver K=2 independent BM traits, 40 tips, 25% missing; z-score sd by predict_method
pkgload::load_all(".", quiet=TRUE)
z <- list(per_column=c(), exact=c())
for (s in 1:30) {
  set.seed(s); n <- 40
  tr <- ape::rcoal(n); tr$tip.label <- paste0("t",1:n)
  Y <- cbind(a=as.numeric(ape::rTraitCont(tr,"BM")), b=as.numeric(ape::rTraitCont(tr,"BM")))
  rownames(Y) <- tr$tip.label
  L <- Y; idx <- sample(length(Y), 20); L[idx] <- NA
  for (pm in c("per_column","exact")) {
    f <- suppressWarnings(fit_mvn_bm_inhouse(L, tree=tr, predict_method=pm))
    z[[pm]] <- c(z[[pm]], (Y[idx]-f$anc_recon[idx])/sqrt(f$anc_var[idx]))
  }
}
cat("sd(z) per_column:", round(sd(z$per_column),2), " exact:", round(sd(z$exact),2), " (calibrated = 1)\n")
