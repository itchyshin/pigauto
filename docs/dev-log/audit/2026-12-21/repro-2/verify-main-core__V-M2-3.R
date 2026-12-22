# M2-3: estep_liability_binary NaN when the observation contradicts the prior by > ~38 SD.
pkgload::load_all(".", quiet = TRUE)
for (a in list(c(1, -39, 1), c(1, -0.02, 5e-4), c(0, 39, 1), c(1, 39, 1))) {
  r <- estep_liability_binary(a[1], a[2], a[3])
  cat(sprintf("y=%d mu=%g sd=%g -> mean %s var %s\n", a[1], a[2], a[3], format(r$mean), format(r$var)))
}
# Reachability probe: count NaN returns during em_offdiag EM fits (in-memory wrapper only)
ns <- asNamespace("pigauto"); orig <- get("estep_liability_binary", ns)
cnt <- new.env(); cnt$nan <- 0L; cnt$calls <- 0L; cnt$maxabs <- 0
assignInNamespace("estep_liability_binary", function(y, mu_prior, sd_prior) {
  r <- orig(y, mu_prior, sd_prior); cnt$calls <- cnt$calls + 1L
  cnt$maxabs <- max(cnt$maxabs, abs(mu_prior / sd_prior))
  if (is.nan(r$mean)) cnt$nan <- cnt$nan + 1L; r }, "pigauto")
for (s in 11:16) {
  set.seed(s); n <- 36
  tr <- ape::rcoal(n); tr$tip.label <- paste0("e", 1:n)
  z <- ape::rTraitCont(tr, "BM", sigma = 2)
  b1 <- factor(z > 0); b2 <- factor(z > 0.05)       # near-duplicate binaries
  df <- data.frame(b1 = b1, b2 = b2, m = z + rnorm(n, 0, 0.05), row.names = tr$tip.label)
  df$b1[sample(n, 5)] <- NA; df$m[sample(n, 5)] <- NA
  pd <- preprocess_traits(df, tr)
  r <- tryCatch(suppressMessages(suppressWarnings(
         fit_baseline(pd, tr, em_iterations = 4L, em_offdiag = TRUE))), error = function(e) e)
  cat(sprintf("seed %d: %s\n", s, if (inherits(r, "error")) conditionMessage(r) else "ok"))
}
cat(sprintf("estep_liability_binary calls %d, NaN returns %d, max |mu/sd| seen %.1f\n",
            cnt$calls, cnt$nan, cnt$maxabs))
