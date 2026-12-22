# Ordinal E-step with the default plug-in prior N(0,1): upper classes of a many-level ordinal
suppressMessages(pkgload::load_all(".", quiet = TRUE))
K <- 12; th <- seq_len(K - 1) - 0.5
for (k in c(8, 9, 10, 11, 12)) {
  r <- estep_liability_ordinal(k, th, 0, 1)
  # exact via upper-tail pnorm (lower.tail = FALSE)
  a <- th[k - 1]; 
  exact <- if (k == K) dnorm(a) / pnorm(a, lower.tail = FALSE) else NA
  cat(sprintf("K=12 class %2d: lower cut %.1f  mean=%.4g  var=%.4g  (exact mean for top class = %s)\n",
              k, a, r$mean, r$var, format(exact, digits = 4)))
}
# end to end through the dispatcher and the liability matrix
set.seed(3); n <- 40
tr <- ape::rcoal(n); tr$tip.label <- paste0("s", 1:n)
o <- factor(sample(1:12, n, TRUE), levels = 1:12, ordered = TRUE)
df <- data.frame(o = o, x = rnorm(n)); rownames(df) <- tr$tip.label
pd <- preprocess_traits(df, tr)
L <- build_liability_matrix(pd)
print(summary(as.numeric(L$X_liab[, 1])))
print(table(o)[c("10","11","12")])
jt <- tryCatch(fit_joint_threshold_baseline(pd, tr, splits = NULL), error = function(e) conditionMessage(e))
if (is.character(jt)) cat("joint fit error:", jt, "\n") else {
  print(summary(as.numeric(jt$mu_liab[, 1]))); print(summary(as.numeric(jt$mu_liab[, 2])))
}
b <- fit_baseline(pd, tr)
print(round(head(b$mu, 8), 2))
