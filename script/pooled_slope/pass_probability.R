# How often would a method with known behaviour meet the three October criteria?
# Rule: script/validation_20261018/evaluate.R. The three criteria are treated as
# independent. The SE ratio's Monte Carlo error, 0.75 / sqrt(N), matches the
# campaign (about 0.034 at N = 500).
set.seed(1)
pass <- function(N, bias, se_ratio, cover, B = 20000) {
  z <- 1.96 / sqrt(N)
  b <- abs(rnorm(B, bias, 1 / sqrt(N))) + z <= 0.1
  s <- abs(rnorm(B, se_ratio, 0.75 / sqrt(N)) - 1) + 0.75 * z <= 0.1
  k <- rbinom(B, N, cover)
  lo <- qbeta(0.025, k, N - k + 1); hi <- qbeta(0.975, k + 1, N - k)
  mean(b & s & lo >= 0.925 & hi <= 0.975)
}
methods <- data.frame(bias = c(0, 0.03, 0.03, 0.05, 0.03),
                      se_ratio = c(1, 0.98, 0.97, 0.98, 0.97),
                      cover = c(0.95, 0.945, 0.94, 0.94, 0.935))
for (N in c(500, 2000, 4000)) {
  methods[[paste0("N", N)]] <- round(mapply(pass, N, methods$bias, methods$se_ratio, methods$cover), 3)
}
print(methods)
