# growth_sim: simulated growth rate of 300 species with four covariates, a peak, an interaction and weak
# phylogenetic signal. Made to show when the neural network of pigauto helps.
# Run in the package folder: Rscript data-raw/make_growth_sim.R
simulate_growth <- function(tree, seed) {
  set.seed(seed)
  n <- ape::Ntip(tree)
  d <- data.frame(species = tree$tip.label, temperature = round(stats::runif(n, 8, 40), 1),
                  rainfall = round(stats::runif(n, 200, 2500)), nitrogen = round(stats::runif(n, 0.05, 1), 2),
                  elevation = round(stats::runif(n, 0, 3000)))
  warm <- exp(-((d$temperature - 26) / 7)^2)                # best near 26 degrees
  wet <- stats::plogis((d$rainfall - 1100) / 200)           # dry below about 1,100 mm, wet above
  # rain helps only where it is warm, nitrogen helps up to a point, elevation does nothing
  effect <- 2 * warm * wet + 0.6 * tanh(4 * d$nitrogen)
  # what the covariates do not explain: 30% follows the tree
  L <- t(chol(ape::vcv(tree, corr = TRUE) + diag(1e-9, n)))
  rest <- 0.25 * (sqrt(0.3) * drop(L %*% stats::rnorm(n)) + sqrt(0.7) * stats::rnorm(n))
  d$growth <- round(exp(effect + rest), 2)
  d[c("species", "growth", "temperature", "rainfall", "nitrogen", "elevation")]
}
if (sys.nframe() == 0L) {
  load("data/tree300.rda")
  growth_sim <- simulate_growth(tree300, seed = 1)
  save(growth_sim, file = "data/growth_sim.rda", compress = "xz", version = 2)
}
