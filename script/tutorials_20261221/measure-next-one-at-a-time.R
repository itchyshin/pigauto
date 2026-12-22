# Run from the package root: Rscript script/tutorials_20261221/measure-next-one-at-a-time.R
# Body mass of 300 birds, 60 sets of hidden values per gap pattern, ten new measurements.
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
options(pigauto.device = "cpu")
suppressMessages(suppressWarnings(pkgload::load_all(".", quiet = TRUE)))
data(avonet300, tree300, package = "pigauto", envir = environment())
measured <- avonet300["Mass"]
rownames(measured) <- avonet300$Species_Key
groups <- lapply(ape::subtrees(tree300), function(g) g$tip.label)
groups <- groups[lengths(groups) >= 8 & lengths(groups) <= 40]
fit <- function(traits) suppressWarnings(impute(traits, tree300, seed = 1, verbose = FALSE))
squared_error <- function(result, hidden)
  mean((log(completed_data(result)[hidden, "Mass"]) - log(measured[hidden, "Mass"]))^2)
compare_once <- function(i, pattern) {
  set.seed(i)
  hidden <- character(0)
  if (pattern == "scattered") hidden <- sample(tree300$tip.label, 120)
  while (length(hidden) < 120) hidden <- union(hidden, groups[[sample(length(groups), 1)]])
  traits <- measured
  traits[hidden, "Mass"] <- NA
  after <- function(birds) {
    traits[birds, "Mass"] <- measured[birds, "Mass"]
    squared_error(fit(traits), hidden)
  }
  result <- fit(traits)
  random <- replicate(6, after(sample(hidden, 10)))
  c(before = squared_error(result, hidden), random = mean(random),
    top_ten = after(suggest_next_observation(result, top_n = 10)$species),
    one_at_a_time = after(suggest_next_observation(result, top_n = 10, method = "one_at_a_time")$species))
}
for (pattern in c("scattered", "whole groups")) {
  s <- do.call(cbind, parallel::mclapply(1:60, compare_once, pattern = pattern, mc.cores = 4))
  cat(pattern, "\n")
  print(round(exp(sqrt(rowMeans(s))), 2))
  cat("beat random, of 60: top ten", sum(s["top_ten", ] < s["random", ]),
      " one at a time", sum(s["one_at_a_time", ] < s["random", ]), "\n")
}
