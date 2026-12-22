catch_warnings <- function(expr) {
  w <- character()
  value <- withCallingHandlers(expr, warning = function(cond) {
    w <<- c(w, conditionMessage(cond))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = w)
}

surface_data <- function(n = 40L, seed = 61L) {
  withr::local_seed(seed)
  tree <- ape::rcoal(n)
  env <- stats::rnorm(n)
  traits <- data.frame(
    a = as.numeric(ape::rTraitCont(tree)) + env,
    b = as.numeric(ape::rTraitCont(tree)),
    row.names = tree$tip.label)
  traits$a[c(2L, 9L, 17L)] <- NA
  traits$b[c(4L, 11L)] <- NA
  list(tree = tree, traits = traits,
       covs = data.frame(env = env, row.names = tree$tip.label))
}

# ---- covariates --------------------------------------------------------------

test_that("impute() gives one plain warning when covariates are not used", {
  d <- surface_data()
  got <- catch_warnings(impute(d$traits, d$tree, covariates = d$covs,
                               gnn = FALSE, verbose = FALSE, seed = 1L))
  about <- grep("covariate|baseline route", got$warnings, value = TRUE)
  expect_length(about, 1L)
  expect_match(about, "`covariates` were not used to predict: a, b", fixed = TRUE)
  expect_match(about, "add each covariate to `traits` as a column", fixed = TRUE)
  plain <- catch_warnings(impute(d$traits, d$tree, gnn = FALSE,
                                 verbose = FALSE, seed = 1L))
  expect_equal(got$value$completed, plain$value$completed)
})

test_that("impute() is quiet about covariates it does use", {
  d <- surface_data()
  got <- catch_warnings(impute(d$traits["a"], d$tree, covariates = d$covs,
                               gnn = FALSE, verbose = FALSE, seed = 1L))
  expect_false(any(grepl("covariate", got$warnings)))
  plain <- catch_warnings(impute(d$traits["a"], d$tree, gnn = FALSE,
                                 verbose = FALSE, seed = 1L))
  expect_false(isTRUE(all.equal(got$value$completed, plain$value$completed)))
})

# ---- species_col with one row per species --------------------------------------

test_that("species_col with one row per species equals row names", {
  d <- surface_data()
  by_col <- data.frame(species = rownames(d$traits), d$traits, row.names = NULL)
  by_col <- by_col[rev(seq_len(nrow(by_col))), ]
  rows <- catch_warnings(impute(d$traits, d$tree, gnn = FALSE,
                                verbose = FALSE, seed = 1L))$value
  cols <- catch_warnings(impute(by_col, d$tree, species_col = "species",
                                gnn = FALSE, verbose = FALSE, seed = 1L))$value
  expect_false(cols$data$multi_obs)
  expect_named(cols$completed, c("species", "a", "b"))
  expect_identical(cols$completed$species, by_col$species)
  at <- match(by_col$species, rownames(rows$completed))
  expect_equal(cols$completed$a, rows$completed$a[at])
  expect_equal(cols$completed$b, rows$completed$b[at])
  expect_s3_class(suggest_next_observation(cols), "pigauto_active")
})

test_that("species_col still means repeated measurements when a species repeats", {
  d <- surface_data()
  by_col <- data.frame(species = rownames(d$traits), d$traits, row.names = NULL)
  pd <- preprocess_traits(rbind(by_col, by_col[1L, ]), d$tree,
                          species_col = "species")
  expect_true(pd$multi_obs)
})

test_that("covariates follow the species column, or the row order", {
  d <- surface_data()
  by_col <- data.frame(species = rownames(d$traits), d$traits, row.names = NULL)
  o <- rev(seq_len(nrow(by_col)))
  want <- preprocess_traits(d$traits, d$tree, covariates = d$covs)$covariates
  named <- data.frame(species = by_col$species, env = d$covs$env)
  pd1 <- preprocess_traits(by_col[o, ], d$tree, species_col = "species",
                           covariates = named)
  # Row names left over from reordering are not species names.
  pd2 <- preprocess_traits(by_col[o, ], d$tree, species_col = "species",
                           covariates = named[o, "env", drop = FALSE])
  expect_equal(pd1$covariates, want, ignore_attr = TRUE)
  expect_equal(pd2$covariates, want, ignore_attr = TRUE)
})

test_that("posterior draws keep the species column", {
  d <- surface_data()
  by_col <- data.frame(species = rownames(d$traits), d$traits, row.names = NULL)
  ctl <- list(n_iter = 60L, burnin = 20L, n_chains = 2L, max_extend = 0L)
  run <- function(x, sc) catch_warnings(multi_impute(
    x, d$tree, m = 2L, species_col = sc, draws_method = "posterior", seed = 3L,
    verbose = FALSE, posterior_control = ctl))$value
  cols <- run(by_col, "species")
  rows <- run(d$traits, NULL)
  expect_identical(cols$datasets[[1L]]$species, by_col$species)
  expect_equal(cols$datasets[[1L]]$a, rows$datasets[[1L]]$a)
  expect_identical(colnames(cols$imputed_mask), c("a", "b"))
})

# ---- one candidate at a time ---------------------------------------------------

test_that("one_at_a_time matches measuring each pick and scoring again", {
  withr::local_seed(71L)
  tree <- ape::rcoal(30L)
  R <- pigauto:::phylo_cor_matrix(tree)
  y <- stats::setNames(stats::rnorm(30L), tree$tip.label)
  y[sample(30L, 12L)] <- NA
  post <- pigauto:::bm_missing_cov(y, R)
  got <- pigauto:::suggest_one_at_a_time(
    list(list(trait = "y", type = "continuous", D = post$D,
              sigma2 = post$sigma2, species = names(y)[post$miss_idx])),
    top_n = 12L, by = "cell")
  z <- y
  for (i in seq_len(12L)) {
    now <- pigauto:::bm_missing_cov(z, R)
    score <- stats::setNames(pigauto:::bm_total_reduction(now$D),
                             names(z)[now$miss_idx])
    # Sister species can tie, so compare scores and not names.
    expect_equal(score[[got$species[i]]], max(score), tolerance = 1e-3)
    expect_equal(got$delta[i], post$sigma2 * max(score), tolerance = 1e-3)
    z[got$species[i]] <- stats::rnorm(1L)
  }
  expect_equal(sum(got$delta), post$sigma2 * sum(diag(post$D)), tolerance = 1e-3)
})

test_that("one_at_a_time is opt-in, starts at the same best and spreads out", {
  d <- surface_data()
  # A whole clade is missing, so its members rank together.
  clade <- ape::extract.clade(d$tree, max(d$tree$edge) - 25L)$tip.label
  d$traits$a[match(clade, rownames(d$traits))] <- NA
  res <- catch_warnings(impute(d$traits, d$tree, gnn = FALSE,
                               verbose = FALSE, seed = 1L))$value
  ranked <- suggest_next_observation(res, top_n = 5L)
  one <- suggest_next_observation(res, top_n = 5L, method = "one_at_a_time")
  expect_identical(ranked, suggest_next_observation(res, top_n = 5L, method = "ranked"))
  expect_named(one, names(ranked))
  expect_identical(one$species[1L], ranked$species[1L])
  expect_equal(one$delta[1L], ranked$delta[1L])
  expect_true(all(one$delta <= ranked$delta + 1e-9))

  by_sp <- suggest_next_observation(res, top_n = 200L, by = "species",
                                    method = "one_at_a_time")
  expect_named(by_sp, c("species", "delta_var_total", "delta_entropy_total",
                        "n_traits_missing"))
  gaps <- rowSums(is.na(d$traits))
  expect_setequal(by_sp$species, names(gaps)[gaps > 0])
  expect_equal(sum(by_sp$n_traits_missing), sum(gaps))
})

test_that("one_at_a_time says which traits it leaves out", {
  d <- surface_data()
  d$traits$k <- factor(rep(c("x", "y"), length.out = nrow(d$traits)))
  d$traits$k[5L] <- NA
  res <- catch_warnings(impute(d$traits, d$tree, gnn = FALSE,
                               verbose = FALSE, seed = 1L))$value
  expect_message(
    out <- suggest_next_observation(res, method = "one_at_a_time", top_n = 50L),
    "left out: k", fixed = TRUE)
  expect_false("k" %in% out$trait)
  expect_message(
    none <- suggest_next_observation(res, method = "one_at_a_time",
                                     types = "binary"), "left out: k")
  expect_equal(nrow(none), 0L)
})
