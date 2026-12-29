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
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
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

test_that("the covariate warning is right about zero-inflated counts", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  d <- surface_data(60L)
  withr::local_seed(5L)
  z <- data.frame(zi = stats::rpois(60L, exp(1 + d$covs$env)) *
                    stats::rbinom(60L, 1L, 0.7), row.names = d$tree$tip.label)
  z$zi[c(3L, 20L, 41L)] <- NA
  run <- function(covs) catch_warnings(impute(
    z, d$tree, covariates = covs, trait_types = c(zi = "zi_count"),
    gnn = FALSE, verbose = FALSE, seed = 1L))
  got <- run(d$covs)
  about <- grep("`covariates`", got$warnings, value = TRUE)
  expect_length(about, 1L)
  expect_match(about, "used for the size of the count, but not for whether it is zero: zi")
  expect_no_match(about, "were not used to predict")
  expect_false(isTRUE(all.equal(got$value$completed, run(NULL)$value$completed)))
})

test_that("impute() warns when too few values are measured to use covariates", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  d <- surface_data(20L)
  x <- d$traits["a"]
  x$a[-(1:7)] <- NA
  got <- catch_warnings(impute(x, d$tree, covariates = d$covs, gnn = FALSE,
                               missing_frac = 0, verbose = FALSE, seed = 1L))
  # The gaps then get the average, so the warning must say that, not only that
  # the covariates were left out.
  expect_true(any(grepl("could not be used to predict: a.", got$warnings, fixed = TRUE)))
  expect_true(any(grepl("average of the measured values", got$warnings, fixed = TRUE)))
})

test_that("traits without gaps are not named in the covariate warning", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  d <- surface_data()
  d$traits$b[is.na(d$traits$b)] <- 0
  got <- catch_warnings(impute(d$traits, d$tree, covariates = d$covs,
                               gnn = FALSE, verbose = FALSE, seed = 1L))
  expect_true(any(grepl("not used to predict: a. With", got$warnings, fixed = TRUE)))
})

test_that("multi_impute_trees() repeats no technical covariate warning", {
  withr::local_options(pigauto.joint_model = "shared")   # about the older model
  d <- surface_data(24L)
  got <- catch_warnings(multi_impute_trees(
    d$traits, trees = list(d$tree, d$tree), m_per_tree = 2L, gnn = FALSE,
    share_gnn = TRUE, covariates = d$covs, verbose = FALSE, seed = 1L, draws_method = "mc_dropout"))
  expect_length(grep("`covariates` were not used", got$warnings), 1L)
  expect_false(any(grepl("baseline route", got$warnings)))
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

test_that("row numbers are never taken for numeric species names", {
  d <- surface_data()
  withr::local_seed(8L)
  d$tree$tip.label <- as.character(sample(40L))
  x <- data.frame(species = d$tree$tip.label, a = stats::rnorm(40L),
                  env = d$covs$env)[sample(40L), ]
  pd <- preprocess_traits(x[c("species", "a")], d$tree, species_col = "species",
                          covariates = x["env"])
  expect_equal(as.numeric(pd$covariates[, 1L]),
               as.numeric(scale(x$env[match(pd$species_names, x$species)])))
})

test_that("a misspelt covariate species stops with species_col too", {
  d <- surface_data()
  by_col <- data.frame(species = rownames(d$traits), d$traits, row.names = NULL)
  rownames(d$covs)[7L] <- "typo"
  expect_error(preprocess_traits(by_col, d$tree, species_col = "species",
                                 covariates = d$covs), "Unmatched species")
})

test_that("missing names stop, and repeats outside the tree do not matter", {
  d <- surface_data()
  by_col <- data.frame(species = rownames(d$traits), d$traits, row.names = NULL)
  extra <- by_col[c(1L, 1L), ]
  extra$species <- "elsewhere"
  pd <- suppressWarnings(preprocess_traits(rbind(by_col, extra), d$tree,
                                           species_col = "species"))
  expect_false(pd$multi_obs)
  expect_equal(pd$n_obs, 40L)
  by_col$species[3L] <- NA
  expect_error(preprocess_traits(by_col, d$tree, species_col = "species"),
               "missing species names")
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
    score <- stats::setNames(pigauto:::bm_total_reduction(now$D, 1),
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

test_that("the default ranking is the original formula, bit for bit", {
  original <- function(y, R) {
    o <- which(!is.na(y)); m <- which(is.na(y))
    L <- chol(R[o, o] + diag(1e-6, length(o)))
    cs <- function(b) backsolve(L, forwardsolve(t(L), b))
    e <- y[o] - sum(cs(y[o])) / sum(cs(rep(1, length(o))))
    sigma2 <- as.numeric(crossprod(e, cs(e))) / max(length(o) - 1L, 1L)
    D <- R[m, m] - crossprod(R[o, m], cs(R[o, m]))
    out <- pmax(as.numeric(sigma2 * colSums(D^2) / diag(D)), 0)
    stats::setNames(out, names(y)[m])
  }
  withr::local_seed(91L)
  for (i in 1:5) {
    tree <- ape::rcoal(32L)
    y <- stats::setNames(stats::rnorm(32L), tree$tip.label)
    y[sample(32L, 10L)] <- NA
    R <- pigauto:::phylo_cor_matrix(tree)
    expect_identical(pigauto:::bm_variance_reduction(y, R), original(y, R))
  }
})
