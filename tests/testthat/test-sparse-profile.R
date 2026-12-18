test_that("profile REML agrees with dense restricted likelihood at both limits", {
  ns <- asNamespace("pigauto")
  set.seed(710)
  for (tree in list(ape::rtree(20), ape::rcoal(20))) {
    top <- ns$.sparse_tree_topology(tree)
    R <- cov2cor(ape::vcv(top$tree)[tree$tip.label, tree$tip.label])
    x <- matrix(rnorm(20), 20, 1)
    y <- as.vector(-.7 * x + rnorm(20))
    y[1:6] <- NA
    pairs <- cbind(x, y)
    pairs[is.na(y), 1] <- NA
    z <- c(y, x)
    obs <- which(is.finite(z))
    X <- kronecker(diag(2), matrix(1, 20, 1))[obs, ]
    for (l in c(.0001, .6, .9999)) {
      v <- ns$.sparse_profile_at(l, x, pairs, top)
      K <- l * R + (1-l) * diag(20)
      dense <- function(par) {
        vx <- exp(2 * par[1])
        b <- par[2]
        S <- matrix(c(exp(2 * par[3]) + b^2 * vx, b * vx, b * vx, vx), 2)
        V <- kronecker(S, K)[obs, obs]
        W <- solve(V)
        G <- crossprod(X, W %*% X)
        e <- z[obs] - X %*% solve(G, crossprod(X, W %*% z[obs]))
        .5 * as.numeric(determinant(V)$modulus + determinant(G)$modulus +
                          crossprod(e, W %*% e) + (length(obs)-2) * log(2*pi))
      }
      par <- unname(v[2:4])
      expect_equal(dense(par), unname(v[1]), tolerance = 1e-8)
      expect_equal(stats::optimHess(par, dense), diag(v[5:7]), tolerance = 1e-5)
      expect_true(all(v[5:7] > 0))
    }
  }
})

test_that("profile summaries match seeded completions in original units", {
  set.seed(55)
  tree <- ape::rtree(72)
  d <- data.frame(state = factor(rep(c("no", "yes"), 36)),
                  area = exp(rnorm(72)), row.names = rev(tree$tip.label))
  d$area[1:12] <- NA
  ids <- rownames(d)[c(4, 7, 15, 1)]
  args <- list(traits = d, tree = tree, engine = "sparse_joint",
               draws_method = "reml_profile", seed = 513L, m = 16L, targets = ids)
  before <- .Random.seed
  point <- do.call(pigauto::impute, args)
  mi <- do.call(pigauto::multi_impute, args)
  expect_identical(.Random.seed, before)
  expect_identical(pigauto::completed_data(point), mi$pooled_point)
  expect_identical(rownames(point$completed), ids)
  expect_identical(mi$pooled_point$state, d[ids, "state"])
  expect_identical(point$predictions$predictive_sd, as.vector(mi$se))
  draws <- vapply(mi$datasets, function(x) x$area, numeric(length(ids)))
  expect_equal(rowMeans(draws), mi$pooled_point$area)
  expect_equal(apply(draws, 1, sd), unname(mi$se[, "area"]))
  expect_true(all(draws > 0) && all(draws[3, ] == d$area[15]))
  expect_true(mi$profile$grid_error <= 1e-6)
  expect_identical(point$diagnostics$lambda_mode, mi$profile$lambda_mode)
  expect_output(print(mi), "prediction only")
  expect_error(pigauto::with_imputations(mi, identity), "prediction only")
  args$targets <- NULL
  args$traits <- d[, 2:1]
  full <- do.call(pigauto::multi_impute, args)
  for (i in seq_along(mi$datasets)) {
    expect_identical(mi$datasets[[i]], full$datasets[[i]][ids, names(d)])
  }
})

test_that("profile rejects incompatible inputs and unidentified parameters", {
  tree <- ape::stree(50)
  tree$edge.length <- rep(1, 50)
  set.seed(1)
  d <- data.frame(y = rnorm(50), x = rnorm(50), row.names = tree$tip.label)
  d$y[1:10] <- NA
  fit <- function(z, ...) pigauto::multi_impute(z, tree, engine = "sparse_joint",
                         draws_method = "reml_profile", m = 4L, ...)
  expect_error(fit(d), "identify lambda")
  expect_error(fit(d[-1, ]), "every tree tip")
  expect_error(fit(transform(d, x = replace(x, 1, NA))), "every tree tip")
  expect_error(fit(transform(d, y = y > 0)), "incomplete continuous")
  expect_error(fit(transform(d, z = x + 1)), "exactly two")
  expect_error(fit(transform(d, x = y)), "every tree tip")
  expect_error(fit(transform(d, x = as.numeric(is.na(y)))), "predictor variation")
  expect_error(fit(d, posterior_control = list(n_iter = 100L)), "Only targets")
  expect_error(pigauto::multi_impute(d, tree, draws_method = "reml_profile"), "sparse_joint")
  expect_error(pigauto::impute(d, tree, draws_method = "reml_profile"), "sparse_joint")
})

test_that("narrow profiles near the upper lambda limit are resolved", {
  set.seed(3140005L)
  tree <- ape::rtree(150)
  K <- cov2cor(ape::vcv(tree)[tree$tip.label, tree$tip.label])
  z <- t(chol(K)) %*% matrix(rnorm(300), 150)
  y <- .55 * z[, 1] + sqrt(1 - .55^2) * z[, 2]
  y[sample.int(150, 120)] <- NA
  d <- data.frame(y = y, x = z[, 1], row.names = tree$tip.label)
  mi <- pigauto::multi_impute(d, tree, engine = "sparse_joint",
                              draws_method = "reml_profile", m = 5L,
                              log_transform = FALSE, seed = 3L)
  expect_true(mi$profile$grid_error <= 1e-6)
  expect_true(mi$profile$lambda_mode > .98)
})
