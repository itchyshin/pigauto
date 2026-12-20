test_that("joint profile backends match conditional means and full covariance", {
  ns <- asNamespace("pigauto")
  set.seed(972)
  for (tree in list(ape::rtree(22), ape::rcoal(22))) {
    top <- ns$.sparse_tree_topology(tree)
    R <- ns$.profile_dense_R(top)
    y <- matrix(rnorm(44), 22, 2)
    y[1:8, 1] <- NA
    x <- y[, 2, drop = FALSE]
    pairs <- y[, 2:1]
    pairs[1:8, 1] <- NA
    for (l in c(.0001, .6, .9999)) {
      expect_equal(ns$.profile_dense_at(l, x, pairs, R),
                   ns$.sparse_profile_at(l, x, pairs, top), tolerance = 1e-8)
      S <- matrix(c(2, -.4, -.4, 1), 2)
      # Account for estimating the unknown intercept in both backends.
      M <- 1:8
      O <- 9:22
      K <- l * R + (1 - l) * diag(22)
      W <- solve(K[O, O])
      D <- K[M, O] %*% W
      V <- K[M, M] - D %*% K[O, M] + tcrossprod(1 - rowSums(D)) / sum(W)
      V <- (2 - .4^2) * V
      sim <- matrix(0, nrow(tree$edge), 2)
      adjust <- function(u, dense) {
        z <- ns$.sparse_simulate(top, S, l, u)
        d <- if (dense) ns$.profile_dense_adjust(y, R, l, -.4, z) else
          ns$.sparse_adjust(y, top, S, l, z)
        d[M, 1]
      }
      mu <- adjust(sim, TRUE)
      expect_equal(mu, adjust(sim, FALSE), tolerance = 1e-8)
      for (dense in c(TRUE, FALSE)) {
        A <- vapply(seq_along(sim), function(i) {
          sim[i] <- 1
          adjust(sim, dense) - mu
        }, numeric(length(M)))
        expect_equal(tcrossprod(A), unname(V), tolerance = 1e-8)
      }
    }
  }
})

test_that("Classic profile opt-in reproduces joint draws with guards", {
  set.seed(962)
  tree <- ape::rtree(60)
  d <- data.frame(x = exp(rnorm(60)), y = exp(rnorm(60)),
                  row.names = rev(tree$tip.label))
  d$y[1:16] <- NA
  args <- list(traits = d, tree = tree, engine = "classic", draws_method = "reml_profile",
               m = 30L, log_transform = FALSE, seed = 681, targets = rownames(d)[c(14, 21, 8, 2)])
  before <- .Random.seed
  mi <- do.call(pigauto::multi_impute, args)
  fit <- do.call(pigauto::impute, args)
  expect_identical(before, .Random.seed)
  expect_identical(fit$engine, "classic")
  expect_identical(mi$engine, "classic")
  expect_output(print(mi), "Classic joint REML profile")
  expect_identical(pigauto::completed_data(fit), mi$pooled_point)
  expect_identical(fit$predictions$predictive_sd, as.vector(mi$se))
  expect_identical(mi$pooled_point[2, ], d[21, ])
  expect_error(pigauto::with_imputations(mi, identity), "prediction only")
  args$engine <- "sparse_joint"
  sparse <- do.call(pigauto::multi_impute, args)
  expect_equal(sparse$datasets, mi$datasets, tolerance = 1e-6)
  args$engine <- "classic"
  args$traits$x <- args$traits$x > 1
  expect_error(do.call(pigauto::impute, args), "two identity-scale continuous")
  expect_error(do.call(pigauto::multi_impute, args), "two identity-scale continuous")
  ns <- asNamespace("pigauto")
  expect_error(ns$.profile_dense_R(list(n_tip = 100000)), "workspace")
})

test_that("Classic fit-once and bootstrap preserve measured cells and pooling guard", {
  set.seed(904)
  tree <- ape::rtree(50)
  x <- data.frame(predictor = rnorm(50), response = rnorm(50), row.names = tree$tip.label)
  x$response[1:10] <- NA_real_
  args <- list(traits = x, tree = tree, engine = "classic", log_transform = FALSE,
               seed = 946L, verbose = FALSE)
  for (method in c("fit_once", "reml_bootstrap")) {
    args$draws_method <- method
    mi <- do.call(multi_impute, c(args, list(m = 12L)))
    fit <- do.call(impute, if (method == "fit_once") args else c(args, list(m = 12L)))
    expect_identical(fit$completed$response[11:50], x$response[11:50])
    expect_true(all(fit$predictions$predictive_sd[fit$predictions$status == "imputed"] > 0))
    expect_error(with_imputations(mi, identity), "prediction only")
    if (method == "reml_bootstrap") expect_identical(fit$completed, mi$pooled_point)
  }
})
