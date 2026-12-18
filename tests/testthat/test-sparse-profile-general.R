test_that("multi-trait profile draws match the corresponding prediction summaries", {
  for (k in 3:5) {
    set.seed(460278)
    tree <- ape::rtree(150)
    ns <- asNamespace("pigauto")
    s <- .6^abs(outer(seq_len(k), seq_len(k), "-"))
    y <- ns$.sparse_simulate(ns$.sparse_tree_topology(tree), s, .99)
    p <- seq(.5, .2, length.out = k)
    for (j in seq_len(k)) y[sample.int(150, round(150 * p[j])), j] <- NA
    rownames(y) <- tree$tip.label
    colnames(y) <- paste0("x", seq_len(k))
    x <- as.data.frame(y)
    args <- list(traits = x, tree = tree, engine = "sparse_joint",
                 draws_method = "reml_profile", m = 16L,
                 log_transform = FALSE, seed = 79L)
    original <- .Random.seed
    fit <- do.call(pigauto::multi_impute, args)
    rows <- c(which(is.na(y[, 1]))[3:1], which(!is.na(y[, 1]))[1:4])
    args$targets <- rownames(x)[rows]
    point <- do.call(pigauto::impute, args)
    expect_identical(.Random.seed, original)
    expect_identical(point$completed, fit$pooled_point[rows, , drop = FALSE])
    expect_equal(point$predictions$predictive_sd, as.vector(fit$se[rows, ]))
    expect_true(all(vapply(fit$datasets, function(z) {
      all(is.finite(as.matrix(z))) && all(as.matrix(z)[!is.na(y)] == y[!is.na(y)])
    }, TRUE)))
    expect_error(pigauto::with_imputations(fit, identity), "prediction only")
    if (k == 5) expect_true(abs(fit$profile$lambda_mode - .9937037) < 2e-5)
  }
})

test_that("general profile requires only incomplete continuous traits", {
  set.seed(483)
  tree <- ape::rtree(60)
  x <- as.data.frame(matrix(rnorm(360), 60))
  rownames(x) <- tree$tip.label
  x[1:3, ] <- NA
  fit <- function(z) pigauto::multi_impute(
    z, tree, engine = "sparse_joint", draws_method = "reml_profile",
    m = 4L, seed = 3L, log_transform = FALSE
  )
  expect_error(fit(x), "3-5 partially observed")
  expect_error(fit(transform(x[1:3], V1 = V1 > 0)), "3-5 partially observed")
  expect_error(fit(transform(x[1:3], V1 = rnorm(60))), "3-5 partially observed")
})
