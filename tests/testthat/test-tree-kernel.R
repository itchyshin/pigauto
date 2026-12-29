# The one-trait steps of the older model along the tree (.tree_kernel()) against the same steps from the table of all
# pairs of species (helper-dense-reference.R): lambda search, GLS mean and variance, fills and standard errors.
kernel_trees <- list(
  coalescent = function(n) ape::rcoal(n), uneven = function(n) ape::rtree(n),
  polytomy = function(n) ape::di2multi(ape::rcoal(n), tol = 0.05),
  zero = function(n) {t <- ape::rtree(n); t$edge.length[sample(length(t$edge.length), n %/% 5)] <- 0; t},
  twins = function(n) {t <- ape::rcoal(n); t$edge.length[t$edge[, 2] <= 6] <- 0; t},
  long = function(n) {t <- ape::rcoal(n); t$edge.length <- t$edge.length * 1e9; t})
kernel_case <- function(kind, n, gap, seed) {
  set.seed(seed)
  t <- kernel_trees[[kind]](n); t$tip.label <- paste0("s", sample(n))
  R <- phylo_cor_matrix(t)
  e <- eigen(R, symmetric = TRUE)
  y <- as.numeric(scale(0.8 * drop(e$vectors %*% (sqrt(pmax(e$values, 0)) * stats::rnorm(n))) + 0.6 * stats::rnorm(n))) + 3
  y[sample(n, round(gap * n))] <- NA
  spp <- sample(t$tip.label)                                   # (another order than that of the tree)
  list(y = y[match(spp, t$tip.label)], R = R[spp, spp], K = .tree_or_R(t, spp), tree = t, spp = spp)
}
off <- function(a, b) max(abs(a - b))

test_that("fills, standard errors, means and likelihood at a fixed lambda are those of the table", {
  for (kind in names(kernel_trees)) for (n in c(60L, 300L)) for (gap in c(0.3, 0.9)) {
    s <- kernel_case(kind, n, gap, seed = n)
    expect_true(.is_tree_kernel(s$K))
    for (nugget in c(1e-6, 1e-8)) for (lambda in c(0, 0.4, 0.999, 1)) {
      # Identical tips at lambda 1: the table loses digits there (below), not the tree.
      if (lambda == 1 && kind %in% c("zero", "twins")) next
      dense <- .dense_fill(s$y, s$R, lambda, nugget)
      tree <- bm_impute_col(s$y, s$K, nugget, lambda)
      expect_lt(off(dense$mu, tree$mu), 1e-8); expect_lt(off(dense$se, tree$se), 1e-8)
      expect_lt(abs(.dense_nll(s$y, s$R, lambda, nugget) - build_pagel_nll_cache(s$y, s$K, nugget)$nll(lambda)), 1e-8)
      a <- .mvn_gls_at_lambda(s$y, s$R, lambda, nugget); b <- .mvn_gls_at_lambda(s$y, s$K, lambda, nugget)
      expect_lt(abs(a$mean - b$mean), 1e-8); expect_lt(abs(a$var / b$var - 1), 1e-8)
    }
  }
})

test_that("the estimated lambda and the fills at it are those of the table", {
  for (kind in names(kernel_trees)) for (gap in c(0.3, 0.8)) for (nugget in c(1e-6, 1e-8)) {
    s <- kernel_case(kind, 120L, gap, seed = 7L)
    a <- bm_impute_col(s$y, s$R, nugget, "estimate"); b <- bm_impute_col(s$y, s$K, nugget, "estimate")
    expect_lt(abs(a$lambda_hat - b$lambda_hat), 1e-5)
    expect_lt(off(a$mu, b$mu), 1e-6); expect_lt(off(a$se, b$se), 1e-6)
  }
  s <- kernel_case("uneven", 90L, 0.3, seed = 3L)
  a <- bm_impute_col(s$y, s$R, lambda = "bayes"); b <- bm_impute_col(s$y, s$K, lambda = "bayes")
  expect_equal(a, b, tolerance = 1e-8)
  set.seed(1); a <- bm_impute_col(s$y, s$R, lambda = "cv"); set.seed(1); b <- bm_impute_col(s$y, s$K, lambda = "cv")
  expect_equal(a, b, tolerance = 1e-8)
})

test_that("identical tips at lambda 1: the standard error known in closed form", {
  # Tips 1 and 2 are the same point of the tree. With only the nugget between them, the variance of tip 2 given tip 1
  # and distant tips is about the nugget; the exact value is that of a 4-species table in simple fractions.
  t <- ape::read.tree(text = "((a:0,b:0):1,(c:1,d:1):0,e:1);")
  y <- c(a = 1, b = NA, c = 0, d = 2, e = -1)[t$tip.label]
  nugget <- 1e-8
  got <- .tree_one_trait(y, .tree_or_R(t, t$tip.label), 1, nugget, predict = TRUE)
  # All other correlations are 0, so mean = average, and b follows a: 1 / (1 + nugget) of its distance to the mean.
  expect_equal(got$mean, 0.5, tolerance = 1e-14)
  expect_equal(got$mu[2], 0.5 + 0.5 / (1 + nugget), tolerance = 1e-14)
  expect_equal(got$var[2] / (nugget / (1 + nugget)), 1, tolerance = 1e-10)
})

test_that("few or no values: the rules of the table route", {
  s <- kernel_case("uneven", 40L, 0.3, seed = 5L)
  for (left in c(0L, 1L, 4L, 5L, 9L, 10L)) {
    y <- s$y; y[setdiff(seq_along(y), utils::head(which(!is.na(y)), left))] <- NA
    expect_equal(bm_impute_col(y, s$K, lambda = "estimate"), bm_impute_col(y, s$R, lambda = "estimate"), tolerance = 1e-8)
    expect_equal(.mvn_gls_at_lambda(y, s$K, 0.5), .mvn_gls_at_lambda(y, s$R, 0.5), tolerance = 1e-8)
  }
  full <- ifelse(is.na(s$y), 0, s$y)
  expect_identical(bm_impute_col(full, s$K), bm_impute_col(full, s$R))
  # A trait with one value throughout: filled with it, without spread.
  flat <- ifelse(is.na(s$y), NA, 2)
  one <- bm_impute_col(flat, s$K)
  expect_equal(one$mu, rep(2, 40)); expect_equal(one$se, rep(0, 40), tolerance = 1e-7)
})

test_that("the compiled pass agrees with that of the joint model", {
  s <- kernel_case("uneven", 80L, 0.4, seed = 9L)
  top <- .tree2_topology(s$tree); y <- s$y[match(s$tree$tip.label, s$spp)]; lambda <- 0.7; nugget <- 1e-6
  one <- tree_one_trait_cpp(y, lambda, nugget, top$parent, top$child, top$edge_length, top$sqrt_depth, TRUE)
  two <- tree_reml2_cpp(matrix(y), matrix(sqrt(lambda)), matrix(1 - lambda + nugget), top$parent, top$child,
                        top$edge_length, top$sqrt_depth, TRUE)
  expect_equal(0.5 * (one$logdet + log(one$one) + one$quad + (one$n_obs - 1) * log(2 * pi)), two$nll, tolerance = 1e-10)
  expect_equal(one$mean, drop(two$beta), tolerance = 1e-10); expect_equal(one$mu, drop(two$mu), tolerance = 1e-10)
  # There the variance has the uncertainty of the mean and the nugget too.
  expect_true(all((drop(two$var) - one$var)[is.na(y)] > nugget * 0.999))
})

test_that("trees that the compiled code does not take keep the table", {
  t <- ape::rtree(12); t$edge.length[3] <- -0.01
  expect_true(is.matrix(.tree_or_R(t, t$tip.label)))
  t <- ape::rtree(12)
  expect_null(.tree_kernel(t, c(t$tip.label[-1], "other")))
  mixed <- t; at <- c(9:22, 1:8); mixed$edge <- t$edge[at, ]; mixed$edge.length <- t$edge.length[at]
  attr(mixed, "order") <- "cladewise"                            # (no longer true)
  z <- c(1, 3, NA, 2, 5, 4, NA, 7, 1, 0, 2, 6)
  expect_equal(bm_impute_col(z, .tree_or_R(mixed, t$tip.label)), bm_impute_col(z, .tree_or_R(t, t$tip.label)), tolerance = 1e-10)
  some <- .tree_kernel(t, t$tip.label[c(5, 2, 9, 1, 7, 3)])     # part of the species of the tree
  y <- c(1, 3, NA, 2, 5, 4)
  expect_equal(bm_impute_col(y, some), bm_impute_col(y, phylo_cor_matrix(t)[c(5, 2, 9, 1, 7, 3), c(5, 2, 9, 1, 7, 3)]), tolerance = 1e-8)
})

test_that("a joint fit of the older model from the tree is that from the table", {
  set.seed(12); t <- ape::rtree(70)
  L <- matrix(stats::rnorm(210), 70, 3, dimnames = list(t$tip.label, c("a", "b", "c")))
  L <- drop(t(chol(phylo_cor_matrix(t)))) %*% L; L[sample(210, 60)] <- NA; rownames(L) <- t$tip.label
  for (method in c("exact", "per_column")) for (lambda in c("estimate", "fixed_1")) for (cols in list(1:3, 1L)) {
    fit <- function(...) suppressMessages(fit_mvn_bm_inhouse(L[, cols, drop = FALSE], tree = t, lambda = lambda,
                                                             predict_method = method, predict_method_explicit = FALSE, ...))
    a <- fit(R = phylo_cor_matrix(t)); b <- fit()
    expect_equal(b$anc_recon, a$anc_recon, tolerance = 1e-6); expect_equal(b$anc_var, a$anc_var, tolerance = 1e-6)
    expect_equal(b$lambda_per_trait, a$lambda_per_trait, tolerance = 1e-5)
  }
})

test_that("which settings of the older model need no table of all pairs of species, and which still do", {
  set.seed(6); n <- 60; t <- ape::rtree(n); t$tip.label <- paste0("s", 1:n)
  z <- drop(t(chol(phylo_cor_matrix(t))) %*% stats::rnorm(n)); w <- stats::rnorm(n)
  d <- data.frame(a = z + 0.3 * w, b = w - z, row.names = t$tip.label)
  mix <- cbind(d, g = factor(ifelse(z > 0, "y", "n")), k = cut(w, 3, labels = c("u", "v", "x")), o = ordered(cut(z, 3, labels = 1:3)),
               n = stats::rpois(n, 4))
  for (j in names(mix)) mix[sample(n, 12), j] <- NA
  d <- mix[c("a", "b")]
  p <- exp(cbind(p1 = z, p2 = w, p3 = 0)); p <- p / rowSums(p); p[5:12, ] <- NA
  withr::local_options(pigauto.max_all_pairs = 20L)
  run <- function(...) suppressMessages(suppressWarnings(impute(..., seed = 1, verbose = FALSE)))
  none <- function(...) expect_false(anyNA(run(...)$completed))
  stops <- function(...) expect_error(run(...), "all pairs of 60 species")
  none(d, t, trait_model = "older"); none(d["a"], t, trait_model = "older"); none(mix, t, trait_model = "older")
  none(d, t, lambda_mode = "cv"); none(d, t, lambda_mode = "bayes"); none(mix, t, lambda_mode = "fixed_1")
  none(mix, t, predict_method = "per_column"); none(mix, t, em_iterations = 2L)
  none(cbind(d["a"], p), t, multi_proportion_groups = list(p = colnames(p)))
  none(mix["k"], t, trait_model = "older"); none(d, t, covariates = data.frame(x = w, row.names = t$tip.label), trait_model = "older")
  # Label propagation for a trait with two classes, and covariates for one trait at a time, still do.
  one <- d; one$b <- factor(ifelse(is.na(d$b), NA, "y"), levels = c("n", "y")); none(one, t); stops(one["b"], t)
  stops(mix["g"], t, trait_model = "older")
  # two classes beside a composition: both are in the joint model
  none(cbind(mix["g"], p), t, multi_proportion_groups = list(p = colnames(p)))
  stops(d, t, covariates = data.frame(x = w, row.names = t$tip.label), lambda_mode = "cv")
  stops(d["a"], t, covariates = data.frame(x = w, row.names = t$tip.label), trait_model = "older")
})

test_that("above the limit, a tree that needs the table for its branch lengths is refused with the reason", {
  tree <- withr::with_seed(1, ape::rtree(20)); tips <- tree$tip.label
  bad <- tree; bad$edge.length[3] <- -1e-8
  root <- tree; root$edge.length[] <- 1; root$edge.length[root$edge[, 1] == 21] <- 1
  root <- ape::bind.tree(root, structure(list(edge = matrix(c(2L, 1L), 1), tip.label = "at_root", edge.length = 0, Nnode = 1L), class = "phylo"))
  expect_true(is.matrix(.tree_or_R(bad, tips)))
  withr::local_options(pigauto.max_all_pairs = 10L)
  expect_true(.is_tree_kernel(.tree_or_R(tree, tips)))
  expect_error(.tree_or_R(bad, tips), "negative or missing branch length, or a species at no distance from the root")
  expect_error(.tree_or_R(root, root$tip.label), "negative or missing branch length, or a species at no distance from the root")
})

test_that("a likelihood that does not depend on lambda gives the lambda and fills of the table, not of rounding", {
  # one measured species in each of 12 pairs that join at the root
  tree <- ape::read.tree(text = paste0("(", paste(sprintf("(a%d:1,b%d:1):2", 1:12, 1:12), collapse = ","), ");"))
  spp <- tree$tip.label
  for (i in 1:4) {
    y <- stats::setNames(rep(NA_real_, 24), spp); y[paste0("a", 1:12)] <- withr::with_seed(i, stats::rnorm(12))
    a <- bm_impute_col(y, phylo_cor_matrix(tree)[spp, spp], lambda = "estimate")
    b <- bm_impute_col(y, .tree_kernel(tree, spp), lambda = "estimate")
    expect_equal(b$lambda_hat, a$lambda_hat, tolerance = 1e-8)
    expect_equal(b$mu, a$mu, tolerance = 1e-8); expect_equal(b$se, a$se, tolerance = 1e-8)
  }
})
