# Version B, speed (issue 379): the fast score pass and the shortcuts around
# it must not change what is filled.

test_that("the score pass gives the numbers of the full tree pass", {
  set.seed(71); n <- 30
  top <- .tree2_topology(ape::rtree(n))                 # unequal depths
  for (K in c(2L, 5L)) {
    A <- t(chol(crossprod(matrix(rnorm(K^2), K)) / K + diag(0.1, K)))
    E <- crossprod(matrix(rnorm(K^2), K)) / K + diag(0.1, K)
    Y <- matrix(rnorm(n * K), n); Y[sample(n * K, 0.3 * n * K)] <- NA; Y[2, ] <- NA
    # some cells seen through an error; the errors of a species go together
    noise <- matrix(ifelse(runif(n * K) < 0.5, 0.4, 0), n)
    joint <- t(vapply(seq_len(n), function(i) {
      as.vector(0.5 * tcrossprod(sqrt(noise[i, ])) + diag(0.5 * noise[i, ], K))
    }, numeric(K^2)))
    for (X in list(matrix(1, n, 1L), cbind(1, rnorm(n)))) for (block in c(FALSE, TRUE)) {
      a <- if (block) {
        tree_reml2_block_cpp(Y, A, E, noise, joint, X, top$parent, top$child,
                             top$edge_length, top$sqrt_depth, TRUE)
      } else {
        tree_reml2_design_cpp(Y, A, E, noise, X, top$parent, top$child,
                              top$edge_length, top$sqrt_depth, TRUE)
      }
      b <- tree_reml2_score_cpp(Y, A, E, noise, if (block) joint else matrix(0, 0L, 0L), X,
                                top$parent, top$child, top$edge_length, top$sqrt_depth)
      low <- lower.tri(A, diag = TRUE); site <- !is.na(Y) & noise > 0
      expect_equal(b$nll, a$nll, tolerance = 1e-10)
      expect_equal(b$grad_A[low], a$grad_A[low], tolerance = 1e-8)
      expect_equal(b$grad_E, a$grad_E, tolerance = 1e-8)
      expect_equal(drop(b$beta), drop(a$beta), tolerance = 1e-8)
      expect_equal(b$mu, a$mu, tolerance = 1e-8)
      expect_equal(b$var[site], a$var[site], tolerance = 1e-8)
    }
  }
})

speed379 <- function() {
  set.seed(72); n <- 40; K <- 4
  tree <- ape::rcoal(n)
  U <- chol(stats::cov2cor(ape::vcv(tree)) + diag(1e-8, n))
  R <- matrix(0.5, K, K); diag(R) <- 1
  Z <- (sqrt(0.6) * crossprod(U, matrix(rnorm(n * K), n)) + sqrt(0.4) * matrix(rnorm(n * K), n)) %*% chol(R)
  dimnames(Z) <- list(tree$tip.label, letters[1:K])
  Z[sample(n * K, 40)] <- NA
  classes <- Z; classes[, 3] <- 1 + (Z[, 3] > 0); classes[, 4] <- findInterval(Z[, 4], c(-0.6, 0.6)) + 1
  list(tree = tree, num = Z, mix = classes, cuts = list(NULL, NULL, 0, c(-0.6, 0.6)))
}

test_that("fills stay the same when only the speed changes", {
  # Fills of the first hidden cells, taken when the prior of the correlations
  # got a centre and a spread for each pair. They change when the model or its
  # priors are changed on purpose; then take them from the new model.
  s <- speed379()
  num <- .joint_pmm_tree(s$num, s$tree)
  mix <- .joint_pmm_tree(s$mix, s$tree, cuts = s$cuts)
  h <- which(is.na(s$num))[seq(1, 40, by = 5)]
  expect_equal(num$mu[h], c(0.02308172, 1.231724, 0.268692, 0.03414993, -0.3695097,
                                -0.9089533, 0.3992521, 0.2162012), tolerance = 1e-4)
  expect_equal(sqrt(num$var[h]), c(0.6078092, 0.6823958, 0.6258339, 0.4525574, 0.4579566,
                                      0.589099, 0.6264854, 0.5262699), tolerance = 1e-3)
  expect_equal(mix$mu[h], c(0.2211463, 1.225273, 0.4241204, -0.4588073, -0.006384695,
                                -1.159351, 0.2634303, -0.4953561), tolerance = 1e-4)
  expect_equal(sqrt(mix$var[h]), c(0.6198336, 0.6586786, 0.6424751, 0.6030657, 0.5796628,
                                      0.8310672, 0.913079, 0.6469481), tolerance = 5e-3)
})

test_that("the variance of the fills carries the uncertainty of the covariances", {
  # taken from the passes of the information matrix; here made afresh
  s <- speed379(); h <- which(is.na(s$num))
  f <- .joint_pmm_tree(s$num, s$tree); f0 <- .joint_pmm_tree(s$num, s$tree, par_var = FALSE)
  en <- f$engine
  mu <- function(par) { m <- en$mats(par); en$pass(m$A, m$Sr, TRUE)$mu[en$hidden] }
  G <- vapply(seq_along(en$par), function(j) {
    e <- replace(numeric(length(en$par)), j, 1e-4); (mu(en$par + e) - mu(en$par - e)) / 2e-4
  }, numeric(length(h)))
  back <- matrix(NA_real_, nrow(s$num), ncol(s$num)); back[en$hidden] <- rowSums((G %*% en$V_par) * G)
  back <- sweep(back, 2L, en$scale^2, `*`)[order(en$ord), ]
  expect_equal((f$var - f0$var)[h], back[h], tolerance = 1e-3)
})
