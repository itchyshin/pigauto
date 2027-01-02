# Version B, speed (issue 379): the fast score pass and the shortcuts around
# it must not change what is filled.

test_that("the score pass gives the numbers of the full tree pass", {
  set.seed(71); n <- 30
  top <- .tree2_topology(ape::rtree(n))                 # unequal depths
  for (K in c(2L, 5L, 1L, 12L, 13L)) {                      # (12: the most that the pass without allocation takes)
    A <- t(chol(crossprod(matrix(rnorm(K^2), K)) / K + diag(0.1, K)))
    E <- crossprod(matrix(rnorm(K^2), K)) / K + diag(0.1, K)
    Y <- matrix(rnorm(n * K), n); Y[sample(n * K, 0.3 * n * K)] <- NA; Y[2, ] <- NA; Y[3, ] <- seq_len(K) / K
    # some cells seen through an error; the errors of a species go together
    noise <- matrix(ifelse(runif(n * K) < 0.5, 0.4, 0), n)
    joint <- t(matrix(vapply(seq_len(n), function(i) {
      as.vector(0.5 * tcrossprod(sqrt(noise[i, ])) + diag(0.5 * noise[i, ], K))
    }, numeric(K^2)), K^2))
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
      expect_identical(tree_reml2_score_cpp(Y, A, E, noise, if (block) joint else matrix(0, 0L, 0L), X, top$parent,
                                            top$child, top$edge_length, top$sqrt_depth, TRUE)$nll, b$nll)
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

test_that("the pass for the curvature gives the numbers of the full matrices", {
  set.seed(73); n <- 14; K <- 3; h <- 1e-5
  tree <- ape::rtree(n); top <- .tree2_topology(tree)
  A <- t(chol(crossprod(matrix(rnorm(K^2), K)) / K + diag(0.1, K)))
  E <- crossprod(matrix(rnorm(K^2), K)) / K + diag(0.1, K)
  Y <- matrix(rnorm(n * K), n); Y[sample(n * K, 12)] <- NA; Y[2, ] <- NA
  noise <- matrix(ifelse(runif(n * K) < 0.5, 0.4, 0), n); X <- cbind(1, rnorm(n))
  low <- lower.tri(E, diag = TRUE); np <- sum(low); D <- diag(2 * np)
  info <- function(y, expected) {
    tree_reml2_info_cpp(y, A, E, noise, matrix(0, 0L, 0L), X, top$parent, top$child,
                        top$edge_length, top$sqrt_depth, D, TRUE, expected)
  }
  # the two covariances after a step h in their entry j
  moved <- function(j, h) {
    S <- list(tcrossprod(A), E); k <- (j > np) + 1L
    e <- matrix(0, K, K); e[low][j - (k - 1L) * np] <- h
    S[[k]] <- S[[k]] + e + t(e) - diag(diag(e)); S
  }
  C <- ape::vcv(top$tree) / tcrossprod(top$sqrt_depth)
  V <- function(S) S[[1L]] %x% C + S[[2L]] %x% diag(n) + diag(as.vector(noise))
  o <- which(!is.na(Y)); XX <- (diag(K) %x% X)[o, ]
  Vi <- solve(V(moved(1L, 0))[o, o])
  # (the slopes have the prior N(0, 2.5^2), the intercepts none)
  P <- Vi - Vi %*% XX %*% solve(t(XX) %*% Vi %*% XX + diag(rep(c(0, 1 / 2.5^2), K)), t(XX) %*% Vi)
  dV <- lapply(seq_len(2 * np), function(j) (V(moved(j, 1)) - V(moved(j, 0)))[o, o])
  r <- vapply(dV, function(d) drop(d %*% P %*% Y[o]), numeric(length(o)))
  a <- info(Y, FALSE)
  expect_equal(a$H, t(r) %*% P %*% r / 2, tolerance = 1e-8)
  # derivatives of the fills, against differences
  fill <- function(S) {
    tree_reml2_design_cpp(Y, t(chol(S[[1L]])), S[[2L]], noise, X, top$parent, top$child,
                          top$edge_length, top$sqrt_depth, TRUE)$mu[is.na(Y)]
  }
  G <- vapply(seq_len(2 * np), function(j) (fill(moved(j, h)) - fill(moved(j, -h))) / (2 * h),
              numeric(sum(is.na(Y))))
  expect_equal(a$G, G, tolerance = 1e-6)
  # expected information: the data do not matter, and R's random numbers are left alone
  seed <- .Random.seed
  expect_equal(info(Y, TRUE)$H, info(100 * Y, TRUE)$H)
  expect_identical(.Random.seed, seed)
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
  # got weights for the direction of each pair (mix: when the cut points of an
  # ordered trait were fitted). They change when the model or its
  # priors are changed on purpose; then take them from the new model.
  s <- speed379()
  num <- .joint_pmm_tree(s$num, s$tree)
  mix <- .joint_pmm_tree(s$mix, s$tree, cuts = s$cuts)
  h <- which(is.na(s$num))[seq(1, 40, by = 5)]
  expect_equal(num$mu[h], c(0.007501817, 1.222576, 0.2718972, 0.03609533, -0.3736973,
                            -0.8764056, 0.4034902, 0.229715), tolerance = 1e-4)
  expect_equal(sqrt(num$var[h]), c(0.6200655, 0.6938416, 0.6383598, 0.4521884, 0.458365,
                                   0.5881334, 0.6230564, 0.5222771), tolerance = 1e-3)
  expect_equal(mix$mu[h], c(0.1850796, 1.192355, 0.3873434, -0.4789794, -0.02169264,
                            -1.027482, 0.3614552, -0.4970571), tolerance = 1e-4)
  expect_equal(sqrt(mix$var[h]), c(0.6311093, 0.6712631, 0.6541562, 0.6114348, 0.5896966,
                                   0.8621052, 0.9426669, 0.6828189), tolerance = 5e-3)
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

test_that("a class that never differs within species is fitted as one row", {
  s <- speed379(); n <- length(s$tree$tip.label); sp <- rep(seq_len(n), each = 2)
  set.seed(74)
  d <- data.frame(species = s$tree$tip.label[sp], y = s$num[sp, 1] + rnorm(2 * n, sd = 0.3),
                  b = factor(s$mix[sp, 3]))
  d$b[c(1, 2, 11)] <- NA                            # species 1: no row; species 6: one row
  pd <- preprocess_traits(d, s$tree, species_col = "species", log_transform = FALSE)
  out <- .fit_baseline_latent(pd, s$tree)
  expect_true(out$fit$converged)
  j <- which(out$kind == "binary")
  expect_equal(out$within[j], 0)
  # the total variance of such a trait is 1, and its other row is its class
  expect_equal(unname(out$fit$Sigma_phy[j, j] + out$fit$Sigma_res[j, j]), 1, tolerance = 1e-6)
  at <- match(s$tree$tip.label[6], rownames(out$mu))
  expect_gt(abs(out$mu[at, "b"]), 9)
})
