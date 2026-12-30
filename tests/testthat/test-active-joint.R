# suggest_next_observation() scores gaps with the covariances of the fitted joint model. Here the same numbers
# come from the equations, with a table of all pairs of cells.

quiet <- function(e) suppressMessages(suppressWarnings(e))

table_with_gaps <- function(n = 50, seed = 4) {
  set.seed(seed)
  tree <- ape::rcoal(n); tree$tip.label <- paste0("s", seq_len(n))
  C <- t(chol(stats::cov2cor(ape::vcv(tree))))
  trait <- function(l) sqrt(l) * drop(C %*% stats::rnorm(n)) + sqrt(1 - l) * stats::rnorm(n)
  a <- trait(0.8); b <- 0.7 * a + 0.7 * trait(0.4)
  d <- data.frame(a = a, b = b, c = exp(0.5 * b + trait(0.2)), row.names = tree$tip.label)
  for (j in names(d)) d[sample(n, n * 0.3), j] <- NA
  list(tree = tree, d = d, trait = trait, n = n)
}

# Covariance of all gaps given the measured cells, in the units of the fit
dense <- function(res) {
  d <- res$data; cm <- .composition_in(d)
  lat <- quiet(.fit_baseline_latent(if (is.null(cm)) d else cm$data, res$tree, NULL, 0L,
                                    res$fit$baseline_full$joint_latent[c("Sigma_phy", "Sigma_res", "step_order")]))
  en <- lat$fit$engine; n <- nrow(en$Y); K <- ncol(en$Y); ss <- tcrossprod(en$scale)
  sp <- d$species_names[en$ord]
  R <- stats::cov2cor(ape::vcv(res$tree))[sp, sp]
  V <- kronecker(lat$fit$Sigma_phy / ss, R) + kronecker(lat$fit$Sigma_res / ss, diag(n))
  X <- en$Xd %||% matrix(1, n, 1L); D <- kronecker(diag(K), X)
  prior <- kronecker(diag(K), diag(c(0, rep(1 / 6.25, ncol(X) - 1L)), ncol(X)))
  h <- as.vector(en$hidden); o <- which(!h); m <- which(h)
  Gi <- solve(V[o, o] + diag(as.vector(en$noise)[o]))
  B <- D[m, ] - V[m, o] %*% Gi %*% D[o, ]
  P <- V[m, m] - V[m, o] %*% Gi %*% V[o, m] + B %*% solve(crossprod(D[o, ], Gi %*% D[o, ]) + prior) %*% t(B)
  list(P = P, species = sp[(m - 1L) %% n + 1L], column = (m - 1L) %/% n + 1L, scale = en$scale, map = cm$map)
}
fall <- function(P, i, W) sum(W * (P[, i, drop = FALSE] %*% solve(P[i, i], P[i, , drop = FALSE])))

test_that("scores of numeric traits equal those of the dense calculation, with and without covariates", {
  x <- table_with_gaps()
  covs <- data.frame(e = x$trait(0.5), f = factor(sample(c("p", "q"), x$n, TRUE)), row.names = rownames(x$d))
  for (with_covs in c(FALSE, TRUE)) {
    res <- quiet(impute(x$d, x$tree, covariates = if (with_covs) covs, verbose = FALSE))
    q <- dense(res); at <- unlist(.active_joint(res)$at)
    W <- diag(q$scale[q$column]^2); cell <- paste(q$species, names(at)[match(q$column, at)])
    s <- suggest_next_observation(res, 1000L)
    expect_equal(nrow(s), length(cell))
    truth <- vapply(match(paste(s$species, s$trait), cell), function(i) fall(q$P, i, W), 0)
    expect_equal(s$delta, truth, tolerance = 1e-8)
    g <- suggest_next_observation(res, 1000L, by = "species")
    truth <- vapply(g$species, function(sp) fall(q$P, which(q$species == sp), W), 0)
    expect_equal(g$delta_var_total, unname(truth), tolerance = 1e-8)
  }
})

test_that("one at a time gives the scores left after each pick", {
  x <- table_with_gaps(); res <- quiet(impute(x$d, x$tree, verbose = FALSE))
  q <- dense(res); at <- unlist(.active_joint(res)$at); W <- diag(q$scale[q$column]^2)
  for (by in c("cell", "species")) {
    s <- suggest_next_observation(res, 8L, by = by, method = "one_at_a_time"); P <- q$P
    unit <- if (by == "cell") paste(q$species, names(at)[match(q$column, at)]) else q$species
    left <- unique(unit)
    for (k in seq_len(nrow(s))) {
      pick <- if (by == "cell") paste(s$species[k], s$trait[k]) else s$species[k]
      all_left <- vapply(left, function(u) fall(P, which(unit == u), W), 0)
      expect_equal(s$delta_var_total[k], max(all_left), tolerance = 1e-6)
      expect_equal(s$delta_var_total[k], all_left[[pick]], tolerance = 1e-6)
      i <- which(unit == pick); P <- P - P[, i, drop = FALSE] %*% solve(P[i, i], P[i, , drop = FALSE]); left <- setdiff(left, pick)
    }
  }
})

test_that("a composition is measured as a whole", {
  x <- table_with_gaps(); n <- x$n
  p <- matrix(stats::rexp(3 * n), n); p <- p / rowSums(p); colnames(p) <- c("p1", "p2", "p3"); p[sample(n, 12), ] <- NA
  res <- quiet(impute(cbind(x$d["a"], p), x$tree, multi_proportion_groups = list(comp = colnames(p)), verbose = FALSE))
  q <- dense(res); at <- .active_joint(res)$at; cc <- at$comp
  A <- Filter(function(m) !is.null(m$V), q$map)[[1L]]$A; M <- crossprod(A) * tcrossprod(q$scale[cc])
  W <- diag(ifelse(q$column == at$a, q$scale[at$a]^2, 0))
  for (i in which(q$column %in% cc)) for (j in which(q$column %in% cc & q$species == q$species[i])) {
    W[i, j] <- M[match(q$column[i], cc), match(q$column[j], cc)]
  }
  s <- suggest_next_observation(res, 1000L)
  truth <- mapply(function(sp, tr) fall(q$P, which(q$species == sp & q$column %in% at[[tr]]), W), s$species, s$trait)
  expect_setequal(s$trait, c("a", "comp"))
  expect_equal(s$delta, unname(truth), tolerance = 1e-8)
})

test_that("the entropy score is what the class of a species tells about all gaps", {
  x <- table_with_gaps(); d <- data.frame(y = factor(ifelse(x$trait(0.9) > 0, "yes", "no")), a = x$d$a, row.names = rownames(x$d))
  d$y[1:12] <- NA; res <- quiet(impute(d, x$tree, verbose = FALSE)); q <- dense(res); jt <- .active_joint(res)
  t <- which(q$column == jt$at$y); mu <- jt$mu[jt$hidden][t]; P <- q$P[t, t]
  H <- function(p) -p * log(p) - (1 - p) * log1p(-p)
  s <- suggest_next_observation(res, 100L, types = "binary"); i <- match(s$species[1L], q$species[t])
  # moments of the latent value of this species given each class, by numerical integration
  after <- before <- 0
  for (side in list(c(0, Inf), c(-Inf, 0))) {
    f <- function(k) stats::integrate(function(z) (z - mu[i])^k * stats::dnorm(z, mu[i], sqrt(P[i, i])), side[1L], side[2L], rel.tol = 1e-10)$value
    p <- f(0); m <- f(1) / p; v <- f(2) / p - m^2
    pr <- stats::pnorm((mu + P[, i] / P[i, i] * m) / sqrt(diag(P) - P[, i]^2 / P[i, i]^2 * (P[i, i] - v)))
    after <- after + p * sum(H(pr)[-i]); before <- before + p * pr
  }
  before[i] <- stats::pnorm(mu[i] / sqrt(P[i, i]))
  expect_equal(s$delta[1L], sum(H(before)) - after, tolerance = 1e-5)
})

test_that("all trait types are scored, and a trait related to others counts for them too", {
  x <- table_with_gaps(80); n <- x$n; z <- x$trait(0.8)
  d <- data.frame(a = z, o = cut(z + stats::rnorm(n) / 2, c(-Inf, -0.5, 0.5, Inf), labels = c("l", "m", "h"), ordered_result = TRUE),
                  k = factor(sample(c("p", "q", "r"), n, TRUE)), u = stats::rpois(n, 5), z = stats::rpois(n, 3) * stats::rbinom(n, 1L, 0.7),
                  row.names = rownames(x$d))
  for (j in names(d)) d[sample(n, 20), j] <- NA
  res <- quiet(impute(d, x$tree, trait_types = c(z = "zi_count"), verbose = FALSE))
  s <- suggest_next_observation(res, 1000L)
  expect_identical(c(table(s$trait)), c(a = 20L, k = 20L, o = 20L, u = 20L, z = 20L))
  expect_true(all(is.finite(s$delta) & s$delta >= 0))
  expect_true(all(is.finite(s$delta_entropy_total[s$trait %in% c("k", "z")])))
  expect_identical(s$metric == "entropy", s$trait == "k")
  g <- suggest_next_observation(res, 1000L, by = "species")
  expect_identical(g$n_traits_missing, unname(c(table(s$species))[g$species]))
  expect_message(o <- suggest_next_observation(res, 30L, method = "one_at_a_time"), "k, z")
  expect_true(all(o$trait %in% c("a", "o", "u")))
  expect_true(all(o$delta > 0) && !anyDuplicated(paste(o$species, o$trait)))
})

test_that("results without the joint model keep the older scores", {
  x <- table_with_gaps(); res <- quiet(impute(x$d["a"], x$tree, trait_model = "older", verbose = FALSE))
  expect_null(.active_joint(res))
  R <- phylo_cor_matrix(x$tree)[res$data$species_names, res$data$species_names]
  y <- stats::setNames(res$data$X_scaled[, 1L], res$data$species_names)
  old <- bm_variance_reduction(y, R)
  s <- suggest_next_observation(res, 1000L)
  expect_equal(s$delta, unname(old[s$species]), tolerance = 1e-12)
})

test_that("a trait with a class too rare for a step of its own stays in the joint model", {
  x <- table_with_gaps(100); set.seed(1)
  k <- factor(sample(rep(c("u", "v", "w", "q", "r"), c(74, 20, 4, 1, 1)))); d <- data.frame(a = x$d$a, k = k, row.names = rownames(x$d))
  d$k[sample(which(k %in% c("u", "v")), 25)] <- NA
  res <- quiet(impute(d, x$tree, verbose = FALSE)); jt <- .active_joint(res)
  st <- jt$steps$k; expect_lt(length(jt$on$k), length(st$share)); expect_length(jt$at$k, length(jt$on$k))
  s <- suggest_next_observation(res, 100L, types = "categorical")
  expect_equal(nrow(s), 25L); expect_true(all(s$delta > 0))
  # the entropy of a gap by itself is the least that its class takes away (the probabilities of the fit are a little less sure)
  P <- res$prediction$probabilities$k[s$species, ]; expect_true(all(s$delta > -rowSums(P * log(P)) - 0.05))
})

test_that("`types` chooses the rows and leaves the scores as they are", {
  x <- table_with_gaps(); d <- x$d; d$c <- round(d$c * 5); storage.mode(d$c) <- "integer"
  res <- quiet(impute(d, x$tree, verbose = FALSE)); all_types <- suggest_next_observation(res, 1000L)
  some <- suggest_next_observation(res, 1000L, types = "count")
  expect_identical(unique(some$trait), "c")
  expect_equal(some$delta, all_types$delta[all_types$trait == "c"], tolerance = 1e-10)
})

test_that("older scores for a result with the joint model come with a message or a warning", {
  x <- table_with_gaps(); res <- quiet(impute(x$d, x$tree, verbose = FALSE))
  part <- res; real <- .active_joint
  local_mocked_bindings(.active_joint = function(result) { jt <- real(result); jt$at$b <- NULL; jt })
  expect_message(s <- suggest_next_observation(res, 1000L), "Not in the joint model: b")
  expect_true("b" %in% s$trait)
  few <- part; few$data$X_scaled[-(1:3), "b"] <- NA                       # (too few values for the older formulas: no score, no message)
  expect_no_message(s <- suggest_next_observation(few, 1000L), message = "Not in the joint model"); expect_false("b" %in% s$trait)
  local_mocked_bindings(.active_joint = real)
  local_mocked_bindings(.fit_baseline_latent = function(...) stop("no"))
  expect_warning(suggest_next_observation(res), "older ones")
  res$data$row_spec <- list(group = "g")
  expect_message(suggest_next_observation(res), "row_group")
})

test_that("a zero-heavy count without zeros is scored as a count", {
  x <- table_with_gaps(80); d <- data.frame(a = x$d$a, z = 1L + stats::rpois(x$n, 6), row.names = rownames(x$d)); d$z[1:15] <- NA
  res <- quiet(impute(d, x$tree, trait_types = c(z = "zi_count"), verbose = FALSE))
  expect_silent(s <- suggest_next_observation(res, 1000L))
  expect_true(all(is.finite(s$delta))); expect_lt(max(s$delta[s$trait == "z"]), 20)
})
