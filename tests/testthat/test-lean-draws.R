# Less memory and time for multi_impute() without other statistics: what each change
# has to leave as it was.

lean_table <- function(n = 80L, seed = 1L, classes = TRUE, share = 0.7, r = 0.5) {
  withr::local_seed(seed)
  tree <- ape::rcoal(n); R <- stats::cov2cor(ape::vcv(tree))
  Z <- (sqrt(share) * t(chol(R + diag(1e-9, n))) %*% matrix(stats::rnorm(3 * n), n) +
          sqrt(1 - share) * matrix(stats::rnorm(3 * n), n)) %*% chol(matrix(r, 3, 3) + diag(1 - r, 3))
  d <- data.frame(a = Z[, 1], b = Z[, 2], c = Z[, 3], row.names = tree$tip.label)
  if (classes) { d$b <- factor(ifelse(d$b > 0, "yes", "no")); d$c <- cut(d$c, c(-Inf, -0.5, 0.5, Inf), c("low", "mid", "high"), ordered_result = TRUE) }
  for (k in 1:3) d[sample(n, round(0.3 * n)), k] <- NA
  list(data = d[sample(n), ], tree = tree)
}
quiet_lean <- function(x) suppressMessages(suppressWarnings(x))

test_that("tables finished one at a time are those of all draws held together", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  s <- lean_table(); m <- 6L
  mi <- quiet_lean(multi_impute(s$data, s$tree, m = m, draws_method = "joint", seed = 3L, verbose = FALSE, log_transform = FALSE))
  # all draws at once, as before
  withr::local_seed(3L)
  data <- quiet_lean(preprocess_traits(s$data, s$tree, log_transform = FALSE))
  X <- data$X_scaled; rownames(X) <- data$species_names; miss <- is.na(X)
  lat <- quiet_lean(.fit_baseline_latent(data, s$tree))
  all <- quiet_lean(.joint_pmm_tree_draws(lat$fit, m, sampler = "profile"))
  Z <- lapply(all, function(d) { X[miss] <- .joint_draw_latent(d, lat, X, data$trait_map)[miss]; X })
  dec <- lapply(Z, function(z) decode_from_latent(z, data$trait_map, rownames(X))$imputed)
  tabs <- lapply(dec, function(q) build_completed(s$data, q, input_row_order = data$input_row_order, trait_map = data$trait_map)$completed)
  expect_equal(mi$datasets, tabs, tolerance = 1e-8)
  # interval of a number: mean and spread of the draws
  ci <- mi$posterior$cell_interval; at <- match(rownames(s$data)[ci$row], rownames(X))
  v <- vapply(dec, function(q) q$a[at], numeric(length(at)))
  half <- stats::qt(0.975, m - 1) * sqrt(1 + 1 / m) * apply(v, 1, stats::sd)
  expect_equal(ci$lower, rowMeans(v) - half, tolerance = 1e-8)
  expect_equal(ci$upper, rowMeans(v) + half, tolerance = 1e-8)
  expect_equal(mi$se[cbind(ci$row, 1L)], apply(v, 1, stats::sd), tolerance = 1e-8)
})

test_that("a draw is handed over as soon as it is made", {
  s <- lean_table(classes = FALSE); L <- as.matrix(s$data)
  fit <- .joint_pmm_tree(L, s$tree)
  set.seed(1); all <- .joint_pmm_tree_draws(fit, 4L)
  seen <- list()
  set.seed(1); out <- .joint_pmm_tree_draws(fit, 4L, each = function(d) { seen[[length(seen) + 1L]] <<- d; length(seen) })
  expect_identical(seen, all[1:4])
  expect_identical(unlist(out), 1:4)
  expect_identical(attr(out, "par"), attr(all, "par"))
})

test_that("one tree pass per table gives the draws of two", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  gap_diff <- function(fit, m = 4L, ...) {
    set.seed(5); one <- .joint_pmm_tree_draws(fit, m, ..., one_pass = TRUE)
    set.seed(5); two <- .joint_pmm_tree_draws(fit, m, ..., one_pass = FALSE)
    expect_identical(attr(one, "par"), attr(two, "par"))
    mis <- is.na(fit$engine$L)
    a <- vapply(one, function(d) attr(d, "latent")[mis], numeric(sum(mis)))
    b <- vapply(two, function(d) attr(d, "latent")[mis], numeric(sum(mis)))
    thr <- fit$engine$thr
    if (any(thr)) expect_identical(lapply(one, function(d) c(d[, thr])), lapply(two, function(d) c(d[, thr])))
    expect_gt(stats::sd(a), 0)
    max(abs(a - b) / pmax(apply(b, 1L, stats::sd), 1e-8))
  }
  lat_of <- function(s) quiet_lean(.fit_baseline_latent(quiet_lean(preprocess_traits(s$data, s$tree, log_transform = FALSE)), s$tree))$fit
  expect_lt(gap_diff(lat_of(lean_table(classes = FALSE))), 1e-8)
  expect_lt(gap_diff(lat_of(lean_table()), sampler = "chain"), 1e-8)       # classes, normal draws
  # traits that follow the tree fully and each other nearly so: hardly any non-tree variance
  expect_lt(gap_diff(lat_of(lean_table(classes = FALSE, share = 1, r = 0.99))), 1e-5)
  # covariates in the means
  s <- lean_table(classes = FALSE); x <- cbind(x = stats::setNames(sin(seq_len(80)), rownames(s$data)), w = rep(0:1, 40))
  L <- as.matrix(s$data); f <- .joint_pmm_tree(L[s$tree$tip.label, ], s$tree, design = x[s$tree$tip.label, ])
  expect_false(is.null(f$engine$Xd))
  expect_lt(gap_diff(f), 1e-8)
})

test_that("a failed try leaves nothing behind: the next one has the same random numbers and pseudo-values", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  s <- lean_table(classes = FALSE); fit <- .joint_pmm_tree(as.matrix(s$data), s$tree)
  # every pass fails until the covariances are those of the fit
  real <- fit$engine$score_pass; at_fit <- fit$engine$mats(fit$engine$par)$A; n_fail <- 0L
  fit$engine$score_pass <- function(A, ...) {
    if (identical(A, at_fit)) return(real(A, ...))
    n_fail <<- n_fail + 1L; stop("no")
  }
  set.seed(2); got <- .joint_pmm_tree_draws(fit, 1L)
  expect_identical(n_fail, 20L)
  expect_identical(attr(got, "par")[1L, ], fit$engine$par)
  # the first try fails after its random numbers (one pass) or before them (two passes): the second try is the same
  failing <- function(one_pass) {
    f <- .joint_pmm_tree(as.matrix(s$data), s$tree); calls <- 0L
    once <- function(how) { force(how); function(...) { calls <<- calls + 1L; if (calls == 1L) stop("no"); how(...) } }
    f$engine$score_pass <- once(f$engine$score_pass); if (!one_pass) f$engine$pass <- once(f$engine$pass)
    set.seed(3); d <- .joint_pmm_tree_draws(f, 3L, one_pass = one_pass)
    expect_gt(calls, 3L); list(d = lapply(d, c), next_one = stats::runif(1L))
  }
  expect_equal(failing(TRUE), failing(FALSE), tolerance = 1e-8)
  # with classes: the fall-back uses the pseudo-values of the fit
  s <- lean_table(seed = 4L); s$data$c <- NULL
  f <- quiet_lean(.fit_baseline_latent(quiet_lean(preprocess_traits(s$data, s$tree, log_transform = FALSE)), s$tree))$fit
  Y0 <- f$engine$Y; at_fit <- f$engine$mats(f$engine$par)$A; real <- f$engine$score_pass; used <- NULL
  f$engine$score_pass <- function(A, E, value = FALSE, y, nz) {
    if (!identical(A, at_fit)) stop("no")
    used <<- nz; real(A, E, value, y, nz)
  }
  quiet_lean(.joint_pmm_tree_draws(f, 1L, sampler = "profile", control = list(size = 60L, rounds = 1L, fallback = FALSE)))
  expect_identical(used, f$engine$noise)
})

test_that("a fit for draws is the same fit without the interval widths", {
  s <- lean_table(); s$data$z <- ifelse(is.na(s$data$a), NA, pmax(0L, round(3 * s$data$a)))
  data <- quiet_lean(preprocess_traits(s$data, s$tree, log_transform = FALSE, trait_types = c(z = "zi_count")))
  full <- quiet_lean(.fit_baseline_latent(data, s$tree))
  lean <- quiet_lean(.fit_baseline_latent(data, s$tree, for_draws = TRUE))
  same <- c("Sigma_phy", "Sigma_res", "mu", "lambda", "mean", "prior", "converged", "sites")
  expect_identical(lean$fit[same], full$fit[same])
  value <- c("Y", "noise", "hidden", "ord", "par", "V_par", "fill", "cuts", "hyper")
  expect_identical(lean$fit$engine[value], full$fit$engine[value])
  expect_identical(lean[c("cols", "latent_cols", "lambda", "kind")], full[c("cols", "latent_cols", "lambda", "kind")])
  expect_true(full$fit$par_var_used); expect_false(lean$fit$par_var_used)
  # impute() keeps its widths
  spread <- 0L; real <- .latent_spread
  local_mocked_bindings(.latent_spread = function(...) { spread <<- spread + 1L; real(...) })
  quiet_lean(multi_impute(s$data[1:3], s$tree, m = 2L, draws_method = "joint", seed = 1L, verbose = FALSE))
  expect_identical(spread, 0L)
  quiet_lean(impute(s$data[1:3], s$tree, verbose = FALSE, seed = 1L))
  expect_gt(spread, 0L)
})

test_that("small coefficient tables pool to the numbers of the full fits", {
  s <- lean_table(classes = FALSE)
  mi <- quiet_lean(multi_impute(s$data, s$tree, m = 4L, seed = 1L, verbose = FALSE, log_transform = FALSE))
  full <- with_imputations(mi, function(d) stats::lm(a ~ b + c, data = d))
  small <- with_imputations(mi, function(d) {
    fit <- stats::lm(a ~ b + c, data = d); b <- summary(fit)$coefficients
    data.frame(term = rownames(b), estimate = b[, 1], std.error = b[, 2], df = stats::df.residual(fit))
  })
  one <- as.data.frame(pool_mi(small, tidy_fun = identity, df_fun = function(x) x$df[1]))
  expect_equal(one, as.data.frame(pool_mi(full, df_fun = stats::df.residual)), tolerance = 1e-10)
  expect_equal(as.data.frame(pool_mi(small, tidy_fun = identity)), as.data.frame(pool_mi(full)), tolerance = 1e-10)
  # the example of the article (gls)
  one_gls <- function(d) nlme::gls(a ~ b, data = d, method = "ML", correlation = ape::corBrownian(phy = s$tree, form = ~sp))
  g <- with_imputations(mi, function(d) { d$sp <- rownames(d); one_gls(d) })
  t <- with_imputations(mi, function(d) {
    d$sp <- rownames(d); fit <- one_gls(d)
    data.frame(term = names(coef(fit)), estimate = coef(fit), std.error = sqrt(diag(vcov(fit))), df = fit$dims$N - fit$dims$p)
  })
  expect_equal(as.data.frame(pool_mi(t, tidy_fun = identity, df_fun = function(x) x$df[1])),
               as.data.frame(pool_mi(g, df_fun = function(f) f$dims$N - f$dims$p)), tolerance = 1e-10)
  expect_identical(t[[1L]]$df[1L], 78L)
})

# The sweeps of expectation propagation as they were in R (one row per species).
ep_sweeps_r <- function(Y, A, E, noise, nf, X, parent, child, edge, depth, cell, lo, hi, tau, nu, sweeps, damp, keep, near) {
  Z <- Fr <- NULL; best <- Inf; passes <- 0L; N <- length(tau)
  out <- function(...) c(list(...), list(tau = tau, nu = nu, y = Y, noise = noise, passes = passes, error = ""))
  for (i in seq_len(sweeps)) {
    Y[cell] <- nu / tau; noise[cell] <- 1 / tau; passes <- passes + 1L
    r <- tree_reml2_score_cpp(Y, A, E, noise, nf, X, parent, child, edge, depth, FALSE)
    v <- r$var[cell]; pr <- 1 / (1 / tau); t_cav <- 1 / v - pr
    ok <- is.finite(t_cav) & t_cav > 1e-8; v_cav <- ifelse(ok, 1 / t_cav, 1)
    m_cav <- ifelse(ok, v_cav * (r$mu[cell] / v - pr * nu / tau), 0)
    tm <- .tn_moments(m_cav, sqrt(v_cav), lo, hi)
    new <- list(tau = pmax(1 / tm$var - 1 / v_cav, 1e-8), nu = tm$mean / tm$var - m_cav / v_cav)
    size <- max(abs(c((new$tau - tau) * v_cav, (new$nu - nu) * sqrt(v_cav))))
    if (!is.finite(size)) return(out())
    if (size < near) {
      gain <- sum(tm$logZ - stats::dnorm(nu / tau, m_cav, sqrt(v_cav + 1 / tau), log = TRUE))
      return(out(nll = r$nll - gain, grad_A = r$grad_A, grad_E = r$grad_E))
    }
    if (size > 2 * best) { Z <- Fr <- NULL; best <- size; damp <- max(damp / 2, 0.05) } else best <- min(best, size)
    x <- c(tau, nu); fr <- c(new$tau, new$nu) - x
    Z <- cbind(Z, x); Fr <- cbind(Fr, fr)
    if (ncol(Z) > keep) { Z <- Z[, -1L, drop = FALSE]; Fr <- Fr[, -1L, drop = FALSE] }
    step <- damp * fr
    if (ncol(Z) > 1L) {
      dF <- Fr[, -1L, drop = FALSE] - Fr[, -ncol(Fr), drop = FALSE]
      dZ <- Z[, -1L, drop = FALSE] - Z[, -ncol(Z), drop = FALSE]
      w <- c(v_cav, sqrt(v_cav))
      a <- qr.coef(qr(dF * w), fr * w); a[is.na(a)] <- 0
      step <- step - drop((dZ + damp * dF) %*% a)
    }
    x <- x + step
    tau <- pmax(x[seq_len(N)], tau / 10, 1e-8); nu <- x[N + seq_len(N)]
  }
  out()
}

test_that("the compiled sweeps of threshold traits take the steps of the R code", {
  skip_on_cran()
  s <- lean_table(seed = 2L); s$data$u <- factor(c("x", "y", "z")[1 + findInterval(as.numeric(s$data$b), 1.5) + (seq_len(80) %% 2)])
  f <- quiet_lean(.fit_baseline_latent(quiet_lean(preprocess_traits(s$data, s$tree, log_transform = FALSE)), s$tree))$fit
  en <- f$engine; top <- en$top; thr <- which(en$thr); cl <- en$L[en$ord, ]
  cell <- which(!is.na(cl) & en$thr[col(cl)]); cell <- cell[order(col(cl)[cell], cl[cell], cell)]; k <- col(cl)[cell]
  lo <- mapply(function(k, c) c(-Inf, en$cuts[[k]], Inf)[c], k, cl[cell]); hi <- mapply(function(k, c) c(-Inf, en$cuts[[k]], Inf)[c + 1], k, cl[cell])
  expect_gt(length(cell), 100L)
  expect_equal(1 / en$noise[cell], f$sites$tau, tolerance = 1e-12)       # (the order of the sites)
  run <- function(how, par, sweeps = 40L, damp = 1, keep = 6L, near = 1e-7, tau = rep(1, length(cell)), nu = rep(0, length(cell))) {
    m <- en$mats(par)
    how(en$Y, m$A, m$Sr, en$noise, matrix(0, 0L, 0L), matrix(1, nrow(en$Y), 1L), top$parent, top$child, top$edge_length,
        top$sqrt_depth, cell, lo, hi, tau, nu, sweeps, damp, keep, near)
  }
  set.seed(1); hit <- compared <- 0L
  for (i in 1:12) {
    par <- en$par + stats::rnorm(length(en$par), 0, 0.3)
    for (set in list(list(40L, 1, 6L), list(100L, 0.3, 3L), list(5L, 0.1, 1L))) for (near in c(0.02, 1e-7)) {
      a <- run(ep_sweeps_r, par, set[[1L]], set[[2L]], set[[3L]], near); b <- run(ep_sweeps_cpp, par, set[[1L]], set[[2L]], set[[3L]], near)
      expect_identical(b$passes, a$passes); expect_identical(is.null(b$nll), is.null(a$nll)); expect_identical(b$error, "")
      hit <- hit + !is.null(a$nll)
      # (where a change of 4e-16 in the start moves the R code itself, rounding decides the digits: nothing to compare)
      if (set[[1L]] > 5L) {
        moved <- vapply(c(-1, 1), function(up) max(abs(run(ep_sweeps_r, par, set[[1L]], set[[2L]], set[[3L]], near,
          tau = 1 + 4e-16 * up * rep_len(c(-1, 0, 1, 1), length(cell)))$tau - a$tau)) / mean(abs(a$tau)), 0)
        if (max(moved) > 1e-9) next
      }
      expect_equal(b$nll, a$nll, tolerance = 1e-10); expect_equal(b$grad_A, a$grad_A, tolerance = 1e-7); expect_equal(b$grad_E, a$grad_E, tolerance = 1e-7)
      # (a site that says next to nothing has a precision near 0 and a value that rounding moves: the two together are compared)
      # (Sites that never settle are not used.)
      if (!is.null(a$nll) || set[[1L]] <= 5L) {
        compared <- compared + 1L
        expect_equal(b$tau, a$tau, tolerance = 1e-7); expect_equal(b$nu, a$nu, tolerance = 1e-7)
        expect_equal(b$y[cell] * b$tau, a$y[cell] * a$tau, tolerance = 1e-6)
      }
    }
  }
  expect_gt(hit, 20L); expect_gt(compared, 60L)
  # what it is given stays as it is
  Y <- en$Y + 0; tau <- rep(1, length(cell)); run(ep_sweeps_cpp, en$par, tau = tau); expect_identical(en$Y, Y); expect_identical(tau, rep(1, length(cell)))
  # a pass that fails is reported, not thrown
  m <- en$mats(en$par); m$Sr[] <- -1e6
  bad <- ep_sweeps_cpp(en$Y, m$A, m$Sr, en$noise, matrix(0, 0L, 0L), matrix(1, nrow(en$Y), 1L), top$parent, top$child, top$edge_length,
                       top$sqrt_depth, cell, lo, hi, tau, tau, 5L, 1, 6L, 1e-7)
  expect_match(bad$error, "Singular"); expect_null(bad$nll)
})

test_that("the sweeps of several covariances at once are those of one, with any number of threads", {
  skip_on_cran()
  s <- lean_table(seed = 2L); s$data$u <- factor(c("x", "y", "z")[1 + findInterval(as.numeric(s$data$b), 1.5) + (seq_len(80) %% 2)])
  f <- quiet_lean(.fit_baseline_latent(quiet_lean(preprocess_traits(s$data, s$tree, log_transform = FALSE)), s$tree))$fit
  en <- f$engine; top <- en$top; cl <- en$L[en$ord, ]
  cell <- which(!is.na(cl) & en$thr[col(cl)]); cell <- cell[order(col(cl)[cell], cl[cell], cell)]; k <- col(cl)[cell]; S <- length(cell)
  lo <- mapply(function(k, c) c(-Inf, en$cuts[[k]], Inf)[c], k, cl[cell]); hi <- mapply(function(k, c) c(-Inf, en$cuts[[k]], Inf)[c + 1], k, cl[cell])
  set.seed(4); M <- lapply(1:5, function(i) en$mats(en$par + stats::rnorm(length(en$par), 0, 0.2)))
  tau <- matrix(exp(stats::rnorm(5 * S, 0, 0.1)), S); nu <- matrix(stats::rnorm(5 * S, 0, 0.1), S); K <- ncol(en$Y); none <- matrix(0, 0L, 0L); X <- matrix(1, nrow(en$Y), 1L)
  many <- function(threads, A = sapply(M, function(m) c(m$A)), E = sapply(M, function(m) c(m$Sr)), at = cell)
    ep_sweeps_many_cpp(en$Y, A, E, en$noise, none, X, top$parent, top$child, top$edge_length, top$sqrt_depth, at, lo, hi, tau, nu, 40L, 1, 6L, 1e-7, threads)
  a <- many(1L); expect_identical(many(2L), a); expect_identical(many(9L), a); expect_true(all(is.finite(a$nll)))
  for (i in 1:5) {
    b <- ep_sweeps_cpp(en$Y, M[[i]]$A, M[[i]]$Sr, en$noise, none, X, top$parent, top$child, top$edge_length, top$sqrt_depth, cell, lo, hi, tau[, i], nu[, i], 40L, 1, 6L, 1e-7)
    expect_identical(a$passes[i], b$passes); expect_equal(a$nll[i], b$nll, tolerance = 1e-9)
    expect_equal(a$grad_A[, i], c(b$grad_A), tolerance = 1e-6); expect_equal(a$grad_E[, i], c(b$grad_E), tolerance = 1e-6)
    expect_equal(a$tau[, i], b$tau, tolerance = 1e-6); expect_equal(a$nu[, i], b$nu, tolerance = 1e-6)
  }
  # covariances where the fit fails give NA, and the others stay as they are
  E <- sapply(M, function(m) c(m$Sr)); E[, 2L] <- -1e6; b <- many(3L, E = E)
  expect_identical(is.na(b$nll), 1:5 == 2L); expect_identical(b$nll[-2L], a$nll[-2L])
  expect_error(many(2L, A = matrix(0, 2L, 5L)), "Invalid tree"); expect_error(many(2L, at = replace(cell, 1L, 0L)), "Invalid sites")
})

test_that("tables with class traits get the same data sets with 1 and with 4 threads", {
  skip_on_covr()
  skip_on_cran()
  withr::local_options(pigauto.max_threads = 8L)
  set.seed(8); n <- 120L; tree <- ape::rcoal(n); f <- as.numeric(ape::rTraitCont(tree)); f <- f / stats::sd(f); v <- function() f + stats::rnorm(n)
  d <- data.frame(x = v(), y = v(), b = factor(ifelse(v() > 0, "yes", "no")), k = factor(c("p", "q", "r")[findInterval(v(), c(-.7, .7)) + 1L]), row.names = tree$tip.label)
  for (j in 1:4) d[sample(n, 30L), j] <- NA
  seen <- NULL; many <- ep_sweeps_many_cpp
  testthat::local_mocked_bindings(ep_sweeps_many_cpp = function(...) { a <- list(...); seen <<- c(seen, a[[length(a)]]); many(...) }, .package = "pigauto")
  one <- quiet_lean(multi_impute(d, tree, m = 10L, seed = 5L, threads = 1L, verbose = FALSE)); expect_identical(unique(seen), 1L); calls <- length(seen); seen <- NULL
  four <- quiet_lean(multi_impute(d, tree, m = 10L, seed = 5L, threads = 4L, verbose = FALSE)); expect_identical(unique(seen), 4L); expect_length(seen, calls)
  expect_identical(one$posterior$sampling$from, "chains")
  # (with the matrix library on several threads, the numbers differed by up to 1e-3 here, and by more in larger tables;
  # OMP_NUM_THREADS = 1 before R starts hides that, so the next lines look at the number of threads itself)
  expect_identical(four$datasets, one$datasets)
  # (torch is made to share OpenMP with the matrix library, as on Windows: its number must not undo the one)
  seen_blas <- NULL; get <- .threads_get; set <- .threads_set; start <- get()$omp_threads
  testthat::local_mocked_bindings(.fit_baseline_latent = function(...) { seen_blas <<- c(seen_blas, get()$omp_threads); stop("far enough") },
    .torch_loaded = function() TRUE, .torch_get = function() 3L, .torch_set = function(n) set(n, NA_integer_), .package = "pigauto")
  try(quiet_lean(multi_impute(d, tree, m = 2L, seed = 5L, threads = 4L, verbose = FALSE)), silent = TRUE)
  expect_gt(length(seen_blas), 0L); expect_identical(setdiff(seen_blas, c(1L, NA)), integer(0))
  expect_identical(get()$omp_threads, start)
  expect_false(isTRUE(.thread_state$one_matrix))
})

test_that("draws at a seed are those of the R sweeps, also where the loose stop would blow up other rounding", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  skip_on_cran()
  # (found among 187 small tables: least squares by another route changed all five filled tables here)
  set.seed(3139); n <- 30L
  tree <- ape::rcoal(n); tree$tip.label <- paste0("s", 1:n)
  L <- t(chol(stats::cov2cor(ape::vcv(tree)) + diag(1e-8, n)))
  z <- function() drop(L %*% stats::rnorm(n)) * .85 + stats::rnorm(n, 0, .5)
  base <- z(); v <- function() .6 * base + .8 * z(); two <- function(x) factor(ifelse(x > 0, "y", "n"))
  d <- data.frame(num1 = v(), bin2 = two(v()), bin3 = two(v()), row.names = tree$tip.label)
  for (j in 1:3) d[sample(n, 6L), j] <- NA
  draw <- function() { set.seed(99); suppressMessages(multi_impute(d, tree, m = 5L, verbose = FALSE, draws_method = "joint"))$datasets }
  new <- draw()
  testthat::local_mocked_bindings(ep_sweeps_cpp = ep_sweeps_r, .package = "pigauto")
  # The fault this guards against moved values by up to 1.3 and changed 9 classes. Rounding moves them by
  # 4e-7 with the maths libraries of other machines, since this table was picked because it magnifies it.
  expect_equal(new, draw(), tolerance = 1e-5)
})

test_that("a chain keeps a factor only when all values that go in are the same", {
  s <- lean_table(seed = 4L, classes = FALSE); Y <- as.matrix(s$data[c("a", "c")])[s$tree$tip.label, ]
  prob <- .mip_problem(Y, s$tree); P <- diag(2) + 0.3; E <- diag(2) * 0.5 + 0.1
  first <- .mip_refactor(.mip_template(prob), P, .mip_lik_blocks(prob, E))
  used <- first; used$A <- NULL                                          # (cannot make a new one)
  expect_identical(.mip_refactor(used, P, .mip_lik_blocks(prob, E)), used)
  expect_error(.mip_refactor(used, P, .mip_lik_blocks(prob, E * (1 + 1e-15))))
  other <- .mip_refactor(first, P * 2, .mip_lik_blocks(prob, E))
  expect_false(identical(other$P, first$P))
  back <- .mip_refactor(other, P, .mip_lik_blocks(prob, E))
  expect_identical(back$P, first$P)
  b <- .mip_linear(prob, back, .mip_lik_blocks(prob, E))
  expect_equal(.mip_amu(prob, back, b, 0L), .mip_amu(prob, first, b, 0L), tolerance = 1e-12)
})

test_that("one template serves all chains, and stays as it is", {
  s <- lean_table(seed = 4L, classes = FALSE); Y <- as.matrix(s$data[c("a", "c")])[s$tree$tip.label, ]
  made <- 0L; template <- .mip_template
  local_mocked_bindings(.mip_template = function(...) { made <<- made + 1L; template(...) })
  ctl <- .mip_resolve_control(list(n_chains = 3L, n_iter = 30L, burnin = 20L, thin = 3L, keep_draws = 30L, seed = 2L,
                                   param_uncertainty = "both", max_extend = 1L), m = 3L)
  f <- .mip_fit(Y, s$tree, ctl)
  expect_identical(made, 1L); expect_identical(dim(f$ymis), c(sum(is.na(Y)), 30L)); expect_false(anyNA(f$ymis))
  prob <- .mip_problem(Y, s$tree); tpl <- template(prob); before <- unserialize(serialize(tpl, NULL))
  hyper <- list(nu_W = 3, S_W = diag(2), V_alpha = 1000, nu_E = 3, S_E = diag(0.01 * prob$obs_var, 2))
  start <- list(Sigma_P = diag(2), Sigma_E = diag(2) / 2)
  one <- .mip_run_chain(prob, start, hyper, 20L, 12L, 3L, seed = 5L, tpl = tpl)
  expect_identical(tpl, before)
  own <- .mip_run_chain(prob, start, hyper, 20L, 12L, 3L, seed = 5L)
  expect_identical(one[c("trace", "ymis", "Sigma_P", "Sigma_E", "mu")], own[c("trace", "ymis", "Sigma_P", "Sigma_E", "mu")])
})

test_that("intervals and SDs of the chain come from all draws, over several blocks of gaps", {
  set.seed(6); tree <- ape::rcoal(700L)
  d <- data.frame(a = exp(stats::rnorm(700)), b = stats::rnorm(700), row.names = tree$tip.label)
  d$a[1:620] <- NA; d$b[600:650] <- NA                                   # (more gaps than one block has)
  kept <- NULL; fit <- .mip_fit
  local_mocked_bindings(.mip_fit = function(...) kept <<- fit(...))
  mi <- quiet_lean(multi_impute(d, tree, m = 2L, draws_method = "posterior", log_transform = TRUE, seed = 3L,
                                posterior_control = list(n_chains = 2L, n_iter = 20L, burnin = 10L, keep_draws = 20L, auto_extend = FALSE)))
  tm <- mi$data$trait_map[[1L]]; z <- kept$ymis[kept$miss[, 2L] == 1L, ]; expect_identical(dim(z), c(620L, 20L))
  v <- exp(z * tm$sd + tm$mean); ci <- mi$posterior$cell_interval; ci <- ci[ci$trait == "a", ]
  expect_identical(ci$lower, apply(v, 1L, stats::quantile, 0.025, names = FALSE))
  expect_identical(ci$upper, apply(v, 1L, stats::quantile, 0.975, names = FALSE))
  expect_identical(unname(mi$se[ci$row, "a"]), apply(v, 1L, stats::sd))
})

# The R code that src/ep_sweep.cpp replaces. On most machines the numbers are the same to the last digit. Other compilers and
# mathematics libraries can round the last digits differently (up to 1e-11 in a variance on GitHub's Ubuntu 26.04), so the limit is 1e-10.
same_moments <- function(x, y, s) {
  expect_identical(lapply(x, is.finite), lapply(y, is.finite))
  far <- function(v, size) max(abs(x[[v]] - y[[v]]) / size)
  expect_lt(far("mean", pmax(1, abs(y$mean))), 1e-10); expect_lt(far("var", pmax(1, s^2)), 1e-10); expect_lt(far("logZ", pmax(1, abs(y$logZ))), 1e-10)
}
tn_moments_r <- function(m, s, lo, hi) {
  a <- (lo - m) / s; b <- (hi - m) / s
  flip <- (a + b) > 0
  a2 <- ifelse(flip, -b, a); b2 <- ifelse(flip, -a, b)
  lpb <- stats::pnorm(b2, log.p = TRUE); lpa <- stats::pnorm(a2, log.p = TRUE)
  logZ <- lpb + log1p(-pmin(exp(lpa - lpb), 1 - 1e-300))
  ra <- ifelse(is.finite(a2), exp(stats::dnorm(a2, log = TRUE) - logZ), 0)
  rb <- ifelse(is.finite(b2), exp(stats::dnorm(b2, log = TRUE) - logZ), 0)
  d1 <- ra - rb
  v <- 1 + ifelse(is.finite(a2), a2 * ra, 0) - ifelse(is.finite(b2), b2 * rb, 0) - d1^2
  # far tail, one side open: the difference above cancels; use the limit
  far <- !is.finite(a2) & b2 < -30
  d1[far] <- b2[far] + 1 / b2[far]; v[far] <- 1 / b2[far]^2
  bad <- !is.finite(d1) | !is.finite(v)
  d1[bad] <- ((pmax(a2, -1e8) + pmin(b2, 1e8)) / 2)[bad]; v[bad] <- 1e-8
  v <- pmin(pmax(v, 1e-8), 1)
  list(logZ = logZ, mean = m + ifelse(flip, -1, 1) * s * d1, var = s^2 * v)
}

test_that("the compiled steps of threshold traits give the numbers of the R code", {
  set.seed(1); n <- 5000L
  m <- stats::rnorm(n, 0, 3); s <- exp(stats::rnorm(n, 0, 1)); k <- sample(3L, n, TRUE)
  lo <- c(-Inf, -0.4, 0.9)[k]; hi <- c(-0.4, 0.9, Inf)[k]; m[1:40] <- m[1:40] * 60
  same_moments(.tn_moments(m, s, lo, hi), tn_moments_r(m, s, lo, hi), s)
  same_moments(.tn_moments(numeric(3), 2, lo[1:3], hi[1:3]), tn_moments_r(numeric(3), 2, lo[1:3], hi[1:3]), 2)
  cell <- sample(2000L, n, TRUE); p <- exp(stats::rnorm(n)); q <- stats::rnorm(n); one <- unique(cell)
  a <- site_sums_cpp(p, q, match(cell, one), length(one))
  P <- rowsum(p, cell); Q <- rowsum(q, cell); at <- match(one, as.integer(rownames(P)))
  expect_equal(a$value, unname(Q[at, 1L] / P[at, 1L]), tolerance = 1e-13); expect_equal(a$noise, unname(1 / P[at, 1L]), tolerance = 1e-13)
  mu <- stats::rnorm(2000L); var <- exp(stats::rnorm(2000L)); vw <- rep(c(0, 0.5), length.out = n); pr <- 1 / (1 / p + vw)
  left <- 1 / var[cell] - pr; ok <- left > 1e-8; v <- ifelse(ok, 1 / left, 1)
  expect_equal(site_cavity_cpp(mu, var, cell, p, q, vw), list(m = ifelse(ok, v * (mu[cell] / var[cell] - pr * q / p), 0), v = v), tolerance = 1e-10)
  expect_error(site_sums_cpp(p, q, rep(3L, n), 2L), "Invalid sites"); expect_error(site_cavity_cpp(mu, var, cell + 2000L, p, q, vw), "Invalid sites")
})

test_that("the compiled loop of the site updates gives the fit of the loop in R", {
  skip_on_cran()
  s <- lean_table(seed = 3L); d <- quiet_lean(preprocess_traits(s$data, s$tree, log_transform = FALSE))
  fit <- function(compiled) withr::with_options(list(pigauto.ep_compiled = compiled), quiet_lean(.fit_baseline_latent(d, s$tree)))
  a <- fit(FALSE); b <- fit(TRUE)
  # (last digits, see above: 3e-10 at most on GitHub's Ubuntu 26.04)
  expect_equal(b$mu, a$mu, tolerance = 1e-7); expect_equal(b$se, a$se, tolerance = 1e-7)
  expect_equal(b$fit$Sigma_phy, a$fit$Sigma_phy, tolerance = 1e-7); expect_equal(b$fit$Sigma_res, a$fit$Sigma_res, tolerance = 1e-7)
})

test_that("a very narrow class keeps a finite probability", {
  r <- tn_moments_cpp(0, 1, 0, 1e-20)
  expect_equal(r$logZ, dnorm(0, log = TRUE) + log(1e-20)); expect_true(is.finite(r$mean) && r$var > 0)
  # the usual widths are not touched
  expect_equal(tn_moments_cpp(0, 1, 0, 0.5)$logZ, log(pnorm(0.5) - 0.5))
})

test_that("the compiled models refuse places outside their tables", {
  Y <- matrix(rnorm(4), 2); X <- matrix(1, 2, 1); I <- diag(2)
  go <- function(sp = 0:1, child = 1:2) row_model_cpp(Y, X, numeric(), sp, integer(), 2L, 0L, FALSE, c(3L, 3L), child, c(1, 1), c(1, 1), 0.01, I, I, I, I, 0L)
  expect_true(is.finite(go()$ll))
  expect_error(go(sp = c(0L, 2L)), "out of range"); expect_error(go(child = c(1L, 4L)), "out of range")
  expect_error(row_plan_cpp(Y, X, numeric(), c(0L, 2L), integer(), 2L, 0L, FALSE, c(3L, 3L), 1:2, c(1, 1), c(1, 1), 0.01), "out of range")
})
