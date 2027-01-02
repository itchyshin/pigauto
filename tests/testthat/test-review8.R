# Faults found by the eighth outside review.

joint8 <- function(on, env = parent.frame()) withr::local_options(pigauto.mar_shift = on, .local_envir = env)
quiet8 <- function(x) suppressMessages(suppressWarnings(x))
tree8 <- function(n = 12L, seed = 8) { set.seed(seed); ape::rtree(n) }
fill8 <- function(d, tr, ...) quiet8(impute(d, tr, verbose = FALSE, seed = 5, log_transform = FALSE, gnn = FALSE, ...))

test_that("an ordered trait with repeated rows is fitted at the maximum, for the spread of the limits too", {
  joint8(TRUE)
  for (k in 1:2) {
    set.seed(k); n <- 24; tr <- ape::rtree(n); sp <- rep(1:n, each = 4)
    u <- rnorm(n); v <- u[sp] + rnorm(4 * n)
    d <- data.frame(sp = tr$tip.label[sp], o = ordered(cut(v, c(-Inf, -.6, .6, Inf), labels = c("a", "b", "c"))))
    if (k == 2) d$x <- u[sp] + rnorm(4 * n)
    d$o[1] <- NA
    pd <- quiet8(preprocess_traits(d, tr, species_col = "sp", log_transform = FALSE))
    f <- quiet8(.fit_baseline_latent(pd, tr))$fit
    expect_true(f$converged)
    e <- environment(f$engine$pass)
    # at the most likely distance between the limits: log likelihood of the classes, by hand
    cav <- e$cavity(e$evaluate(f$engine$par)); sdv <- sqrt(cav$v + e$u_vw); j <- which(e$own_cuts)
    expect_length(j, 1L); at <- e$u_col == j; s0 <- e$cut_at[[j]]
    L <- function(s) { ct <- c(-Inf, s0[1], s0[1] + s, Inf); sum((e$u_mult * log(pnorm((ct[e$u_cls + 1L] - cav$m) / sdv) - pnorm((ct[e$u_cls] - cav$m) / sdv)))[at]) }
    top <- optimize(L, diff(s0) * c(0.5, 2), maximum = TRUE, tol = 1e-7)$maximum
    expect_equal(diff(s0), top, tolerance = 1e-3)
    expect_lt(max(abs(e$evaluate(f$engine$par)$g)), 0.01)
  }
})

test_that("short branches keep close relatives together in the posterior route", {
  tr <- ape::read.tree(text = "((a:0.000000001,b:0.000000001):0.0000001,(c:1,d:1):1);")
  Q <- .mip_build_Qc(tr)
  R <- solve(as.matrix(Q$Qc))[1:4, 1:4]
  expect_equal(stats::cov2cor(R)[1, 2], stats::cov2cor(ape::vcv(tr))[1, 2], tolerance = 1e-5)
  tr <- ape::compute.brlen(ape::stree(5), 1); tr$edge.length[1] <- 0
  expect_true(all(is.finite(as.matrix(.mip_build_Qc(tr)$Qc))))
})

test_that("standard errors of predict() in another column order are noticed", {
  tr <- tree8(24); set.seed(3)
  d <- as.data.frame(matrix(rnorm(72), 24, dimnames = list(tr$tip.label, c("a", "b", "c")))); d$a[1:4] <- NA
  for (on in c(FALSE, TRUE)) {
    joint8(on)
    r <- fill8(d, tr); p <- predict(r$fit, evaluation = TRUE); u <- p$se_latent
    ev <- function(se) evaluate_imputation(p, r$data$X_scaled, r$fit$splits, pred_se = se)
    expect_identical(colnames(u), colnames(r$data$X_scaled))
    expect_silent(ev(u)); expect_error(ev(u[, 3:1]), "another order")
    colnames(u) <- stats::setNames(colnames(u), colnames(u)); expect_silent(ev(u))
  }
})

test_that("class labels of a file stay as they are", {
  q <- withr::local_tempfile()
  writeLines(c("species,habitat,rank,mass", "001,01,01,1", "002,1,1,2", "003,02,02,3", "004,,,4"), q)
  a <- read_traits(q, factor_cols = "habitat", ordered_cols = "rank")
  expect_identical(levels(a$habitat), c("01", "02", "1")); expect_true(is.na(a$habitat[4]))
  expect_identical(rownames(a)[1], "001"); expect_true(is.numeric(a$mass))
  b <- read_traits(q, ordinal_levels = list(rank = c("01", "1", "02")))
  expect_identical(as.integer(b$rank), c(1L, 2L, 3L, NA))
})

test_that("the unit does not decide whether a trait varies, and unscaled extremes are refused", {
  tr <- tree8(); d <- data.frame(x = c(NA, 1:11) * 1, row.names = tr$tip.label)
  for (on in c(FALSE, TRUE)) {
    joint8(on)
    for (k in c(1, 1e9)) {
      r <- quiet8(impute((1 + d * 2e-15) * k, tr, seed = 5, verbose = FALSE, gnn = FALSE))$prediction
      expect_true(is.finite(r$se[1, 1])); expect_null(r$se_note)
    }
  }
  for (k in c(1e-180, 1e160)) {
    expect_error(preprocess_traits(d * k, tr, scale = FALSE, log_transform = FALSE), "Without scaling")
    expect_no_error(preprocess_traits(d * k, tr, log_transform = FALSE))
  }
})

test_that("measured values stay as they are in the mean over trees", {
  tr <- tree8(); d <- data.frame(x = c(NA, seq(.92, 1.02, .01) * 1e308), row.names = tr$tip.label)
  for (h in c(FALSE, TRUE)) {
    m <- quiet8(multi_impute_trees(d, list(tr, tr, tr), m_per_tree = 1, share_gnn = h, verbose = FALSE, seed = 5,
                                   log_transform = FALSE, gnn = FALSE, draws_method = "mc_dropout"))
    expect_identical(m$pooled_point$x[-1], d$x[-1])
    expect_equal(m$pooled_point$x[1] / 1e308, mean(vapply(m$datasets, function(q) q$x[1] / 1e308, 0)))
  }
})

test_that("repeated rows of the truth are plotted with their own species", {
  tr <- tree8(); tr$tip.label <- as.character(1:12)
  b <- data.frame(id = rep(12:1, each = 2), x = as.double(1:24)); full <- b; b$x[1] <- NA
  for (on in c(FALSE, TRUE)) {
    joint8(on)
    r <- fill8(b, tr, species_col = "id"); g <- plot_uncertainty(r, full, "x")
    q <- g$layers[[length(g$layers)]]$data
    fill <- r$completed$x; fill[-1] <- NA
    expect_equal(sort(q$truth), full$x)
    mine <- q$pred[match(full$x, q$truth)]
    own <- r$prediction$imputed$x[match(1:24, r$data$input_row_order)]
    expect_equal(mine, own)
    expect_warning(plot_uncertainty(r$prediction, full, "x"), "another order")
  }
})

test_that("the variance of an ordered trait with repeated rows is about right", {
  skip_on_cran(); joint8(TRUE)
  v <- vapply(1:12, function(k) {
    set.seed(k); n <- 80; tr <- ape::rcoal(n); sp <- rep(1:n, each = 4)
    u <- drop(t(chol(3 * (0.7 * ape::vcv(tr, corr = TRUE) + 0.3 * diag(n)))) %*% rnorm(n)); y <- u[sp] + rnorm(4 * n)
    d <- data.frame(sp = tr$tip.label[sp], o = ordered(cut(y, c(-Inf, quantile(y, c(.3, .7)), Inf), labels = 1:3)))
    f <- quiet8(.fit_baseline_latent(quiet8(preprocess_traits(d, tr, species_col = "sp")), tr))$fit
    f$Sigma_phy[1] + f$Sigma_res[1]
  }, 0)
  expect_gt(median(v), 2); expect_lt(median(v), 4.2); expect_lt(max(v), 15)
})
