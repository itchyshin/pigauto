# Findings of the tenth outside review.

on10 <- function(code) { withr::local_options(pigauto.mar_shift = TRUE); code }

rows10 <- function(two = FALSE) {
  set.seed(42)
  n <- 24; tree <- ape::rtree(n); x <- rnorm(n)
  z <- rep(c(-1, 0, 1), n); z[1:3] <- c(100, 100, -200)
  a <- rep(x * .3, each = 3) + rnorm(3 * n)
  d <- data.frame(species = rep(tree$tip.label, each = 3), a = a)
  if (two) d$b <- .8 * a + .6 * rnorm(3 * n)
  d$a[2:3] <- NA
  list(d = d, tree = tree, z = data.frame(z), n = n)
}

test_that("a pair without evidence has no direction", {
  tree <- ape::stree(12); tree$edge.length <- rep(1, 12)
  set.seed(1)
  d <- data.frame(a = rnorm(12), b = rnorm(12), row.names = tree$tip.label)
  d$a[7:12] <- NA; d$b[1:6] <- NA                       # never measured together
  fill <- function(x) suppressWarnings(impute(x, tree, verbose = FALSE, seed = 1))$completed
  f1 <- on10(fill(d)); f2 <- on10(fill(transform(d, b = -b)))
  expect_equal(f1$a, f2$a, tolerance = 1e-4)
  expect_equal(f1$b, -f2$b, tolerance = 1e-4)
})

test_that("the SE of a row counts the slope once for the row and once for its species value", {
  withr::local_options(pigauto.row_model = "means")   # (the model for species means, still the way out)
  o <- rows10()
  r <- on10(suppressWarnings(impute(o$d, o$tree, species_col = "species", covariates = o$z,
                                    verbose = FALSE, seed = 4, interval_method = "se")))
  l <- on10(.fit_baseline_latent(r$data, o$tree))
  s <- r$data$trait_map[[1]]$sd; w <- l$within * s^2; z <- o$z$z; n <- o$n
  G <- as.numeric(l$fit$Sigma_phy) * s^2 * stats::cov2cor(ape::vcv(o$tree)) +
    diag(as.numeric(l$fit$Sigma_res) * s^2, n)
  N <- diag(w / c(1, rep(3, n - 1)))
  W <- solve(G + N); one <- matrix(1, n)
  P <- W - W %*% one %*% solve(t(one) %*% W %*% one) %*% t(one) %*% W
  H <- diag(n) - N %*% P                                 # from species means to species values
  se <- sqrt((N - N %*% P %*% N)[1, 1] + w * 45 / 43 +
               (z[2:3] - 100 * H[1, 1])^2 * w / sum(z[-(1:3)]^2) +
               # estimated covariances between species (see test-review12.R)
               .par_row_var(l$fit, matrix(NA_real_, 3 * n, 1), r$data$obs_to_species, matrix(l$within),
                            matrix(Inf), 1L)[2:3] * s^2)
  expect_equal(unname(r$prediction$se[2:3, 1]), se, tolerance = 1e-4)
})

test_that("with two traits per row the slopes act through both", {
  o <- rows10(TRUE)
  pd <- suppressWarnings(preprocess_traits(o$d, o$tree, species_col = "species", covariates = o$z))
  a <- NULL; whole <- .slope_row_var
  local_mocked_bindings(.slope_row_var = function(fit, V, sp, maps, dev, W, df2, meas, joint) {
    a <<- list(fit = fit, V = V, sp = sp, maps = maps, dev = dev, W = W, df2 = df2,
               meas = meas, joint = joint)
    whole(fit, V, sp, maps, dev, W, df2, meas, joint)
  })
  l <- on10(.fit_baseline_latent(pd, o$tree))
  expect_true(a$joint)
  en <- a$fit$engine; at <- a$meas; m <- en$mats(en$par)
  fill <- function(V) {                 # the prediction of every row, covariances fixed
    g <- .row_message(V, a$sp, o$n, a$W)$mean; y <- en$Y
    y[, at] <- sweep(sweep(g, 2, en$centre[at]), 2, en$scale[at], "/")[en$ord, ]
    S <- en$pass(m$A, m$Sr, TRUE, y = y)$mu[order(en$ord), at]
    S <- sweep(sweep(S, 2, en$scale[at], "*"), 2, en$centre[at], "+")[a$sp, ]
    for (h in 1:2) {
      q <- 3 - h; i <- which(is.na(V[, h]) & !is.na(V[, q]))
      S[i, h] <- S[i, h] + a$W[h, q] / a$W[q, q] * (V[i, q] - S[i, q])
    }
    S
  }
  base <- fill(a$V)
  J <- lapply(1:2, function(i) {
    V <- a$V; V[, i] <- V[, i] - a$dev[, 1] * .01
    S <- fill(V); S[, i] <- S[, i] + a$dev[, 1] * .01
    (S - base)[2:3, 1] / .01
  })
  C <- crossprod(do.call(cbind, a$maps)) * a$W
  J <- do.call(cbind, J)
  expect_equal(whole(a$fit, a$V, a$sp, a$maps, a$dev, a$W, a$df2, a$meas, a$joint)[2:3, 1],
               rowSums((J %*% C) * J), tolerance = 1e-6)
})

test_that("cells hidden to judge the SEs do not show through the other trait of the row", {
  # The message of a species from its rows, with one trait hidden, is that of
  # rows in which the trait was never measured.
  set.seed(2)
  V <- matrix(rnorm(24), 12); sp <- rep(1:4, each = 3); W <- matrix(c(1, .9, .9, 1), 2)
  V[2, 1] <- NA
  seen <- .row_message(V, sp, 4L, W)
  V2 <- V; V2[1:3, 2] <- NA
  g <- .row_message(V2, sp, 4L, W)
  expect_equal(g$mean[1, 1], mean(V[c(1, 3), 1]))
  expect_false(isTRUE(all.equal(seen$mean[1, 1], g$mean[1, 1])))
  # and a fit with hidden, correlated traits runs through that part
  o <- rows10(TRUE); o$d$a[c(10:12, 22:24)] <- NA; o$d$b[31:33] <- NA
  pd <- suppressWarnings(preprocess_traits(o$d, o$tree, species_col = "species"))
  l <- on10(.fit_baseline_latent(pd, o$tree))
  expect_true(all(is.finite(l$row_se[is.na(o$d$a), 1])))
  expect_true(all(l$row_se >= l$row_se_model - 1e-12))
})

test_that("the SE does not depend on the number of draws", {
  set.seed(3)
  tree <- ape::rcoal(40)
  d <- data.frame(a = rnorm(40), b = rnorm(40), row.names = tree$tip.label)
  d$a[1:8] <- NA
  fit <- suppressWarnings(impute(d, tree, verbose = FALSE, seed = 1, missing_frac = .25))$fit
  fit$r_cal_bm[] <- 0.4                                  # pulled towards the mean
  one <- predict(fit, return_se = TRUE)
  many <- suppressWarnings(predict(fit, return_se = TRUE, n_imputations = 5L))
  expect_equal(unname(many$se_latent), unname(one$se_latent), tolerance = 1e-6)
})

test_that("short branches keep their length beside a very long one", {
  tree <- ape::read.tree(text = "((a:1,b:1):1,(c:1,(d:0.5,e:0.5):0.5):1,f:1e15);")
  q <- .mip_build_Qc(tree)
  expect_true(all(is.finite(q$tip_sqrt_d)))
  h <- diag(ape::vcv(tree))
  expect_equal(unname(q$tip_sqrt_d / max(q$tip_sqrt_d)), unname(sqrt(h / max(h))), tolerance = 1e-8)
})

test_that("reordered rows are refused when species have several rows", {
  o <- rows10(TRUE); o$d$species <- as.character(o$d$species)
  pd <- suppressWarnings(preprocess_traits(o$d, o$tree, species_col = "species"))
  truth <- pd$X_scaled; truth[is.na(truth)] <- 0
  pred <- truth; rownames(pred) <- pd$species_names[pd$obs_to_species]
  sp <- list(val_idx = 1:5, test_idx = 6:20)
  ev <- function(t, se = NULL) evaluate_imputation(pred, t, sp, pred_se = se)
  expect_no_error(ev(truth))
  o2 <- c(2, 1, 3:nrow(truth))
  expect_error(ev(truth[o2, ]), "another order")
  plain <- unclass(truth); attr(plain, "row_labels") <- NULL
  rownames(plain) <- seq_len(nrow(plain))
  expect_no_error(ev(plain))
  expect_error(ev(plain[o2, ]), "another order")
  se <- pred * 0 + 1; far <- c(4, 2, 3, 1, 5:nrow(pred))
  expect_no_error(ev(truth, se))
  expect_error(ev(truth, se[far, ]), "another order")
})

test_that("units do not change scores, signal, graphs or analysis imputations", {
  expect_equal(rmse_vec(c(1, 2) * 1e150, c(1 + 1e-14, 2) * 1e150) > 0, TRUE)
  expect_equal(rmse_vec(c(1e308, 0), c(-1e308, 0)) / 1e308, sqrt(2))
  set.seed(5)
  tree <- ape::rcoal(30)
  g <- build_phylo_graph(tree, k_eigen = 3L)
  for (k in c(1e-170, 1e170)) {
    tr <- tree; tr$edge.length <- tr$edge.length * k
    h <- build_phylo_graph(tr, k_eigen = 3L)
    expect_equal(h$adj, g$adj, tolerance = 1e-8)
    expect_true(all(is.finite(h$D_sq)))
  }
  skip_if_not_installed("phylolm")
  x <- as.numeric(ape::rTraitCont(tree))
  lam <- function(k) trait_signal(data.frame(x = x * k, row.names = tree$tip.label), tree)$estimate
  expect_equal(lam(1e-160), lam(1), tolerance = 1e-3)
  expect_equal(lam(1e160), lam(1), tolerance = 1e-3)
})

test_that("a design column near the largest number is scaled safely", {
  set.seed(1)
  a <- data.frame(x = c(NA, NA, rnorm(18)), y = sin(1:20), z = cos(1:20))
  fill <- function(u) {
    b <- a; b$y <- b$y * u
    multi_impute_analysis(b, y ~ x + z, "x", m = 3, seed = 1)$datasets[[1]]$x[1:2]
  }
  expect_equal(fill(1e308), fill(1), tolerance = 1e-6)
})

test_that("a file with blank cells keeps identifiers and labels as text", {
  f <- withr::local_tempfile(fileext = ".csv")
  writeLines(c("species,body mass,diet", "001,1,01", "002,2,1", "003,,"), f)
  d <- read_traits(f, factor_cols = "diet", na.strings = c("", "NA"))
  expect_identical(rownames(d), c("001", "002", "003"))
  expect_identical(names(d), c("body mass", "diet"))
  expect_identical(as.character(d$diet), c("01", "1", NA))
  writeLines(c("species,diet", "a,x", "b,", "c,-"), f)
  expect_identical(read_traits(f, na.strings = c("", "-"))$diet, c("x", NA, NA))
})

test_that("comparison plots take factors", {
  withr::local_pdf(NULL)
  s <- data.frame(trait = factor("a"), type = factor("continuous"),
                  method = factor(c("baseline", "pigauto")), metric = factor("rmse"), value = c(2, 1))
  expect_no_error(plot_comparison(s))
})

test_that("the reported path of an ordered trait is the one its values come from", {
  tm <- list(list(name = "o", type = "ordinal", latent_cols = 2L), list(name = "x", type = "continuous"))
  fits <- list(exact = list(ordinal_path_chosen = c(`2` = "bm_mvn")),
               per_column = list(ordinal_path_chosen = c(`2` = "threshold_joint")))
  expect_identical(.ordinal_paths(tm, c(o = "per_column", x = "exact"), fits), c(`2` = "threshold_joint"))
  expect_identical(.ordinal_paths(tm, c(o = "exact", x = "exact"), fits), c(`2` = "bm_mvn"))
  expect_null(.ordinal_paths(tm[2], c(x = "exact"), fits))
})

test_that("a copy of a covariate in another unit does not change the joint model", {
  set.seed(6)
  tree <- ape::rcoal(50)
  x <- as.numeric(ape::rTraitCont(tree))
  d <- data.frame(a = x + rnorm(50, sd = .3), b = x + rnorm(50, sd = .5), row.names = tree$tip.label)
  d$a[1:8] <- NA; d$b[5:12] <- NA
  cv <- data.frame(C = rnorm(50, 10, 3), G = rnorm(50), row.names = tree$tip.label)
  fill <- function(cv) {
    pd <- preprocess_traits(d, tree, covariates = cv)
    on10(.fit_baseline_latent(pd, tree))$mu
  }
  one <- fill(cv)
  expect_equal(fill(transform(cv, F = 32 + 1.8 * C)), one, tolerance = 1e-8)
  # (which two of three dependent ones are used does not depend on their names)
  three <- transform(cv, H = C - 2 * G)
  expect_equal(fill(stats::setNames(three, c("Z", "B", "A"))), fill(three), tolerance = 1e-4)
})

test_that("the SEs of the joint model do not depend on the names of the species", {
  set.seed(7)
  tree <- ape::rcoal(50)
  x <- as.numeric(ape::rTraitCont(tree))
  d <- data.frame(a = x + rnorm(50, sd = .3), b = x + rnorm(50, sd = .5), row.names = tree$tip.label)
  d$a[x > stats::quantile(x, .7)] <- NA; d$b[5:12] <- NA
  se <- function(new) {
    tr <- tree; tr$tip.label <- new; e <- d; rownames(e) <- new
    on10(.fit_baseline_latent(preprocess_traits(e, tr), tr))$se[new, ]
  }
  expect_equal(unname(se(paste0("s", sample(100:149)))), unname(se(tree$tip.label)), tolerance = 1e-4)
})

test_that("the network sees distances without a unit", {
  set.seed(8)
  tree <- ape::rcoal(20); tr <- tree; tr$edge.length <- tr$edge.length * 1024
  g <- build_phylo_graph(tree, k_eigen = 2L)$D_sq; h <- build_phylo_graph(tr, k_eigen = 2L)$D_sq
  expect_equal(h / .attention_unit(h)^2, g / .attention_unit(g)^2)
  skip_if_not(torch::torch_is_installed())
  withr::local_options(pigauto.device = "cpu")
  d <- data.frame(a = as.numeric(ape::rTraitCont(tree)), b = rnorm(20), row.names = tree$tip.label)
  d$a[1:3] <- NA
  net <- function(t) suppressWarnings(suppressMessages(
    impute(d, t, gnn = TRUE, epochs = 20L, verbose = FALSE, seed = 1)))
  one <- net(tree); two <- net(tr)
  expect_equal(two$completed, one$completed, tolerance = 1e-5)
  old <- one$fit; old$graph$attention_unit <- NULL       # a fit of an earlier version still predicts
  expect_no_error(predict(old))
})

test_that("mixed-model imputations do not depend on the unit of a predictor", {
  skip_if_not_installed("jomo"); skip_if_not_installed("lme4")
  set.seed(3)
  n <- 100; g <- rep(1:20, each = 5); u <- rnorm(20)
  z <- data.frame(x = 50 + 8 * rnorm(n), w = rnorm(n), gr = factor(g))
  z$y <- 2 + .15 * z$x + z$w + u[g] + rnorm(n); z$x[sample(n, 25)] <- NA
  fill <- function(k) {
    e <- z; e$x <- e$x * k
    m <- suppressWarnings(multi_impute_analysis(e, y ~ x + w + (1 | gr), "x", model = "lmer",
                                                m = 2, seed = 1))
    m$datasets[[2]]$x[is.na(z$x)] / k
  }
  one <- fill(1)
  expect_equal(fill(0.001), one, tolerance = 1e-4)
  expect_lt(stats::sd(one), 15)
})
