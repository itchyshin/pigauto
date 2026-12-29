# Findings of the last review before 0.14.0.

test_that("draws that the data rule out are drawn again, not used", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  # A proportion that is an exact function of a composition makes the target a narrow ridge. Two of 40 tables
  # had counts above 1e50 where the largest measured count was 28.
  skip_on_cran()
  n <- 100; q <- 5
  set.seed(1000018); tree <- ape::rcoal(n); C <- t(chol(cov2cor(ape::vcv(tree))))
  S <- matrix(.5, q, q) + diag(.5, q)
  Z <- (C %*% matrix(rnorm(n * q), n) %*% chol(S)) * sqrt(.7) + matrix(rnorm(n * q), n) %*% chol(S) * sqrt(.3)
  w <- rnorm(n); comp <- exp(cbind(.6 * Z[, 4], .4 * Z[, 5], 0)); comp <- comp / rowSums(comp)
  d <- data.frame(x = Z[, 1] + .7 * w, y = Z[, 2], cnt = as.integer(rpois(n, exp(2 + .6 * Z[, 3]))), pr = plogis(Z[, 4]),
                  p1 = comp[, 1], p2 = comp[, 2], p3 = comp[, 3], row.names = tree$tip.label)
  sizes <- sapply(ape::subtrees(tree), function(t) length(t$tip.label)); ok <- which(sizes >= 8 & sizes <= 25)
  gone <- rownames(d) %in% ape::subtrees(tree)[[ok[sample.int(length(ok), 1)]]]$tip.label; d[gone, ] <- NA
  m <- suppressWarnings(suppressMessages(multi_impute(
    d, tree, m = 40, verbose = FALSE, seed = 18, log_transform = FALSE, trait_types = c(pr = "proportion"),
    multi_proportion_groups = list(g = c("p1", "p2", "p3")), covariates = data.frame(w = w, row.names = tree$tip.label))))
  expect_lt(max(sapply(m$datasets, function(z) max(z$cnt))), 1000)
})

test_that(".settled_draws() replaces far draws, and gives up when they do not come back", {
  lp <- function(v) -sum(v^2) / 2
  set.seed(1); v <- matrix(rnorm(40), 20); far <- v; far[3, ] <- 50
  out <- pigauto:::.settled_draws(far, lp, function(v) v)
  expect_lt(max(abs(out)), 10); expect_equal(out[-3, ], v[-3, ])
  expect_identical(pigauto:::.settled_draws(v, lp, function(v) stop("not needed")), v)
  expect_null(pigauto:::.settled_draws(far, lp, function(v) { v[1, ] <- 50; v }))
  expect_null(pigauto:::.settled_draws(far, lp, function(v) NULL))
})

test_that("three class traits with one row for most species can be drawn", {
  # (a draw in which the rows of two traits are the same to rounding stopped with "'data' must be of a vector type")
  skip_on_cran()
  data(avonet300, tree300, envir = environment())
  cols <- c("Species_Key", "Mass", "Wing.Length", "Trophic.Level", "Primary.Lifestyle", "Migration")
  set.seed(1); n <- 50; tree <- ape::keep.tip(tree300, tree300$tip.label[1:n])
  b <- avonet300[match(tree$tip.label, avonet300$Species_Key), cols]
  e <- b[sample(n, n / 10), ]; e$Mass <- e$Mass * exp(rnorm(nrow(e), 0, .1))
  d <- droplevels(rbind(b, e)); d$Mass[sample(nrow(d), n / 8)] <- NA
  m <- suppressWarnings(suppressMessages(multi_impute(d, tree, m = 5, species_col = "Species_Key", seed = 1, verbose = FALSE)))
  expect_length(m$datasets, 5L)
  expect_false(anyNA(m$datasets[[1L]]$Mass)); expect_lt(max(m$datasets[[1L]]$Mass), 1e6)
})

test_that("a column of names among the traits is named, also with several rows per species", {
  set.seed(1); tree <- ape::rcoal(20)
  d <- data.frame(sp = rep(tree$tip.label, each = 2), y = rnorm(40), other = rep(paste("name", 1:20), each = 2),
                  diet = sample(c("a", "b", "c", "e"), 40, TRUE), stringsAsFactors = TRUE)
  d$sp <- as.character(d$sp); d$y[1:3] <- NA
  chk <- suppressMessages(check_pigauto(d, tree, species_col = "sp"))$messages
  expect_match(chk$text[chk$code == "names_as_trait"], "'other'", fixed = TRUE)
  expect_false(any(grepl("diet", chk$text[chk$code == "names_as_trait"])))
  expect_error(multi_impute(d, tree, m = 2, species_col = "sp", verbose = FALSE), "`other`.*column of names")
  expect_false("names_as_trait" %in% suppressMessages(check_pigauto(d[-3], tree, species_col = "sp"))$messages$code)
})

test_that("the compiled classes agree with the R code they replace", {
  set.seed(2); tree <- ape::rcoal(15); sp <- rep(tree$tip.label, each = 2)
  z <- rep(rnorm(15), each = 2) + rnorm(30, 0, .5)
  d <- data.frame(sp = sp, y = z + rnorm(30, 0, .5), b = factor(z > 0), o = cut(z, c(-Inf, -.5, .5, Inf), labels = c("l", "m", "h"), ordered_result = TRUE))
  d$y[1:3] <- NA; d$b[5:6] <- NA
  p <- suppressMessages(preprocess_traits(d, tree, species_col = "sp"))
  x <- pigauto:::.cl_data(p, tree); mo <- pigauto:::.cl_model(x); at <- pigauto:::.cl_target(x, mo)
  f <- pigauto:::.cl_fit(x); v <- f$v + 0.1
  for (w in list(f$v, v)) {
    e <- pigauto:::.cl_ep(x, mo$mats(w), mo$cuts(w), near = 1e-7)
    expect_equal(at(w)$lp, e$lZ - sum(w^2) / 2, tolerance = 1e-5)
  }
  g <- at(v)$g; num <- vapply(seq_along(v), function(j) (at(replace(v, j, v[j] + 1e-4))$lp - at(replace(v, j, v[j] - 1e-4))$lp) / 2e-4, 0)
  expect_equal(g, num, tolerance = 1e-2)
  both <- attr(at, "slopes")(cbind(f$v, v)); expect_equal(both$lp, c(at(f$v)$lp, at(v)$lp), tolerance = 1e-4)
})

test_that("the compiled sweeps give the numbers of the R code they replace", {
  set.seed(3); tree <- ape::rcoal(12); sp <- rep(tree$tip.label, c(1:3, rep(2, 9)))
  n <- length(sp); z <- rnorm(12)[match(sp, tree$tip.label)] + rnorm(n, 0, .5)
  d <- data.frame(sp = sp, y = z + rnorm(n, 0, .5), b = factor(z > 0), k = factor(c("a", "b", "c")[1 + (z > -.4) + (z + rnorm(n, 0, .3) > .4)]))
  d$y[1:3] <- NA; d$b[5:6] <- NA; d$k[8] <- NA
  ns <- asNamespace("pigauto"); x <- ns$.cl_data(suppressMessages(preprocess_traits(d, tree, species_col = "sp")), tree); f <- ns$.cl_fit(x)
  V <- rbind(f$v, f$v + 0.1, f$v - 0.2)
  slow <- list(); set.seed(9)
  Z <- x$obs; b <- ns$.cl_bounds(x, f$mo$cuts(f$v)); Z[x$cells] <- ns$.cl_tn(f$ep$mc, sqrt(f$ep$vc), b$lo, b$hi)
  for (i in 1:3) {
    m <- f$mo$mats(V[i, ]); b <- ns$.cl_bounds(x, f$mo$cuts(V[i, ])); y <- x; y$Y <- Z
    for (s in seq_len(if (i == 1) 28 else 8)) {
      g <- ns$.rm_pass(y, m, 2L); fit <- ns$.rm_effects(y, g$b) + ns$.rm_rows(y, g$u)
      for (k in y$cls) {
        at <- which(y$ck == k); rows <- row(Z)[y$cells[at]]; cd <- ns$.cl_cond(y$Y, fit, m$W, k, rows)
        y$Y[rows, k] <- ns$.cl_tn(cd$mean, sqrt(cd$var), b$lo[at], b$hi[at])
      }
    }
    Z <- y$Y; slow[[i]] <- list(Z = unname(Z), fit = unname(fit))
  }
  fast <- list(); set.seed(9)
  ns$.cl_walk(x, f, V, function(i, m, cuts, Z, fit) fast[[i]] <<- list(Z = unname(Z), fit = unname(fit)))
  expect_equal(fast, slow, tolerance = 1e-6)
})

test_that("rounding in the covariances does not turn the draws of class traits", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  # (before, 1 and 2 threads differed by 0.08 here)
  set.seed(5); tree <- ape::rtree(30); sp <- rep(tree$tip.label, each = 3)
  u <- as.numeric(scale(ape::rTraitCont(tree)))[match(sp, tree$tip.label)]; z <- function() .7 * u + .7 * rnorm(90)
  d <- data.frame(species = sp, x = z(), yn = factor(ifelse(z() > 0, "yes", "no")), o = factor(findInterval(z(), c(-.5, .5)), ordered = TRUE),
                  k = factor(c("a", "b", "c")[findInterval(z(), c(-.4, .4)) + 1L]), zc = as.integer(ifelse(z() > 0, rpois(90, exp(1 + .5 * u)), 0)))
  for (j in 2:6) d[[j]][sample(90, 20)] <- NA
  fill <- function(t) suppressMessages(suppressWarnings(
    impute(d, tree, species_col = "species", trait_types = c(zc = "zi_count"), seed = 1, threads = t)))$prediction
  one <- fill(1L); two <- fill(2L)
  expect_equal(two$imputed_latent, one$imputed_latent, tolerance = 1e-6)
  expect_equal(two$se, one$se, tolerance = 1e-6)
})

test_that("draws without a value are never taken as settled", {
  v <- matrix(0, 1L, 3L)
  expect_null(pigauto:::.settled_draws(v, function(x) -Inf, function(v) v))
  expect_identical(pigauto:::.settled_draws(v, function(x) 0, function(v) v), v)
})
