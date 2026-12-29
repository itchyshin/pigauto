# multi_impute(draws_method = "joint") for traits that are not continuous.

# One table with every type, 30% gaps, one row per species, rows shuffled.
jt_table <- function(n = 60L, seed = 5L) {
  withr::local_seed(seed)
  tree <- ape::rcoal(n); tree$tip.label <- paste0("s", seq_len(n))
  R <- chol(0.6 * stats::cov2cor(ape::vcv(tree)) + 0.4 * diag(n))
  S <- matrix(0.6, 9, 9); diag(S) <- 1
  z <- crossprod(R, matrix(stats::rnorm(n * 9), n)) %*% chol(S)
  zi <- ifelse(z[, 7] > -0.3, pmax(1, round(exp(1.5 + 0.7 * z[, 8]))), 0)
  d <- data.frame(
    y = z[, 1],
    count = as.integer(round(exp(1.5 + 0.7 * z[, 2]))),
    prop = stats::plogis(z[, 3]),
    yes = factor(ifelse(z[, 4] > 0, "yes", "no"), levels = c("yes", "no")),
    ord = factor(cut(z[, 5], c(-Inf, -0.6, 0.6, Inf), labels = c("low", "mid", "high")),
                 levels = c("low", "mid", "high"), ordered = TRUE),
    diet = factor(c("c", "a", "b")[max.col(cbind(z[, 6], z[, 9], stats::rnorm(n)))]),
    zi = as.integer(zi), row.names = tree$tip.label)
  full <- d <- d[sample(n), ]
  for (j in seq_along(d)) d[sample(n, round(0.3 * n)), j] <- NA
  list(d = d, full = full, tree = tree)
}
jt_types <- c(prop = "proportion", zi = "zi_count", count = "count")
jt_draw <- function(d, tree, m = 4L, seed = 1L, types = jt_types[names(jt_types) %in% names(d)], ...) {
  suppressMessages(multi_impute(d, tree, m = m, draws_method = "joint", seed = seed, trait_types = types,
                                log_transform = FALSE, verbose = FALSE, ...))
}
jt_all <- local({ kept <- NULL; function() { if (is.null(kept)) { s <- jt_table(); kept <<- c(s, list(mi = jt_draw(s$d, s$tree))) }; kept } })

test_that("the joint draws fill every type and leave measured cells alone", {
  s <- jt_all(); mi <- s$mi; d <- s$d
  expect_identical(mi$draws_method, "joint")
  expect_length(mi$datasets, 4L)
  for (q in c(mi$datasets, list(mi$pooled_point))) {
    expect_false(anyNA(q))
    expect_identical(lapply(q, class), lapply(d, class))
    expect_identical(lapply(q, levels), lapply(d, levels))
    expect_identical(rownames(q), rownames(d))
    for (v in names(d)) expect_identical(q[[v]][!is.na(d[[v]])], d[[v]][!is.na(d[[v]])])
    expect_type(q$count, "integer"); expect_type(q$zi, "integer")
    expect_true(all(q$count >= 0L & q$zi >= 0L))
    expect_true(all(q$prop > 0 & q$prop < 1))
  }
  expect_identical(unname(mi$imputed_mask), unname(is.na(d)))
  # the tables differ in the gaps of every trait
  for (v in names(d)) expect_false(all(vapply(mi$datasets[-1L], function(q) identical(q[[v]], mi$datasets[[1L]][[v]]), NA)))
  # both parts of the zero-heavy count are drawn
  gaps <- unlist(lapply(mi$datasets, function(q) q$zi[is.na(d$zi)]))
  expect_true(any(gaps == 0L) && any(gaps > 0L))
})

test_that("the same seed gives the same tables, and the caller's random numbers stay", {
  s <- jt_table(); d <- s$d[c("y", "yes", "count")]
  set.seed(3); before <- .Random.seed
  a <- jt_draw(d, s$tree, m = 2L); expect_identical(.Random.seed, before)
  expect_identical(jt_draw(d, s$tree, m = 2L)$datasets, a$datasets)
})

test_that("yes/no, count and text columns keep their storage", {
  s <- jt_table()
  b <- s$d$yes == "yes"
  for (as_b in list(as.numeric, as.integer, as.logical)) {
    d <- data.frame(y = s$d$y, b = as_b(b), row.names = rownames(s$d))
    q <- jt_draw(d, s$tree, m = 2L, types = c(b = "binary"))$datasets[[1L]]$b
    expect_identical(typeof(q), typeof(d$b))
    expect_true(all(q %in% c(0, 1)))
    expect_identical(q[!is.na(d$b)], d$b[!is.na(d$b)])
  }
  d <- data.frame(y = s$d$y, diet = as.character(s$d$diet), count = as.numeric(s$d$count), row.names = rownames(s$d))
  q <- jt_draw(d, s$tree, m = 2L)$datasets[[2L]]
  expect_type(q$diet, "character"); expect_true(all(q$diet %in% c("a", "b", "c")))
  expect_true(all(q$count == round(q$count) & q$count >= 0))
})

test_that("one draw fills all traits of a table, so their relation is kept", {
  # Two traits that are nearly the same on the latent scale, with gaps in the
  # same species: separate draws would agree in about half of these.
  withr::local_seed(8)
  n <- 150L; tree <- ape::rcoal(n)
  z <- drop(crossprod(chol(0.5 * stats::cov2cor(ape::vcv(tree)) + 0.5 * diag(n)), stats::rnorm(n)))
  d <- data.frame(b = factor(z > 0), k = as.integer(round(exp(2 + z))), row.names = tree$tip.label)
  gap <- sample(n, 45L); d[gap, ] <- NA
  mi <- jt_draw(d, tree, m = 10L, types = c(k = "count"))
  rel <- vapply(mi$datasets, function(q) stats::cor(q$b[gap] == "TRUE", log1p(q$k[gap])), 0)
  expect_gt(mean(rel), 0.6)
})

test_that("the interval of a gap holds one more draw in about 95% of cases, also from few tables", {
  s <- jt_all()
  d <- s$d[c("y", "count", "prop")]; ty <- jt_types[intersect(names(jt_types), names(d))]
  few <- jt_draw(d, s$tree, m = 6L, types = ty); more <- jt_draw(d, s$tree, m = 300L, types = ty)
  iv <- few$posterior$cell_interval
  hold <- vapply(seq_len(nrow(iv)), function(i) {
    v <- vapply(more$datasets, function(q) as.numeric(q[[iv$trait[i]]][iv$row[i]]), 0)
    mean(v >= iv$lower[i] - 1e-9 & v <= iv$upper[i] + 1e-9)
  }, 0)
  expect_gt(mean(hold), 0.92); expect_lt(mean(hold), 0.985)
})

test_that("printing, the summaries of the gaps, fitting and pooling work", {
  s <- jt_all(); mi <- s$mi; d <- s$d
  out <- paste(capture.output(print(mi)), collapse = "\n")
  expect_match(out, "one joint model for all traits")
  expect_false(grepl("NA = NA|settle", out))
  iv <- mi$posterior$cell_interval
  expect_setequal(unique(iv$trait), c("y", "count", "prop", "zi"))
  expect_identical(nrow(iv), sum(is.na(d[c("y", "count", "prop", "zi")])))
  expect_true(all(iv$lower <= iv$median & iv$median <= iv$upper))
  pr <- mi$posterior$cell_probability
  expect_setequal(unique(pr$trait), c("yes", "ord", "diet"))
  expect_equal(unname(c(tapply(pr$probability, paste(pr$trait, pr$row), sum))), rep(1, sum(is.na(d[c("yes", "ord", "diet")]))))
  one <- pr[pr$trait == "diet" & pr$class == "a", ][1L, ]
  expect_equal(one$probability, mean(vapply(mi$datasets, function(q) q$diet[one$row] == "a", NA)))
  expect_true(all(mi$se[!mi$imputed_mask] == 0)); expect_false(anyNA(mi$se))
  expect_true(all(mi$se[, c("yes", "diet")] <= 2 / 3))
  # what the simulations found about slopes is said where the tables are used
  expect_match(gsub("\\s+", " ", out), "too close to zero: diet, zi; yes, ord (if they follow the tree closely).", fixed = TRUE)
  expect_message(fits <- with_imputations(mi, function(q) stats::lm(y ~ yes + count + ord + diet + zi, data = q)),
                 "too close to zero: diet, zi")
  pooled <- pool_mi(fits)
  expect_true(all(is.finite(pooled$estimate)) && all(pooled$std.error > 0))
})

test_that("tables of numbers only carry no note about slopes, and a class that nobody has is not drawn", {
  s <- jt_table()
  d <- s$d[c("y", "count", "prop")]
  mi <- suppressWarnings(jt_draw(d, s$tree, m = 2L))
  expect_no_message(with_imputations(mi, function(q) stats::lm(y ~ count, data = q)) |> suppressWarnings())
  expect_null(mi$posterior$cell_probability)
  d <- s$d[c("y", "diet", "ord")]
  d$diet <- factor(d$diet, levels = c("z", "a", "b", "c")); d$ord[d$ord %in% "mid"] <- NA
  q <- suppressWarnings(jt_draw(d, s$tree, m = 6L))$datasets
  expect_false(any(unlist(lapply(q, function(x) c(x$diet == "z", x$ord == "mid")))))
})

# The note about slopes: the messages of one call that hold it.
jt_flat <- function(expr) {
  said <- character()
  value <- withCallingHandlers(expr, message = function(m) {
    said <<- c(said, conditionMessage(m)); invokeRestart("muffleMessage")
  })
  list(value = value, note = grep("too close to zero", said, value = TRUE))
}

test_that("the default takes every type and gives the same data sets as \"joint\"", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  s <- jt_table()
  run <- function(v, ...) {
    jt_flat(multi_impute(s$d[v], s$tree, m = 2L, seed = 3L, log_transform = FALSE,
                         trait_types = if (any(names(jt_types) %in% v)) jt_types[names(jt_types) %in% v], ...))
  }
  others <- setdiff(names(s$d), "y")
  for (v in c(lapply(others, function(v) c("y", v)), list(names(s$d)))) {
    a <- run(v)
    b <- run(v, draws_method = "joint")
    expect_identical(a$value$draws_method, "joint")
    expect_identical(a$value$datasets, b$value$datasets)
    # one note in each call, only when a filled trait of such a type has gaps
    flat <- intersect(v, c("yes", "ord", "diet", "zi"))
    expect_identical(length(a$note), as.integer(length(flat) > 0L), label = paste(v, collapse = "+"))
    expect_identical(b$note, a$note)
    for (name in flat) expect_match(a$note, paste0("\\b", name, "\\b"))
    expect_length(run(v, verbose = FALSE)$note, 0L)
  }
})

test_that("no note when only numbers have gaps", {
  s <- jt_table()
  d <- s$d[c("y", "count", "prop", "yes", "diet")]
  d$yes <- s$full$yes; d$diet <- s$full$diet
  got <- jt_flat(multi_impute(d, s$tree, m = 2L, seed = 1L, log_transform = FALSE,
                              trait_types = jt_types[c("prop", "count")]))
  expect_identical(got$value$draws_method, "joint")
  expect_length(got$note, 0L)
})

test_that("tables the joint draws cannot make stop with the reason", {
  s <- jt_table()
  d <- s$d[c("y", "yes")]
  p <- data.frame(y = s$d$y, a = 0.2, b = 0.3, c = 0.5, row.names = rownames(s$d)); p$a[-(1:2)] <- p$b[-(1:2)] <- p$c[-(1:2)] <- NA   # (two complete rows)
  expect_error(jt_draw(p, s$tree, multi_proportion_groups = list(g = c("a", "b", "c"))), "composition")
  expect_error(jt_draw(s$full[c("y", "yes")], s$tree), "no missing cells")
  # the default stops for the same tables, with no diagnostic draws in their place
  expect_error(multi_impute(p, s$tree, m = 2L, verbose = FALSE, multi_proportion_groups = list(g = c("a", "b", "c"))),
               "'g' \\(a composition with fewer than 3 complete rows, or the same in every row\\)")
  # no chain to fall back on when the model cannot be fitted
  local_mocked_bindings(.joint_pmm_tree = function(...) NULL)
  expect_error(jt_draw(d, s$tree), "could not be fitted")
})

test_that("the covariances are drawn straight from the fit, also with classes, and `sampling` says so", {
  s <- jt_table(); how <- aim <- NULL
  true_draws <- .joint_pmm_tree_draws; true_sampler <- .profile_sampler
  local_mocked_bindings(
    .joint_pmm_tree_draws = function(..., sampler) { how <<- sampler; true_draws(..., sampler = sampler) },
    .profile_sampler = function(..., aim) { aim_now <- aim; aim <<- aim_now; true_sampler(..., aim = aim_now) })
  d <- s$d["y"]; for (v in c("a", "b", "c")) d[[v]] <- d$y + stats::rnorm(nrow(d))
  d$yes <- s$d$yes
  mi <- jt_draw(d, s$tree, m = 2L)
  expect_identical(how, "profile"); expect_null(aim)
  expect_identical(mi$posterior$sampling[c("chains", "ok", "way")], list(chains = 0L, ok = TRUE, way = "fitted"))
  expect_gt(mi$posterior$sampling$taken, 0.35)   # (the share of the steps that was taken)
  # when that does not work: a normal distribution with many columns, weighted draws with few
  local_mocked_bindings(.fit_sampler = function(...) NULL)
  expect_warning(mi <- jt_draw(d, s$tree, m = 2L), "normal distribution around the fit")
  expect_null(aim); expect_identical(mi$posterior$sampling, list(chains = 0L, ok = NA, way = "normal"))
  mi <- jt_draw(s$d[c("y", "count")], s$tree, m = 20L)
  expect_equal(aim, 800)
  expect_gte(mi$posterior$sampling$ess, if (isTRUE(mi$posterior$sampling$ok)) 200 else 0)
})

test_that("what is asked of the weighted draws depends on the number of datasets and species", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  got <- NULL
  # (only the settings matter here: without weighted draws the normal distribution takes over)
  local_mocked_bindings(.fit_sampler = function(...) NULL, .profile_sampler = function(at, start, corr, m, ...) { got <<- list(...); stop("not needed") })
  s <- jt_table()
  jt_draw(s$d[c("y", "yes")], s$tree, m = 20L)
  expect_equal(got$aim, 800); expect_null(got$design); expect_null(got$need); expect_gte(got$size, 500)
  jt_draw(s$d[c("y", "yes")], s$tree, m = 600L)
  expect_equal(got$aim, 2000)
  skip_on_cran()
  withr::local_options(pigauto.class_draws = "exact")      # (else more than 100 species never get to weighted draws)
  big <- jt_table(2001L)
  jt_draw(big$d[c("y", "yes")], big$tree, m = 40L)
  expect_identical(got$design, "laplace"); expect_equal(got$need, 120); expect_lt(got$size, 500); expect_null(got$aim)
  # numbers alone keep the usual start
  jt_draw(big$d[c("y", "count")], big$tree, m = 2L)
  expect_null(got$design); expect_null(got$aim)
})

test_that("the share of a class among the draws is the probability the model gives", {
  skip_on_cran(); skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  # (the same prior for both: the draws have a wider one, and are then less sure of a class than the fill)
  withr::local_options(pigauto.draw_prior = "fit")
  s <- jt_all()
  dat <- suppressMessages(preprocess_traits(s$d, s$tree, trait_types = jt_types, log_transform = FALSE))
  lat <- .fit_baseline_latent(dat, s$tree)
  mi <- jt_draw(s$d, s$tree, m = 400L)
  pr <- mi$posterior$cell_probability
  said <- stats::plogis(lat$mu[rownames(s$d)[pr$row[pr$trait == "yes"]], "yes"])
  isv2 <- pr$class[pr$trait == "yes"] == dat$trait_map$yes$levels[2L]
  expect_lt(max(abs(said - pr$probability[pr$trait == "yes"])[isv2]), 0.12)
})

test_that("a trait with one measured value is filled with it, as impute() does", {
  s <- jt_table(); d <- s$d["y"]; n <- nrow(d); hole <- seq(3L, n, by = 4L); put <- function(x) { x[hole] <- NA; x }
  d$yes <- put(factor(rep("yes", n), levels = c("no", "yes"))); d$no <- put(factor(rep("no", n), levels = c("no", "yes")))
  d$rank <- put(factor(rep("b", n), levels = c("a", "b", "c"), ordered = TRUE)); d$diet <- put(factor(rep("fish", n), levels = c("seed", "fish", "fruit")))
  d$num <- put(rep(4.5, n)); d$zero <- put(rep(0L, n)); d$many <- put(rep_len(c(2L, 5L, 9L, 14L), n))
  types <- c(zero = "zi_count", many = "zi_count")
  said <- capture_messages(mi <- multi_impute(d, s$tree, m = 3L, seed = 1L, log_transform = FALSE, trait_types = types))
  expect_match(paste(said, collapse = " "), "Only one value was measured of 'yes', 'no', 'rank', 'diet', 'num', 'zero'")
  expect_match(paste(said, collapse = " "), "No measured count of 'many' is zero")
  expect_match(paste(said, collapse = " "), "too close to zero: many\\.")       # (not said of a trait that never varies)
  one <- suppressWarnings(suppressMessages(impute(d, s$tree, log_transform = FALSE, trait_types = types, verbose = FALSE)))$completed
  for (t in c(mi$datasets, list(mi$pooled_point))) {
    expect_false(anyNA(t)); expect_true(all(t$many > 0))
    for (v in c("yes", "no", "rank", "diet", "num", "zero")) expect_equal(as.character(t[[v]]), as.character(one[[v]]))
  }
  expect_true(all(mi$se[hole, c("yes", "no", "rank", "diet", "num", "zero")] == 0))
})

test_that("a class and a covariate go together with one row per species", {
  s <- jt_table(); d <- s$d[c("y", "yes")]
  mi <- jt_draw(d, s$tree, covariates = data.frame(t = seq_len(nrow(d))))
  expect_identical(mi$draws_method, "joint"); expect_false(anyNA(mi$datasets[[1]]))
})
