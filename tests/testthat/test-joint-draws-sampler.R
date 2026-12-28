# The chain behind the joint draws against numerical integration.

test_that("draws reach both ends of the tree signal", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  tree <- ape::read.tree(text = "((a:1,b:9):9,(c:1,d:1):9,(e:1,f:1):9,(g:1,h:1):9);")
  tables <- list(c(-1, -.5, 0, .5, 1, .5, 2, NA),      # the fit says signal 1
                 c(1, -1, 2, -2, 1.5, -1, 0.3, NA))    # and here 0
  for (k in 1:2) {
    x <- stats::setNames(tables[[k]], letters[1:8]); tg <- draws_target(x, tree)
    if (k == 1L) expect_equal(tg[["fill"]], 1.4103, tolerance = 1e-3)
    f <- .joint_pmm_tree(matrix(x, dimnames = list(names(x), "a")), tree)
    m0 <- f$engine$mats; lam <- numeric(0)
    f$engine$mats <- function(p) { m <- m0(p); lam <<- c(lam, m$Sp[1] / (m$Sp[1] + m$Sr[1])); m }
    set.seed(8); d <- .joint_pmm_tree_draws(f, 1500L)
    v <- vapply(d, function(z) z[8, 1], 0)
    expect_lt(abs(mean(v) - tg[["fill"]]), 0.1 * stats::sd(v))
    expect_equal(mean(lam < 0.5), tg[["low"]], tolerance = 0.05 / tg[["low"]])
    expect_lt(attr(d, "sampling")$rhat, 1.1)
  }
})

test_that("chains that disagree are reported", {
  set.seed(1); a <- lapply(1:4, function(i) matrix(rnorm(200), 100))
  expect_lt(.chain_agreement(a)$rhat, 1.05)
  a[[2]][, 2] <- a[[2]][, 2] + 3
  expect_gt(.chain_agreement(a)$rhat, 1.3)
  withr::local_options(pigauto.mar_shift = TRUE)
  tr <- ape::rtree(20); d <- data.frame(x = c(NA, rnorm(19)), row.names = tr$tip.label)
  run <- function() multi_impute(d, tr, m = 3L, seed = 1, log_transform = FALSE, verbose = FALSE,
                                draws_method = "joint")
  mi <- run()
  expect_true(mi$posterior$sampling$ok)
  expect_output(print(mi), "Covariances: independent draws")
  # the profile fails and the chains in its place disagree
  local_mocked_bindings(.chain_agreement = function(x) list(chains = 4L, rhat = 3, ess = 1),
                        .profile_sampler = function(...) stop("no"))
  expect_warning(mi <- suppressMessages(run()), "not reliable")
  expect_output(print(mi), "R-hat 3.00")
  expect_false(mi$posterior$sampling$ok)
  expect_true(mi$posterior$converged)
})
