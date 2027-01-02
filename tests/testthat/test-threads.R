# How many threads the matrix libraries may use during a call (R/threads.R).
#
# Most tests replace the libraries with a stand-in, so that they give the same answer with
# 1 processor core and on machines without OpenBLAS. The few that use the real libraries
# say what they skip.

# A pretend matrix library. Returns an environment with its current numbers and every setting.
fake_threads <- function(omp = 8L, blas = 8L, name = "OpenBLAS",
                         config = "OpenBLAS 0.3.26 USE_OPENMP MAX_THREADS=64", allowed = 8L,
                         env = parent.frame()) {
  lib <- new.env()
  lib$omp <- omp
  lib$blas <- blas
  lib$sets <- list()
  testthat::local_mocked_bindings(
    .threads_get = function() list(blas = name, blas_threads = lib$blas, omp_threads = lib$omp,
                                   config = config),
    .threads_set = function(omp, blas) {
      lib$sets <- c(lib$sets, list(c(omp, blas)))
      if (!is.na(omp)) lib$omp <- as.integer(omp)
      if (!is.na(blas)) lib$blas <- as.integer(blas)
      invisible(NULL)
    },
    .torch_loaded = function() FALSE,
    .package = "pigauto", .env = env)
  local_no_limits(allowed, env)
  lib
}

# No option or variable of this machine or test run decides the result.
local_no_limits <- function(allowed = NULL, env = parent.frame()) {
  withr::local_options(list(pigauto.max_threads = allowed, pigauto.threads = NULL,
                            mc.cores = NULL), .local_envir = env)
  withr::local_envvar(c("_R_CHECK_LIMIT_CORES_" = ""), .local_envir = env)
}

# A guarded call that reports the number in force, then runs `code` inside the call.
guarded <- function(threads = NULL, code = NULL) {
  .local_threads(threads)
  force(code)
  .thread_state$budget
}

all_warnings <- function(code) {
  seen <- character(0)
  value <- withCallingHandlers(code, warning = function(w) {
    seen <<- c(seen, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = seen)
}

small_data <- function(n = 30L) {
  withr::local_seed(1)
  tree <- ape::rcoal(n)
  x <- stats::rnorm(n)
  traits <- data.frame(x = x, y = x + stats::rnorm(n, sd = 0.3),
                       b = factor(ifelse(x > 0, "yes", "no")), row.names = tree$tip.label)
  traits$x[1:4] <- NA
  traits$y[5:8] <- NA
  traits$b[9:11] <- NA
  list(traits = traits, tree = tree)
}

skip_if_no_library <- function() {
  now <- .threads_get()
  testthat::skip_if(is.na(now$blas_threads) && is.na(now$omp_threads),
                    "no matrix library or OpenMP here whose threads can be set")
}

# ---- the value ---------------------------------------------------------------

test_that("`threads` must be a single whole number of 1 or more, in every function", {
  fake_threads()
  bad <- list(NA, NA_integer_, 0, -1, 1.5, Inf, NaN, TRUE, "2", c(1, 2), numeric(0), 1e10)
  for (x in bad) {
    expect_error(guarded(x), "`threads` must be a single whole number", info = deparse(x))
  }
  msg <- "`threads` must be a single whole number"
  expect_error(impute(NULL, NULL, threads = 0), msg)
  expect_error(multi_impute(NULL, NULL, threads = 1.5), msg)
  expect_error(multi_impute_trees(NULL, NULL, threads = NA, draws_method = "mc_dropout"), msg)
  expect_error(multi_impute_analysis(NULL, NULL, NULL, threads = Inf), msg)
  expect_error(fit_baseline(NULL, NULL, threads = TRUE), msg)
  expect_error(fit_pigauto(NULL, NULL, threads = "2"), msg)
  expect_error(predict.pigauto_fit(NULL, threads = c(1, 2)), msg)
  expect_error(cross_validate(NULL, NULL, threads = -1), msg)
  expect_error(compare_methods(NULL, NULL, threads = 0), msg)
  expect_error(simulate_benchmark(threads = 0.5), msg)
  expect_error(check_pigauto(NULL, NULL, threads = 0), msg)
  expect_error(check_pigauto(NULL, NULL, workers = 0), "`workers` must be a single whole number")
  withr::local_options(pigauto.threads = 0)
  expect_error(guarded(), "options(pigauto.threads)", fixed = TRUE)
  withr::local_options(pigauto.threads = NULL, pigauto.max_threads = "4")
  expect_error(guarded(1), "options(pigauto.max_threads)", fixed = TRUE)
  expect_null(.thread_state$budget)
})

test_that("the argument comes before the option, and the option before the automatic value", {
  lib <- fake_threads()
  expect_identical(guarded(), 2L)
  withr::local_options(pigauto.threads = 3)
  expect_identical(guarded(), 3L)
  expect_identical(guarded(1), 1L)
  expect_identical(c(lib$omp, lib$blas), c(8L, 8L))
})

test_that("the automatic value never raises a number the user has set", {
  lib <- fake_threads(omp = 1L, blas = 8L)
  expect_identical(guarded(), 1L)
  lib$omp <- 8L
  lib$blas <- 1L
  expect_identical(guarded(), 1L)
  lib$blas <- 8L
  withr::local_options(mc.cores = 1L)
  expect_identical(guarded(), 1L)
  # an explicit number is not lowered by mc.cores, which the future package sets to 1
  expect_identical(all_warnings(guarded(4)), list(value = 4L, warnings = character(0)))
})

test_that("a number above the limit is lowered, with one warning that names the source", {
  fake_threads(allowed = 3L)
  got <- all_warnings(guarded(100, guarded(100, guarded(100))))
  expect_identical(got$value, 3L)
  expect_length(got$warnings, 1L)
  expect_match(got$warnings, "`threads` is 100", fixed = TRUE)
  expect_match(got$warnings, "may use 3 (options(pigauto.max_threads))", fixed = TRUE)
  withr::local_options(pigauto.threads = 7)
  got <- all_warnings(guarded())
  expect_identical(got$value, 3L)
  expect_match(got$warnings, "`options(pigauto.threads)` is 7", fixed = TRUE)
  withr::local_options(pigauto.threads = NULL, pigauto.max_threads = NULL)
  withr::local_envvar(OMP_NUM_THREADS = "1", OMP_THREAD_LIMIT = NA)
  got <- all_warnings(guarded(100))
  expect_identical(got$value, 1L)
  expect_length(got$warnings, 1L)
  expect_match(got$warnings, "may use 1 \\(")
})

test_that("impute() warns once about a number that is too high, also through its own inner calls", {
  fake_threads(allowed = 2L)
  d <- small_data()
  got <- all_warnings(suppressMessages(impute(d$traits, d$tree, threads = 50, verbose = FALSE)))
  expect_length(grep("may use", got$warnings), 1L)
})

test_that("the limit comes from the variables of the session, and pigauto.max_threads replaces it", {
  local_no_limits()
  withr::local_envvar(OMP_NUM_THREADS = NA, OMP_THREAD_LIMIT = NA)
  for (v in c("OMP_NUM_THREADS", "OMP_THREAD_LIMIT")) {
    withr::with_envvar(stats::setNames("1", v), expect_identical(.thread_allowance()$n, 1L, info = v))
  }
  withr::local_options(pigauto.max_threads = 16)
  withr::local_envvar(OMP_NUM_THREADS = "1")
  expect_identical(.thread_allowance(), list(n = 16L, from = "options(pigauto.max_threads)"))
  # the CRAN check limit still holds
  for (value in c("TRUE", "warn")) {
    withr::with_envvar(c("_R_CHECK_LIMIT_CORES_" = value),
                       expect_identical(.thread_allowance(), list(n = 2L, from = "_R_CHECK_LIMIT_CORES_")))
  }
  withr::with_envvar(c("_R_CHECK_LIMIT_CORES_" = "false"), expect_identical(.thread_allowance()$n, 16L))
})

# A new R process with the installed pigauto, for what is settled once per session.
new_process <- function(func, args = list(), env = character()) {
  testthat::skip_on_cran()
  testthat::skip_if_not_installed("callr")
  here <- getNamespaceInfo("pigauto", "path")
  testthat::skip_if_not(file.exists(file.path(here, "Meta", "package.rds")),
                        "needs an installed pigauto for a new R process")
  callr::r(func, c(list(dirname(here)), args), libpath = c(dirname(here), .libPaths()),
           env = c(callr::rcmd_safe_env(), "_R_CHECK_LIMIT_CORES_" = "", env), timeout = 120)
}

test_that("a Slurm job with 1 core per task gets 1 thread", {
  got <- new_process(function(lib) {
    library(pigauto, lib.loc = lib)
    pigauto:::.thread_allowance()$n
  }, env = c(SLURM_CPUS_PER_TASK = "1"))
  expect_identical(got, 1L)
})

test_that("OpenMP and the matrix library get the same number, at most what OpenBLAS is built for", {
  lib <- fake_threads(config = "OpenBLAS 0.3.26 MAX_THREADS=4", allowed = 100L)
  expect_identical(guarded(6), 6L)
  expect_identical(lib$sets[[1L]], c(4L, 4L))
  expect_identical(.blas_most("OpenBLAS 0.3.26 DYNAMIC_ARCH MAX_THREADS=64"), 64L)
  expect_identical(.blas_most(NA_character_), NA_integer_)
  expect_identical(.blas_most("OpenBLAS 0.3.26"), NA_integer_)
})

# ---- putting the numbers back ------------------------------------------------

test_that("the numbers are put back after success, an error and an interrupt", {
  lib <- fake_threads(omp = 7L, blas = 5L)
  back <- function() {
    expect_identical(c(lib$omp, lib$blas), c(7L, 5L))
    expect_null(.thread_state$budget)
  }
  expect_identical(guarded(1), 1L)
  back()
  expect_error(guarded(1, stop("broken")), "broken")
  back()
  interrupt <- structure(list(), class = c("interrupt", "condition"))
  seen <- NULL
  got <- tryCatch(guarded(1, {
    seen <- c(lib$omp, lib$blas)
    signalCondition(interrupt)
  }), interrupt = function(e) "interrupted")
  expect_identical(got, "interrupted")
  expect_identical(seen, c(1L, 1L))
  back()
  # an error deep inside impute()
  testthat::local_mocked_bindings(.fit_baseline_dispatch = function(...) stop("deep error"),
                                  .package = "pigauto")
  d <- small_data()
  lib$sets <- list()
  expect_error(suppressMessages(impute(d$traits, d$tree, threads = 1, verbose = FALSE)), "deep error")
  expect_identical(lib$sets[[1L]], c(1L, 1L))
  back()
})

# ---- nested calls ------------------------------------------------------------

test_that("an inner call inherits the number, may lower it and never raises it", {
  lib <- fake_threads()
  inner <- function(outer, value = NULL) {
    .local_threads(outer)
    inside <- guarded(value)
    list(inside = inside, after = c(.thread_state$budget, lib$omp, lib$blas))
  }
  got <- all_warnings(list(inner(1), inner(1, 2), inner(2, 1), inner(3), inner(2, 500)))
  expect_identical(got$warnings, character(0))
  expect_identical(vapply(got$value, `[[`, 0L, "inside"), c(1L, 1L, 1L, 3L, 2L))
  expect_identical(lapply(got$value, `[[`, "after"),
                   list(c(1L, 1L, 1L), c(1L, 1L, 1L), c(2L, 2L, 2L), c(3L, 3L, 3L), c(2L, 2L, 2L)))
  # the option does not raise it either
  withr::local_options(pigauto.threads = 8)
  expect_identical(inner(1)$inside, 1L)
})

test_that("the routes inside impute() and multi_impute() stay within the number asked for", {
  lib <- fake_threads()
  d <- small_data()
  within_one <- function() {
    sets <- do.call(rbind, lib$sets)
    last <- nrow(sets)
    expect_identical(unname(sets[last, ]), c(8L, 8L))
    expect_true(all(sets[-last, 1L] == 1L | sets[-last, 1L] == 8L))
    expect_identical(unname(sets[1L, ]), c(1L, 1L))
    expect_identical(c(lib$omp, lib$blas), c(8L, 8L))
  }
  seen <- integer(0)
  real <- .fit_baseline_dispatch
  testthat::local_mocked_bindings(.fit_baseline_dispatch = function(...) {
    out <- real(...)
    seen <<- c(seen, .thread_state$budget, lib$omp, lib$blas)
    out
  }, .package = "pigauto")
  suppressWarnings(suppressMessages(impute(d$traits, d$tree, threads = 1, verbose = FALSE)))
  within_one()
  expect_true(length(seen) > 0L && all(seen == 1L))
  lib$sets <- list()
  # (multi_impute() takes no yes/no trait here)
  suppressWarnings(suppressMessages(
    multi_impute(d$traits[c("x", "y")], d$tree, m = 2, threads = 1, verbose = FALSE)))
  within_one()
})

# ---- forked processes --------------------------------------------------------

# Runs `code` in a forked child. A child that hangs is stopped, and only that one.
in_fork <- function(code) {
  job <- parallel::mcparallel(code, silent = TRUE)
  got <- parallel::mccollect(job, wait = FALSE, timeout = 30)
  if (is.null(got)) {
    tools::pskill(job$pid, tools::SIGKILL)
    suppressWarnings(parallel::mccollect(job))
    testthat::fail("the forked process did not finish within 30 seconds")
    return(NULL)
  }
  suppressWarnings(parallel::mccollect(job)) # so that no finished child is left over
  got[[1L]]
}

test_that("a forked process uses 1 thread and says so once", {
  testthat::skip_on_os("windows") # no fork there
  lib <- fake_threads()
  got <- in_fork({
    messages <- character(0)
    value <- withCallingHandlers(
      list(guarded(4, guarded(4)), guarded(), guarded(1)),
      message = function(m) {
        messages <<- c(messages, conditionMessage(m))
        invokeRestart("muffleMessage")
      })
    list(value = unlist(value), messages = messages, first = lib$sets[[1L]])
  })
  expect_identical(got$value, c(1L, 1L, 1L))
  expect_identical(got$messages, "This R process is a fork, where pigauto always uses 1 thread.\n")
  expect_identical(got$first, c(1L, 1L))
})

test_that("a forked process finishes after threaded matrix work in the parent", {
  testthat::skip_on_os("windows")
  skip_if_no_library()
  local_no_limits(2L)
  x <- matrix(stats::runif(250000), 500)
  guarded(2, crossprod(x))
  got <- in_fork({
    .local_threads()
    c(.thread_state$budget, sum(diag(solve(crossprod(x)))) > 0)
  })
  expect_identical(got, c(1L, 1L))
})

# ---- with_imputations() and pool_mi() ----------------------------------------

test_that("with_imputations() and pool_mi() set a number only if the user set the option", {
  lib <- fake_threads()
  d <- data.frame(x = 1:6, y = c(1, 3, 2, 5, 4, 6))
  mi <- structure(list(datasets = list(d, d), mi_workflow = "pigauto_analysis_mi_v1"),
                  class = c("pigauto_analysis_mi", "pigauto_mi"))
  seen <- integer(0)
  fit <- function(data) {
    seen <<- c(seen, lib$omp)
    stats::lm(y ~ x, data)
  }
  coefs <- function(f) {
    seen <<- c(seen, lib$omp)
    stats::coef(f)
  }
  run <- function() {
    seen <<- integer(0)
    fits <- with_imputations(mi, fit, .progress = FALSE)
    suppressWarnings(pool_mi(fits, coef_fun = coefs, vcov_fun = stats::vcov))
    unique(seen)
  }
  expect_identical(run(), 8L)
  expect_length(lib$sets, 0L)
  withr::local_options(pigauto.threads = 3)
  expect_identical(run(), 3L)
  expect_identical(c(lib$omp, lib$blas), c(8L, 8L))
  withr::local_options(pigauto.threads = NULL)
  # inside a guarded call they keep its number
  expect_identical((function() { .local_threads(1); run() })(), 1L)
})

# ---- check_pigauto() ---------------------------------------------------------

test_that("check_pigauto() reports the threads and what each worker would use", {
  lib <- fake_threads(allowed = 100L)
  d <- small_data()
  got <- check_pigauto(d$traits, d$tree)
  expect_named(got$compute, c("allowed", "allowed_from", "asked", "total", "workers",
                              "threads_per_worker", "blas", "blas_threads", "blas_max",
                              "openmp_threads", "torch_threads", "controlled", "tested"))
  expect_identical(got$compute[c("allowed", "asked", "total", "workers", "threads_per_worker",
                                 "blas_threads", "blas_max", "openmp_threads", "torch_threads")],
                   list(allowed = 100L, asked = NA_integer_, total = 2L, workers = 1L,
                        threads_per_worker = 2L, blas_threads = 2L, blas_max = 64L,
                        openmp_threads = 2L, torch_threads = NA_integer_))
  expect_true(got$compute$controlled)
  expect_identical(got$compute$tested, Sys.info()[["sysname"]] == "Linux")
  expect_identical(c(lib$omp, lib$blas), c(8L, 8L))

  got <- check_pigauto(d$traits, d$tree, threads = 100, workers = 20)
  expect_identical(c(got$compute$total, got$compute$threads_per_worker), c(100L, 5L))
  out <- capture.output(print(got))
  expect_match(out, "Threads: 5 in each of 20 workers (this R process may use 100: options(pigauto.max_threads))",
               fixed = TRUE, all = FALSE)
  expect_match(out, "In each worker use: threads = 5", fixed = TRUE, all = FALSE)

  # without a number, several workers share what is allowed, each at most the automatic value
  got <- check_pigauto(d$traits, d$tree, workers = 4)
  expect_identical(c(got$compute$total, got$compute$threads_per_worker), c(100L, 2L))

  got <- check_pigauto(d$traits, d$tree, threads = 80)
  expect_match(capture.output(print(got)), "This OpenBLAS uses at most 64.", fixed = TRUE, all = FALSE)
})

test_that("check_pigauto() warns about a lowered number and about too many workers", {
  fake_threads(allowed = 4L)
  d <- small_data()
  got <- all_warnings(check_pigauto(d$traits, d$tree, threads = 100, workers = 6))
  expect_identical(got$warnings, character(0)) # listed in the report instead
  check <- got$value
  expect_identical(c(check$compute$total, check$compute$threads_per_worker), c(4L, 1L))
  expect_identical(check$status, "ready_with_warnings")
  msg <- check$messages[check$messages$field %in% c("threads", "workers"), ]
  expect_identical(msg$code, c("threads_lowered", "more_workers_than_threads"))
  expect_identical(msg$severity, c("warning", "warning"))
  expect_match(msg$text[1L], "may use 4 (options(pigauto.max_threads))", fixed = TRUE)
  expect_match(msg$text[2L], "6 workers with 1 thread each use more than the 4 threads")
  expect_match(capture.output(print(check)), "pigauto uses 4", fixed = TRUE, all = FALSE)
})

test_that("with no library whose threads can be set, pigauto runs and says so", {
  d <- small_data()
  run <- function() {
    suppressWarnings(suppressMessages(
      impute(d$traits, d$tree, threads = 1, seed = 1, verbose = FALSE)))$completed
  }
  local_no_limits(8L)
  usual <- run()
  testthat::local_mocked_bindings(
    .threads_get = function() list(blas = NA_character_, blas_threads = NA_integer_,
                                   omp_threads = NA_integer_, config = NA_character_),
    .threads_set = function(omp, blas) invisible(NULL),
    .torch_loaded = function() FALSE, .package = "pigauto")
  expect_equal(run(), usual, tolerance = 1e-6)
  expect_identical(guarded(), 2L)
  got <- check_pigauto(d$traits, d$tree)
  expect_false(got$compute$controlled)
  expect_false(got$compute$tested)
  expect_match(capture.output(print(got)), "cannot be controlled here", fixed = TRUE, all = FALSE)
  testthat::local_mocked_bindings(
    .threads_get = function() list(blas = "MKL", blas_threads = 8L, omp_threads = NA_integer_,
                                   config = NA_character_), .package = "pigauto")
  got <- check_pigauto(d$traits, d$tree)
  expect_false(got$compute$tested)
  expect_match(capture.output(print(got)), "MKL. The limit has not been tested", fixed = TRUE, all = FALSE)
})

# ---- the real libraries ------------------------------------------------------

test_that("the real numbers are set for the call and put back", {
  skip_if_no_library()
  local_no_limits(2L)
  before <- .threads_get()
  inside <- (function() { .local_threads(1); .threads_get() })()
  # NA: not there. Apple's library says only "1" or missing.
  if (!is.na(before$omp_threads)) expect_identical(inside$omp_threads, 1L)
  if (!is.na(inside$blas_threads)) expect_identical(inside$blas_threads, 1L)
  expect_identical(.threads_get(), before)
  expect_error(guarded(1, stop("broken")), "broken")
  expect_identical(.threads_get(), before)
})

test_that("with threads = 1 a matrix product uses one processor", {
  testthat::skip_on_cran() # a time measurement
  testthat::skip_if_not(Sys.info()[["sysname"]] == "Linux", "only measured on Linux")
  skip_if_no_library()
  local_no_limits(8L)
  x <- matrix(stats::runif(1e6), 1000)
  time <- (function() {
    .local_threads(1)
    system.time(for (i in 1:12) crossprod(x))
  })()
  testthat::skip_if(time[["elapsed"]] < 0.05, "too fast to measure")
  expect_lt((time[["user.self"]] + time[["sys.self"]]) / time[["elapsed"]], 1.3)
})

test_that("without the network, 1 and 2 threads give the same results", {
  local_no_limits(2L)
  d <- small_data(60L)
  run <- function(threads, f, traits = d$traits, ...) {
    suppressWarnings(suppressMessages(
      f(traits, d$tree, threads = threads, seed = 1, verbose = FALSE, ...)))
  }
  one <- run(1, impute)
  two <- run(2, impute)
  expect_equal(two$completed, one$completed, tolerance = 1e-6)
  expect_equal(two$prediction$se, one$prediction$se, tolerance = 1e-6)
  xy <- d$traits[c("x", "y")]
  expect_equal(run(2, multi_impute, xy, m = 3)$datasets, run(1, multi_impute, xy, m = 3)$datasets,
               tolerance = 1e-6)
})

test_that("with the network, the same seed and number of threads give the same results again", {
  testthat::skip_on_cran()
  skip_if_no_libtorch()
  local_no_limits(2L)
  d <- small_data()
  run <- function() {
    suppressWarnings(suppressMessages(
      impute(d$traits, d$tree, gnn = TRUE, epochs = 20L, threads = 2, seed = 1,
             verbose = FALSE)))$completed
  }
  expect_identical(run(), run())
})

# ---- torch -------------------------------------------------------------------

test_that("the guard never loads torch", {
  d <- small_data()
  got <- new_process(function(lib, d) {
    library(pigauto, lib.loc = lib)
    options(pigauto.threads = 1)
    fit <- suppressWarnings(suppressMessages(impute(d$traits, d$tree, verbose = FALSE)))
    check_pigauto(d$traits, d$tree, threads = 1)
    c(impute = !is.null(fit$completed), torch = isNamespaceLoaded("torch"))
  }, list(d))
  expect_identical(got, c(impute = TRUE, torch = FALSE))
})

test_that("torch gets the number of the call, also when an inner call lowers it", {
  testthat::skip_on_cran()
  skip_if_no_libtorch()
  testthat::skip_if(.torch_once(), "torch takes a number only once here")
  local_no_limits(8L)
  before <- torch::torch_get_num_threads()
  withr::defer(torch::torch_set_num_threads(before))
  torch::torch_set_num_threads(4L)
  get <- function() torch::torch_get_num_threads()
  seen <- (function() {
    .local_threads(2)
    start <- get()
    inner <- (function() { .local_threads(1); get() })()
    c(start, inner, get())
  })()
  expect_equal(seen, c(2, 1, 2))
  expect_equal(get(), 4)
  expect_error((function() { .local_threads(1); stop("broken") })(), "broken")
  expect_equal(get(), 4)
})

test_that("torch first used during the call is limited and put back", {
  testthat::skip_on_cran()
  skip_if_no_libtorch()
  testthat::skip_if(.torch_once(), "torch takes a number only once here")
  local_no_limits(8L)
  before <- torch::torch_get_num_threads()
  withr::defer(torch::torch_set_num_threads(before))
  # as if torch were not loaded when the call starts, and came with 4 threads of its own
  # (set after the guard: on Windows torch can share its number with OpenMP, which the guard sets)
  torch::torch_set_num_threads(3L)
  shared <- identical(as.integer(.threads_get()$omp_threads), 3L)
  torch::torch_set_num_threads(2L)
  shared <- shared && identical(as.integer(.threads_get()$omp_threads), 2L)
  loaded <- FALSE
  testthat::local_mocked_bindings(.torch_loaded = function() loaded, .package = "pigauto")
  seen <- (function() {
    .local_threads(1)
    loaded <<- TRUE
    torch::torch_set_num_threads(4L)
    .limit_torch()
    torch::torch_get_num_threads()
  })()
  expect_equal(seen, 1)
  # one shared number goes back to what it was before the call, not to the 4 set during it
  expect_equal(torch::torch_get_num_threads(), if (shared) 2 else 4)
  expect_null(.thread_state$torch)
})

test_that("the network trains with the threads of the call: at most 2 by default, 1 on request, and put back", {
  testthat::skip_on_cran()
  skip_if_no_libtorch()
  testthat::skip_if(.torch_once(), "torch takes a number only once here")
  local_no_limits(8L)
  before <- torch::torch_get_num_threads()
  withr::defer(torch::torch_set_num_threads(before))
  torch::torch_set_num_threads(4L)
  testthat::skip_if(.resolve_threads()$n < 2L, "this session is limited to 1 thread")
  d <- small_data()
  seen <- integer(0); train <- .train_column_nets
  testthat::local_mocked_bindings(.train_column_nets = function(...) {
    seen <<- c(seen, torch::torch_get_num_threads())
    train(...)
  }, .package = "pigauto")
  run <- function(threads = NULL) suppressWarnings(suppressMessages(
    impute(d$traits, d$tree, gnn = TRUE, epochs = 20L, threads = threads, seed = 1, verbose = FALSE)))
  run()
  expect_equal(unique(seen), 2)
  expect_equal(torch::torch_get_num_threads(), 4)
  seen <- integer(0); run(1L)
  expect_equal(unique(seen), 1)
  expect_equal(torch::torch_get_num_threads(), 4)
  # also after an error during training
  testthat::local_mocked_bindings(.train_column_nets = function(...) stop("broken"), .package = "pigauto")
  expect_error(run(), "broken")
  expect_equal(torch::torch_get_num_threads(), 4)
})

# ---- the opt-in: 1 thread, and 2 inside the compiled training loop ------------

test_that("the training opt-in needs 2 threads the call may use, and is otherwise left out", {
  inside <- function(threads = NULL) {
    .local_threads(threads)
    .local_train_threads()
    c(budget = .thread_state$budget, train = .thread_state$train %||% 0L)
  }
  lib <- fake_threads()
  testthat::local_mocked_bindings(.torch_once = function() FALSE, .package = "pigauto")
  expect_equal(inside(), c(budget = 2L, train = 0L))                    # not asked for
  withr::local_options(pigauto.train_threads = 2, pigauto.device = "cpu")
  expect_equal(inside(), c(budget = 1L, train = 2L))
  expect_equal(inside(8), c(budget = 1L, train = 2L))                   # never more than 2
  expect_equal(inside(1), c(budget = 1L, train = 0L))                   # a request for 1 stands
  expect_null(.thread_state$train)
  expect_equal(c(lib$omp, lib$blas), c(8L, 8L))
  expect_error((function() { .local_threads(); .local_train_threads(); stop("broken") })(), "broken")
  expect_null(.thread_state$train)
  for (limit in list(list(pigauto.max_threads = 1), list(mc.cores = 1))) {
    withr::with_options(limit, expect_equal(inside(), c(budget = 1L, train = 0L)))
  }
  lib$blas <- 1L                                                        # the session is set to 1
  expect_equal(inside(), c(budget = 1L, train = 0L))
  lib$blas <- 8L
  testthat::local_mocked_bindings(.torch_once = function() TRUE, .package = "pigauto")
  expect_equal(inside(), c(budget = 2L, train = 0L))                    # a Mac
  testthat::local_mocked_bindings(.torch_once = function() FALSE, .package = "pigauto")
  testthat::local_mocked_bindings(.uses_gpu = function() TRUE, .package = "pigauto")
  expect_equal(inside(), c(budget = 2L, train = 0L))                    # a graphics card
  testthat::local_mocked_bindings(.uses_gpu = function() FALSE, .package = "pigauto")
  testthat::local_mocked_bindings(isForkedChild = function() TRUE, .package = "parallelly")
  expect_equal(inside(), c(budget = 1L, train = 0L))
})

test_that("with the opt-in, a first call that loads torch puts torch's own number back", {
  testthat::skip_on_cran()
  skip_if_no_libtorch()
  testthat::skip_if(.torch_once(), "torch takes a number only once here")
  d <- small_data()
  own <- new_process(function(lib) torch::torch_get_num_threads(), list())
  for (device in c("auto", "cpu")) {
    got <- new_process(function(lib, d, device) {
      library(pigauto, lib.loc = lib)
      options(pigauto.train_threads = 2, pigauto.device = device)
      loaded <- isNamespaceLoaded("torch")
      suppressWarnings(suppressMessages(impute(d$traits, d$tree, gnn = TRUE, epochs = 20L, seed = 1, verbose = FALSE)))
      c(loaded = loaded, after = torch::torch_get_num_threads())
    }, list(d, device))
    expect_equal(got, c(loaded = 0, after = own), info = device)
  }
})

test_that("with the opt-in, impute() has 1 torch thread in every stage and 2 inside the compiled loop", {
  testthat::skip_on_cran()
  skip_if_no_libtorch()
  testthat::skip_if(.torch_once(), "torch takes a number only once here")
  local_no_limits(8L)
  withr::local_options(pigauto.train_threads = 2, pigauto.device = "cpu")
  before <- torch::torch_get_num_threads()
  withr::defer(torch::torch_set_num_threads(before))
  torch::torch_set_num_threads(4L)
  testthat::skip_if(.resolve_threads()$n < 2L, "this session is limited to 1 thread")
  d <- small_data()
  seen <- list()
  note <- function(stage) {
    now <- .threads_get()
    seen[[stage]] <<- unique(c(seen[[stage]], torch::torch_get_num_threads()))
    seen$matrix <<- unique(stats::na.omit(c(seen$matrix, now$blas_threads)))
  }
  fit <- fit_pigauto; base <- .fit_baseline_dispatch; setup <- .column_loss_plan; gates <- calibrate_gates
  after <- predict.pigauto_fit; code <- .fast_network(); in_r <- .train_column_nets_r
  loop <- function(...) { note("loop"); code$train(...) }
  testthat::local_mocked_bindings(
    fit_pigauto = function(...) { note("fit"); fit(...) },
    .fit_baseline_dispatch = function(...) { note("baseline"); base(...) },
    .column_loss_plan = function(...) { note("setup"); setup(...) },
    .fast_network = function() list(train = loop),
    calibrate_gates = function(...) { note("calibration"); gates(...) },
    predict.pigauto_fit = function(...) { note("predict"); after(...) },
    .package = "pigauto")
  run <- function(threads = NULL) suppressWarnings(suppressMessages(
    impute(d$traits, d$tree, gnn = TRUE, epochs = 20L, threads = threads, seed = 1, verbose = FALSE)))
  stages <- c("fit", "baseline", "setup", "loop", "calibration", "predict")
  run()
  expect_equal(unlist(seen[stages]), c(fit = 1, baseline = 1, setup = 1, loop = 2, calibration = 1, predict = 1))
  expect_true(all(seen$matrix == 1))
  expect_equal(torch::torch_get_num_threads(), 4)
  expect_null(.thread_state$train)
  seen <- list(); run(1L)
  expect_equal(unlist(seen[stages]), c(fit = 1, baseline = 1, setup = 1, loop = 1, calibration = 1, predict = 1))
  expect_equal(torch::torch_get_num_threads(), 4)
  # an impute() call made from inside another guarded call is left as it was
  seen <- list()
  (function() { .local_threads(); run() })()
  expect_equal(unlist(seen[stages]), c(fit = 2, baseline = 2, setup = 2, loop = 2, calibration = 2, predict = 2))
  expect_null(.thread_state$train)
  expect_equal(torch::torch_get_num_threads(), 4)
  # the compiled loop fails: the number is back before the loop in R, and after the error of that one
  seen <- list()
  testthat::local_mocked_bindings(
    .fast_network = function() list(train = function(...) { note("loop"); stop("no compiled loop") }),
    .train_column_nets_r = function(...) { note("in R"); stop("broken") }, .package = "pigauto")
  expect_error(run(), "broken")
  expect_equal(unlist(seen[c("loop", "in R")]), c(loop = 2, "in R" = 1))
  expect_equal(torch::torch_get_num_threads(), 4)
  expect_null(.thread_state$train)
  expect_null(.thread_state$budget)
})

# ---- every exported function -------------------------------------------------

test_that("every exported function is either guarded or listed as not needing it", {
  with_argument <- c("impute", "multi_impute", "multi_impute_trees", "multi_impute_analysis",
                     "fit_baseline", "fit_pigauto", "predict.pigauto_fit", "cross_validate",
                     "compare_methods", "compare_network", "simulate_benchmark", "check_pigauto")
  guard_only <- c("build_phylo_graph", "suggest_next_observation", "evaluate", "summary.pigauto_fit",
                  "pigauto_report", "trait_signal", "far_from_relatives", "load_pigauto",
                  "save_pigauto", "with_imputations", "pool_mi")
  # no large matrix work: reading, preparing, scoring, plotting, printing
  unguarded <- c(
    "calibration_df", "completed_data", "confusion_matrix", "evaluate_imputation",
    "get_imputed_datasets", "make_missing_splits", "mask_missing", "plot_comparison",
    "plot_history_gg", "plot_missingness", "plot_uncertainty", "preprocess_traits",
    "pull_gbif_centroids", "pull_worldclim_per_species", "read_traits", "read_tree",
    "simulate_non_bm")
  exported <- getNamespaceExports("pigauto")
  exported <- exported[!startsWith(exported, ".__")]
  expect_identical(setdiff(exported, c(with_argument, guard_only, unguarded)), character(0))
  expect_identical(setdiff(unguarded, exported), character(0))
  has_guard <- function(name) {
    any(grepl(".local_threads(", deparse(body(get(name, asNamespace("pigauto")))), fixed = TRUE))
  }
  for (name in guard_only) expect_true(has_guard(name), info = name)
  for (name in setdiff(with_argument, "check_pigauto")) {
    f <- get(name, asNamespace("pigauto"))
    expect_true(has_guard(name) && "threads" %in% names(formals(f)), info = name)
  }
  expect_true(has_guard("check_pigauto"))
})

test_that("a guarded call leaves the absence of a random seed as it was", {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv())
  withr::defer(if (had) assign(".Random.seed", old, envir = globalenv()) else
    suppressWarnings(rm(".Random.seed", envir = globalenv())))
  if (had) rm(".Random.seed", envir = globalenv())
  f <- function() { .local_threads(1); if (.torch_loaded()) .limit_torch(); 1 }
  f()
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  if (requireNamespace("torch", quietly = TRUE) && torch::torch_is_installed()) {
    f()
    expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
  }
})

test_that("in a forked R process check_pigauto() reports 1 thread and says so once", {
  skip_on_os("windows")
  tree <- ape::rtree(12)
  d <- data.frame(x = c(NA, rnorm(11)), row.names = tree$tip.label)
  child <- function(...) {
    said <- character()
    chk <- withCallingHandlers(check_pigauto(d, tree, ...), message = function(m) {
      said <<- c(said, conditionMessage(m)); invokeRestart("muffleMessage")
    })
    list(each = chk$compute$threads_per_worker, said = said, codes = chk$messages$code)
  }
  got <- parallel::mccollect(list(parallel::mcparallel(child()), parallel::mcparallel(child(threads = 4))))
  expect_identical(got[[1]]$each, 1L)
  expect_length(got[[1]]$said, 0L)
  expect_false("threads_lowered" %in% got[[1]]$codes)
  expect_identical(got[[2]]$each, 1L)
  expect_true("threads_lowered" %in% got[[2]]$codes)
})

test_that("a call written inside the first argument keeps its own number", {
  local_mocked_bindings(.thread_allowance = function() list(n = 8L, from = "a test"))
  seen <- NULL
  inner <- function() { .local_threads(4); seen <<- .thread_state$budget; stop("inner done") }
  guarded <- list(save_pigauto = save_pigauto, evaluate = evaluate, pigauto_report = pigauto_report,
                  far_from_relatives = far_from_relatives, trait_signal = trait_signal,
                  suggest_next_observation = suggest_next_observation, build_phylo_graph = build_phylo_graph,
                  impute = impute, multi_impute = multi_impute, multi_impute_trees = multi_impute_trees,
                  fit_baseline = fit_baseline, fit_pigauto = fit_pigauto, cross_validate = cross_validate,
                  check_pigauto = check_pigauto)
  for (f in names(guarded)) {
    seen <- NULL
    expect_error(guarded[[f]](inner()), "inner done", info = f)
    expect_identical(seen, 4L, info = f)
  }
  withr::local_options(pigauto.threads = 2)
  for (f in list(with_imputations, pool_mi)) {
    seen <- NULL
    expect_error(f(inner()), "inner done")
    expect_identical(seen, 4L)
  }
})

test_that("options(pigauto.max_threads) cannot go above OMP_THREAD_LIMIT", {
  withr::local_envvar(OMP_THREAD_LIMIT = "2", `_R_CHECK_LIMIT_CORES_` = "")
  withr::local_options(pigauto.max_threads = 6)
  w <- expect_warning(got <- .resolve_threads(6), "OMP_THREAD_LIMIT")
  expect_identical(got$n, 2L)
  expect_no_match(conditionMessage(w), "max_threads")
})

test_that("torch is limited where it is first used", {
  skip_if_not_installed("torch")
  skip_if_not(torch::torch_is_installed())
  old <- .torch_get(); withr::defer(.torch_set(old))
  # (as if torch had been loaded only now: its number is not yet limited)
  after <- function(use) { .local_threads(1); .torch_set(3); use(); .torch_get() }
  if (!.torch_once()) {
    expect_identical(as.integer(after(function() NULL)), 3L)
    expect_identical(as.integer(after(get_device)), 1L)
    expect_identical(as.integer(after(.check_pigauto_runtime)), 1L)
  }

  calls <- 0L
  local_mocked_bindings(.limit_torch = function() calls <<- calls + 1L)
  fit <- structure(list(model_state = list(w = torch::torch_ones(2))), class = "pigauto_fit")
  path <- withr::local_tempfile(fileext = ".rds")
  suppressMessages(save_pigauto(fit, path))
  expect_identical(calls, 1L)
  loaded <- load_pigauto(path)
  expect_identical(calls, 2L)
})

test_that("OpenBLAS built without OpenMP is reported as not tested, with its largest number", {
  lib <- fake_threads(config = "OpenBLAS 0.3.26 MAX_THREADS=64", allowed = 100L)
  expect_false(.thread_report()$tested)
  d <- small_data()
  out <- capture.output(print(check_pigauto(d$traits, d$tree, threads = 80)))
  expect_match(out, "The limit has not been tested", fixed = TRUE, all = FALSE)
  expect_match(out, "This OpenBLAS uses at most 64.", fixed = TRUE, all = FALSE)
})

test_that("where torch takes a number only once, as on a Mac, its number is left alone", {
  testthat::skip_on_cran()
  skip_if_no_libtorch()
  local_no_limits(8L)
  # Counted, not read from torch: on Windows torch shares its OpenMP library with the limit
  # for the matrix library, so its number can change without this call.
  calls <- 0L
  testthat::local_mocked_bindings(torch_set_num_threads = function(num_threads) calls <<- calls + 1L, .package = "torch")
  limit <- function() { .local_threads(1); .limit_torch() }
  testthat::local_mocked_bindings(.torch_once = function() TRUE)
  limit()
  expect_identical(calls, 0L)
  testthat::local_mocked_bindings(.torch_once = function() FALSE)
  limit()
  expect_gt(calls, 0L)
})
