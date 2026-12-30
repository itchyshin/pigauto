# multi_impute_trees() with `threads` above 1 fits several trees side by side in forked R processes.

# 120 species with numbers, a yes/no trait and classes, so that multi_impute() takes its short chains.
par_data <- function(n = 120L, n_trees = 5L) {
  withr::local_seed(2)
  tree <- ape::rcoal(n)
  trees <- c(list(tree), lapply(seq_len(n_trees - 1L), function(i) {
    other <- tree
    other$edge.length <- tree$edge.length * stats::runif(length(tree$edge.length), 0.8, 1.2)
    ape::chronos(other, quiet = TRUE) |> structure(class = "phylo")
  }))
  x <- stats::rnorm(n)
  traits <- data.frame(x = x, y = x + stats::rnorm(n, sd = 0.3),
                       b = factor(ifelse(x + stats::rnorm(n) > 0, "yes", "no")),
                       k = factor(sample(c("a", "b", "c"), n, TRUE)), row.names = tree$tip.label)
  for (j in seq_along(traits)) traits[[j]][sample(n, 12L)] <- NA
  list(traits = traits, trees = trees)
}

# Forking is allowed whatever the test run has loaded, and no option of this machine decides.
local_forking <- function(env = parent.frame()) {
  testthat::skip_on_cran()                       # (more than two cores)
  testthat::skip_on_os("windows")
  testthat::skip_if(identical(.threads_get()$blas, "Accelerate"), "pigauto does not fork with Apple's matrix library")
  testthat::skip_if_not(parallelly::supportsMulticore(), "no forking here")
  testthat::local_mocked_bindings(.torch_started = function() FALSE, .torch_loaded = function() FALSE,
                                  .package = "pigauto", .env = env)
  withr::local_options(list(pigauto.max_threads = 4L, pigauto.threads = NULL, mc.cores = NULL), .local_envir = env)
  withr::local_envvar(c("_R_CHECK_LIMIT_CORES_" = ""), .local_envir = env)
}

# Runs the call and keeps what it says (without the progress steps).
heard <- function(code) {
  said <- character(0)
  keep <- function(kind, cnd, restart) {
    if (!inherits(cnd, "pigauto_step")) said <<- c(said, paste0(kind, ": ", conditionMessage(cnd)))
    invokeRestart(restart)
  }
  value <- withCallingHandlers(code, message = function(m) keep("message", m, "muffleMessage"),
                               warning = function(w) keep("warning", w, "muffleWarning"))
  list(value = value, said = said)
}

# The results without the clock times of the fits.
timeless <- function(mi) {
  mi$posterior$by_tree <- lapply(mi$posterior$by_tree, function(p) p[names(p) != "wall_s"])
  mi
}

# Stands in for multi_impute(): `before` runs first, told which tree (from 1) this is, with seed = 10.
local_spy <- function(before, env = parent.frame()) {
  real <- multi_impute
  testthat::local_mocked_bindings(multi_impute = function(...) {
    before(list(...)$seed - 9L)
    real(...)
  }, .package = "pigauto", .env = env)
}

run <- function(d, threads = NULL, seed = 10L, ...) {
  multi_impute_trees(d$traits, d$trees, m_per_tree = 2L, seed = seed, verbose = FALSE, threads = threads, ...)
}

test_that("the results are identical for every number of threads", {
  local_forking()
  d <- par_data()
  one <- heard(run(d, 1))
  for (k in c(2, 4)) {
    many <- heard(run(d, k))
    expect_identical(timeless(many$value), timeless(one$value), info = paste(k, "threads"))
    expect_identical(many$said, one$said, info = paste(k, "threads"))
  }
  expect_identical(anyDuplicated(one$said), 0L)
})

test_that("no more processes run at once than threads or trees, and none without `threads`", {
  local_forking()
  d <- par_data(n = 40L, n_trees = 5L)
  dir <- withr::local_tempdir()
  local_spy(function(t) {
    now <- file.path(dir, paste0("running-", Sys.getpid()))
    file.create(now)
    Sys.sleep(0.5)
    cat(Sys.getpid(), length(list.files(dir, "^running-")), "\n", file = file.path(dir, paste0("seen-", t)))
    unlink(now)
  })
  seen <- function(...) {
    unlink(list.files(dir, full.names = TRUE))
    suppressMessages(run(d, ...))
    utils::read.table(text = unlist(lapply(list.files(dir, "^seen-", full.names = TRUE), readLines)),
                      col.names = c("pid", "at_once"))
  }
  two <- seen(threads = 2)
  expect_false(Sys.getpid() %in% two$pid)
  expect_identical(max(two$at_once), 2L)
  expect_lte(max(seen(threads = 4)$at_once), 4L)
  d$trees <- d$trees[1:3]
  expect_lte(max(seen(threads = 4)$at_once), 3L)
  for (threads in list(NULL, 1)) expect_true(all(seen(threads = threads)$pid == Sys.getpid()))
  withr::local_options(pigauto.threads = 2)
  expect_false(Sys.getpid() %in% seen()$pid)
})

test_that("trees run one after the other when torch has been started or forking is not supported", {
  local_forking()
  d <- par_data(n = 40L, n_trees = 2L)
  dir <- withr::local_tempdir()
  local_spy(function(t) file.create(file.path(dir, Sys.getpid())))
  local_mocked_bindings(.torch_started = function() TRUE)
  suppressMessages(run(d, 2))
  expect_identical(list.files(dir), as.character(Sys.getpid()))
  local_mocked_bindings(.torch_started = function() FALSE)
  withr::local_options(parallelly.fork.enable = FALSE)
  suppressMessages(run(d, 2))
  expect_identical(list.files(dir), as.character(Sys.getpid()))
})

test_that("a tree without the species with gaps is handled as with 1 thread", {
  local_forking()
  d <- par_data(n = 40L, n_trees = 3L)
  gaps <- rownames(d$traits)[!stats::complete.cases(d$traits)]
  d$trees[[2L]] <- ape::drop.tip(d$trees[[2L]], gaps)
  one <- heard(run(d, 1))
  two <- heard(run(d, 2))
  expect_true(any(grepl("The species with gaps are not in tree 2", one$said)))
  expect_identical(timeless(two$value), timeless(one$value))
  expect_identical(two$said, one$said)
})

# Is one of these processes still running? Waits up to 30 s: on a busy computer a stopped process takes a while to go.
# (One that has ended, but that the system still lists, state Z, uses nothing.)
still_there <- function(pids) {
  running <- function(pid) {
    if (!tools::pskill(pid, 0L)) return(FALSE)
    state <- tryCatch(suppressWarnings(system2("ps", c("-o", "stat=", "-p", pid), stdout = TRUE, stderr = FALSE)), error = function(e) "?")
    length(state) > 0L && !startsWith(trimws(state[1L]), "Z")
  }
  for (i in 1:60) {
    pids <- Filter(running, pids)
    if (!length(pids)) return(FALSE)
    Sys.sleep(0.5)
  }
  TRUE
}

test_that("an error in one tree stops the call with the same message, and no process is left", {
  local_forking()
  d <- par_data(n = 40L, n_trees = 4L)
  dir <- withr::local_tempdir()
  local_spy(function(t) {
    file.create(file.path(dir, Sys.getpid()))
    if (t == 2L) stop("tree two is broken")
    if (t > 2L) Sys.sleep(60)
  })
  for (threads in c(1, 4)) {
    began <- proc.time()[[3L]]
    expect_error(suppressMessages(run(d, threads)), "^tree two is broken$", info = paste(threads, "threads"))
    expect_lt(proc.time()[[3L]] - began, 30)
  }
  left <- setdiff(as.integer(list.files(dir)), Sys.getpid())
  expect_gt(length(left), 0L)
  expect_false(still_there(left))
})

test_that("stopping the call while the trees run stops their processes", {
  local_forking()
  d <- par_data(n = 40L, n_trees = 3L)
  dir <- withr::local_tempdir()
  local_spy(function(t) {
    file.create(file.path(dir, Sys.getpid()))
    Sys.sleep(60)
  })
  # (the call waits for its processes in .still_running(): stop it there)
  local_mocked_bindings(.still_running = function(...) if (length(list.files(dir)) == 2L) rlang::interrupt())
  got <- tryCatch(suppressMessages(run(d, 2)), interrupt = function(e) "stopped")
  expect_identical(got, "stopped")
  expect_false(still_there(as.integer(list.files(dir))))
})

test_that("a process that dies is reported", {
  local_forking()
  d <- par_data(n = 40L, n_trees = 3L)
  here <- Sys.getpid()
  local_spy(function(t) if (t == 2L && Sys.getpid() != here) tools::pskill(Sys.getpid(), tools::SIGKILL))
  expect_error(suppressMessages(run(d, 2)), "tree 2 ended without a result")
})

test_that("with seed = NULL the trees' seeds come from the current stream", {
  local_forking()
  d <- par_data(n = 40L, n_trees = 3L)
  from <- function(threads) {
    withr::local_seed(5)
    suppressMessages(run(d, threads, seed = NULL))$datasets
  }
  two <- from(2)
  expect_identical(from(3), two)
  expect_false(identical(two[[1L]], two[[3L]]))
})

test_that("trees run side by side after the session has used several matrix threads", {
  testthat::skip_on_cran()
  testthat::skip_on_os("windows")
  testthat::skip_if(identical(.threads_get()$blas, "Accelerate"), "pigauto does not fork with Apple's matrix library")
  testthat::skip_if_not(parallelly::supportsMulticore(), "no forking here")
  local_mocked_bindings(.torch_started = function() FALSE, .torch_loaded = function() FALSE)
  withr::local_options(list(pigauto.max_threads = 8L, pigauto.threads = NULL, mc.cores = NULL))
  now <- .threads_get()
  withr::defer(.threads_set(now$omp_threads, now$blas_threads))
  .threads_set(8L, 8L)
  big <- matrix(stats::rnorm(1e6), 1000L)
  invisible(crossprod(big))                        # the thread pool of the matrix library now runs
  d <- par_data(n = 120L, n_trees = 3L)
  invisible(suppressMessages(multi_impute(d$traits, d$trees[[1L]], m = 4, seed = 1, threads = 8, verbose = FALSE)))
  setTimeLimit(elapsed = 300, transient = TRUE)    # a hang fails the test instead of the run
  withr::defer(setTimeLimit())
  out <- suppressMessages(run(d, 4))
  expect_identical(out$m, 6L)
  expect_identical(out$datasets, suppressMessages(run(d, 1))$datasets)
})
