# How many threads the matrix libraries may use during a call. ---------------------------
#
# R's matrix library (often OpenBLAS), OpenMP and torch each start their own threads, by
# default one per processor core. Exported functions that do heavy work start with
# `.local_threads(threads)`: it sets all three for the length of that call and puts the old
# numbers back when the call ends, also after an error. pigauto's own compiled draws
# (src/row_fast.cpp) start at most this many threads too.
#
# Exported functions force their first argument before the guard, so that a call written inside it,
# as in save_pigauto(impute(..., threads = 4)), keeps its own number.
#
# The outer call owns the number. A call inside it inherits it, may lower it and never raises it.

.thread_state <- new.env(parent = emptyenv())
.thread_state$budget <- NULL   # the number in force, NULL outside a guarded call
.thread_state$torch <- NULL    # torch's own number, if torch was loaded during the call
.thread_state$train <- NULL    # torch's number inside the compiled training loop, when impute() opted in

.threads_get <- function() threads_get_cpp()
.threads_set <- function(omp, blas) invisible(threads_set_cpp(as.integer(omp), as.integer(blas)))

.torch_loaded <- function() isNamespaceLoaded("torch") && isTRUE(torch::torch_is_installed())

# (torch makes a random seed when it is first asked for anything; the user's seed is left as it was)
.torch_get <- function() withr::with_preserve_seed(torch::torch_get_num_threads())
.torch_set <- function(n) {
  if (!.torch_once()) withr::with_preserve_seed(torch::torch_set_num_threads(n))
  invisible(NULL)
}
# On a Mac torch takes a number only once in a session: it could not be put back, so it is left alone.
.torch_once <- function() Sys.info()[["sysname"]] == "Darwin"

.check_threads <- function(x, name = "threads") {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < 1 || x != round(x) || x > .Machine$integer.max) {
    stop("`", name, "` must be a single whole number of 1 or more.", call. = FALSE)
  }
  as.integer(x)
}

# The most threads this R process may use, with the name of what sets the limit.
.thread_allowance <- function() {
  own <- getOption("pigauto.max_threads")
  if (!is.null(own)) {
    n <- .check_threads(own, "options(pigauto.max_threads)"); from <- "options(pigauto.max_threads)"
  } else {
    # (without "mc.cores": a worker of the future package has 1 there, whatever it may use)
    ways <- c("system", "/proc/self/status", "cgroups.cpuset", "cgroups.cpuquota", "cgroups2.cpuset.cpus",
              "cgroups2.cpuset.cpus.effective", "cgroups2.cpu.max", "nproc", "BiocParallel",
              "_R_CHECK_LIMIT_CORES_", "Bioconductor", "LSF", "PJM", "PBS", "SGE", "Slurm", "fallback", "custom")
    found <- parallelly::availableCores(methods = ways)
    n <- as.integer(found)[1L]; from <- names(found)[1L] %||% "system"
    from <- switch(from, system = "the number of processor cores", nproc = , "/proc/self/status" = "the cores this process may use",
                   if (startsWith(from, "cgroups")) "the limit of this container or session" else from)
    k <- suppressWarnings(as.integer(sub(",.*", "", Sys.getenv("OMP_NUM_THREADS"))))
    if (!is.na(k) && k >= 1L && k < n) { n <- k; from <- "OMP_NUM_THREADS" }
  }
  # OpenMP itself enforces this one: asking OpenBLAS for more leaves it waiting for ever.
  k <- suppressWarnings(as.integer(Sys.getenv("OMP_THREAD_LIMIT")))
  if (!is.na(k) && k >= 1L && k < n) { n <- k; from <- "OMP_THREAD_LIMIT" }
  check <- tolower(Sys.getenv("_R_CHECK_LIMIT_CORES_"))
  if (nzchar(check) && check != "false" && n > 2L) { n <- 2L; from <- "_R_CHECK_LIMIT_CORES_" }
  list(n = max(n, 1L), from = from)
}

# From the argument, the option or the default to a number.
.resolve_threads <- function(threads = NULL, quiet = FALSE) {
  name <- "threads"
  if (is.null(threads)) { threads <- getOption("pigauto.threads"); name <- "options(pigauto.threads)" }
  # After threaded matrix work in the parent, a forked child that starts threads hangs.
  if (parallelly::isForkedChild()) {
    asked <- if (!is.null(threads)) .check_threads(threads, name)
    lowered <- if (!is.null(asked) && asked > 1L) "This R process is a fork, where pigauto always uses 1 thread."
    if (!quiet && !is.null(lowered)) message(lowered)
    return(list(n = 1L, asked = asked, lowered = lowered, allowed = list(n = 1L, from = "it is a fork")))
  }
  allowed <- .thread_allowance()
  if (is.null(threads)) {
    # By default at most 2, and never above what the user has set in this session.
    now <- .threads_get()
    set <- c(now$omp_threads, now$blas_threads, if (.torch_loaded()) .torch_get(),
             suppressWarnings(as.integer(getOption("mc.cores", NA)))[1L])
    set <- set[!is.na(set) & set >= 1L]
    return(list(n = min(2L, allowed$n, set), asked = NULL, lowered = NULL, allowed = allowed))
  }
  asked <- .check_threads(threads, name); lowered <- NULL
  if (asked > allowed$n) {
    lowered <- sprintf(paste0("`%s` is %d, but this R process may use %d (%s), so pigauto uses %d.%s"),
                       name, asked, allowed$n, allowed$from, allowed$n,
                       if (allowed$from %in% c("OMP_THREAD_LIMIT", "_R_CHECK_LIMIT_CORES_")) "" else
                         paste0(" If that limit is wrong, set options(pigauto.max_threads = ", asked, ")."))
    if (!quiet) warning(lowered, call. = FALSE)
  }
  list(n = min(asked, allowed$n), asked = asked, lowered = lowered, allowed = allowed)
}

# OpenBLAS is built for a largest number of threads; asking OpenMP for more leaves the rest waiting.
.blas_most <- function(config) {
  if (is.null(config) || is.na(config) || !grepl("MAX_THREADS=[0-9]+", config)) return(NA_integer_)
  as.integer(sub(".*MAX_THREADS=([0-9]+).*", "\\1", config))
}

# `optional`: do nothing unless a guarded call is running or the user has set options(pigauto.threads).
# `one_matrix = TRUE`: the matrix library keeps to one thread, also in the calls inside this one. More threads there round
# differently, and random draws can turn that into other data sets. pigauto's own loops still use `threads`.
.local_threads <- function(threads = NULL, frame = parent.frame(), optional = FALSE, one_matrix = FALSE) {
  state <- .thread_state; active <- state$budget; outer <- is.null(active); had_one <- isTRUE(state$one_matrix)
  if (optional && outer && is.null(threads) && is.null(getOption("pigauto.threads"))) return(invisible(NULL))
  if (!is.null(threads)) threads <- .check_threads(threads)
  if (outer) {
    budget <- .resolve_threads(threads)$n
  } else if (parallelly::isForkedChild()) {
    budget <- 1L
  } else {
    budget <- if (is.null(threads)) active else min(active, threads)
  }
  old <- .threads_get(); old_torch <- if (.torch_loaded()) .torch_get()
  # torch first, both here and below: where it shares OpenMP with the matrix library (as on Windows), its number would
  # replace the one just set.
  withr::defer({
    if (.torch_loaded()) {
      back <- old_torch %||% (if (outer) state$torch else active)
      if (!is.null(back)) .torch_set(back)
    }
    .threads_set(old$omp_threads, old$blas_threads)
    state$budget <- active
    state$one_matrix <- had_one
    if (outer) state$torch <- NULL
  }, envir = frame)
  state$budget <- budget
  state$one_matrix <- had_one || one_matrix
  both <- if (state$one_matrix) 1L else min(budget, .blas_most(old$config), na.rm = TRUE)
  if (!is.null(old_torch)) .torch_set(if (state$one_matrix) 1L else budget)
  .threads_set(both, both)
  invisible(budget)
}

# Experimental: options(pigauto.train_threads = 2). impute(gnn = TRUE), called by the user, then runs on 1 thread, as with
# `threads = 1`, except inside the compiled CPU training loop of the columns network, where torch gets 2
# (.train_column_nets_fast()). Only where the call itself may use 2: not with a limit of 1 from the argument,
# the session, the process or a fork, not on a Mac, where torch's number cannot be put back, and not where the
# network trains on a graphics processor.
.local_train_threads <- function(frame = parent.frame()) {
  want <- getOption("pigauto.train_threads")
  if (is.null(want)) return(invisible(NULL))
  want <- .check_threads(want, "options(pigauto.train_threads)")
  if (want < 2L || .torch_once() || parallelly::isForkedChild() || .thread_state$budget < 2L || .uses_gpu()) return(invisible(NULL))
  .local_threads(1L, frame = frame)
  old <- .thread_state$train
  .thread_state$train <- 2L
  withr::defer(.thread_state$train <- old, envir = frame)
  invisible(NULL)
}

# Will the network train on a CUDA card (get_device())? Asking loads torch, so its number is noted and limited
# first, as at any first use of torch in a call.
.uses_gpu <- function() {
  if (identical(getOption("pigauto.device", "auto"), "cpu")) return(FALSE)
  if (!requireNamespace("torch", quietly = TRUE) || !isTRUE(torch::torch_is_installed())) return(FALSE)
  .limit_torch()
  isTRUE(torch::cuda_is_available())
}

# Called where torch is first used: the guard itself never loads torch.
.limit_torch <- function() {
  state <- .thread_state
  if (is.null(state$budget)) return(invisible(NULL))
  if (is.null(state$torch)) state$torch <- .torch_get()
  .torch_set(if (isTRUE(state$one_matrix)) 1L else state$budget)
  invisible(NULL)
}

# For check_pigauto(): what one of `workers` R processes would use. The libraries are asked for that
# number for a moment, and `*_threads` are what they then report.
.thread_report <- function(threads = NULL, workers = 1L) {
  workers <- .check_threads(workers, "workers")
  if (!is.null(threads)) threads <- .check_threads(threads)
  got <- .resolve_threads(threads, quiet = TRUE)
  total <- if (is.null(got$asked) && workers > 1L) got$allowed$n else got$n
  each <- max(1L, total %/% workers)
  if (is.null(got$asked)) each <- min(each, got$n)
  .local_threads(each)
  now <- .threads_get()
  list(allowed = got$allowed$n, allowed_from = got$allowed$from, asked = got$asked %||% NA_integer_,
       total = total, workers = workers, threads_per_worker = each,
       blas = now$blas, blas_threads = now$blas_threads, blas_max = .blas_most(now$config),
       openmp_threads = now$omp_threads,
       torch_threads = if (.torch_loaded()) .torch_get() else NA_integer_,
       controlled = !is.na(now$blas) || !is.na(now$omp_threads),
       # (the only combination we have tested)
       tested = identical(now$blas, "OpenBLAS") && grepl("USE_OPENMP", now$config) && !is.na(now$omp_threads) && Sys.info()[["sysname"]] == "Linux",
       lowered = got$lowered)
}
