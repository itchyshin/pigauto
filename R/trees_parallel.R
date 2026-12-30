# Several trees side by side, each in a forked R process (multi_impute_trees(), the default draws). -----------
#
# A fork has the parent's memory but not its threads, so each process works with 1 thread (.local_threads()).
# That also makes the result the same as with 1 thread in the parent.

.torch_started <- function() isNamespaceLoaded("torch")

# parallelly says no on Windows, in RStudio and with options(parallelly.fork.enable = FALSE). torch keeps threads of
# its own, and Apple's matrix library is not safe after a fork.
.can_fork <- function() {
  parallelly::supportsMulticore() && !.torch_started() && !identical(.threads_get()$blas, "Accelerate")
}

# In the forked process: the value or error of `code`, and what it said, for the parent to say.
.keep_said <- function(code) {
  said <- list(); before <- ls(.said); .steps$on <- FALSE
  keep <- function(cnd, restart) {
    if (!inherits(cnd, "pigauto_step")) said[[conditionMessage(cnd)]] <<- said[[conditionMessage(cnd)]] %||% cnd
    invokeRestart(restart)
  }
  value <- tryCatch(withCallingHandlers(code, message = function(m) keep(m, "muffleMessage"),
                                        warning = function(w) keep(w, "muffleWarning")),
                    error = function(e) e)
  list(value = value, said = said, warned = setdiff(ls(.said), before))
}

# job(i) for i = 1 .. n, each in a forked process, at most `k` at a time. done(i, value) is called in the order of i,
# finished(how many) when a process ends, waiting() a few times a second. No process is left, also after an error
# or an interrupt.
.run_forked <- function(n, k, job, done, finished, waiting) {
  jobs <- list(); tree <- integer(0); values <- vector("list", n); ended <- logical(n)
  started <- 0L; used <- 0L
  on.exit(if (length(jobs)) {
    for (j in jobs) tools::pskill(j$pid, tools::SIGKILL)
    suppressWarnings(parallel::mccollect(jobs))
  })
  while (used < n) {
    while (length(jobs) < k && started < n) {
      started <- started + 1L
      new <- parallel::mcparallel(job(started), mc.set.seed = FALSE)
      jobs <- c(jobs, list(new)); tree <- c(tree, started)
    }
    waiting()
    got <- suppressWarnings(parallel::mccollect(jobs, wait = FALSE, timeout = 0.2))
    for (id in names(got)) {
      at <- match(as.integer(id), vapply(jobs, function(j) as.integer(j$pid), 1L))
      if (is.na(at)) next
      i <- tree[at]
      values[i] <- list(got[[id]]); ended[i] <- TRUE
      suppressWarnings(parallel::mccollect(jobs[[at]]))
      jobs <- jobs[-at]; tree <- tree[-at]
      finished(sum(ended))
    }
    while (used < n && ended[used + 1L]) {
      used <- used + 1L
      if (!is.list(values[[used]])) {
        stop("multi_impute_trees(): the process for tree ", used, " ended without a result, perhaps because the ",
             "memory ran out. Use fewer `threads`.", call. = FALSE)
      }
      done(used, values[[used]])
      values[used] <- list(NULL)
    }
  }
}
