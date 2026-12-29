# What a long call says while it runs. Steps and bars are messages of class `pigauto_step`, so that
# suppressMessages() hides them and a function that calls another one can leave its steps out.
# Three kinds: .say_step() names a step; .progress_bar() is for work that can be counted; and .still_running()
# is for a search, where nobody knows how many steps are left: only the time so far.
.steps <- new.env(parent = emptyenv())

.step_message <- function(text) {
  message(structure(class = c("pigauto_step", "simpleMessage", "message", "condition"), list(message = text, call = NULL)))
}

.say_step <- function(text, show = TRUE) {
  if (!show || isTRUE(.steps$hold)) return(invisible())
  .step_message(paste0(if (isTRUE(.steps$open)) "\n", text, "\n"))
  .steps$open <- FALSE; .steps$bar <- FALSE; .steps$from <- .steps$last <- proc.time()[[3L]]; .steps$log <- 60
  invisible()
}

# Lets the searches of a call say that they are still running, until the function `frame` ends.
# `label`: what to say. With `hold` the functions called inside do not name their own steps.
.local_steps <- function(show, frame = parent.frame(), label = "still searching for the best fit", hold = FALSE) {
  if (isTRUE(.steps$hold)) return(invisible())
  old <- .steps$on
  withr::defer({
    if (isTRUE(.steps$open)) .step_message("\n")
    .steps$open <- .steps$hold <- FALSE; .steps$on <- old
  }, envir = frame)
  .steps$on <- show; .steps$label <- label; .steps$hold <- hold; .steps$open <- .steps$bar <- FALSE; .steps$from <- .steps$last <- proc.time()[[3L]]; .steps$log <- 60
}

# Called at every point of a search: after 5 seconds a line that is written over each second, or in a log a
# line after 1, 2, 4, ... minutes.
.still_running <- function(live = interactive()) {
  if (!isTRUE(.steps$on) || isTRUE(.steps$bar)) return(invisible())
  now <- proc.time()[[3L]]; so_far <- now - .steps$from
  if (live) {
    if (so_far < 5 || now - .steps$last < 1) return(invisible())
    .step_message(sprintf("\r  %s, %-20s\r", .steps$label, paste(.time_text(so_far), "so far"))); .steps$open <- TRUE; .steps$last <- now
  } else if (so_far >= .steps$log) {
    .step_message(sprintf("  %s, %s so far\n", .steps$label, .time_text(so_far))); .steps$log <- 2 * .steps$log
  }
  invisible()
}

.time_text <- function(s) {
  if (s < 90) paste(ceiling(s), "s") else if (s < 5400) paste(ceiling(s / 60), "min") else paste(round(s / 3600, 1), "h")
}

# Returns done(i), to call when `i` of `total` are finished: a bar with the time left, or a line now and
# then where a line cannot be written over (a log, a report). `wait`: seconds before it first shows.
.progress_bar <- function(total, what, show = TRUE, wait = 0, live = interactive()) {
  show <- show && !isTRUE(.steps$hold)
  t0 <- last <- proc.time()[[3L]]; seen <- FALSE; tenth <- 0L
  function(i) {
    force(i)                    # (also while nothing is shown: the caller may count in the argument)
    now <- proc.time()[[3L]]
    if (!show || now - t0 < wait) return(invisible())
    left <- if (i < total) paste0("about ", .time_text((now - t0) / i * (total - i)), " left") else paste0("done in ", .time_text(now - t0))
    if (live) {
      if (seen && i < total && now - last < 0.2) return(invisible())
      n <- as.integer(20 * i / total)
      .step_message(paste0(sprintf("\r%s [%s%s] %d of %d, %-22s", what, strrep("=", n), strrep(" ", 20L - n), i, total, left), if (i == total) "\n"))
      .steps$open <- i < total
    } else {
      # (the first, then each tenth)
      if (seen && i < total && (10 * i) %/% total <= tenth) return(invisible())
      .step_message(sprintf("%s: %d of %d, %s\n", what, i, total, left))
    }
    .steps$bar <- TRUE; seen <<- TRUE; last <<- now; tenth <<- (10 * i) %/% total
    invisible()
  }
}
