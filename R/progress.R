# What a long call says while it runs. Steps and bars are messages of class `pigauto_step`, so that
# suppressMessages() hides them and a function that calls another one can leave its steps out.
.say_step <- function(text, show = TRUE, end = "\n") {
  if (show) message(structure(class = c("pigauto_step", "simpleMessage", "message", "condition"),
                              list(message = paste0(text, end), call = NULL)))
}

.time_text <- function(s) {
  if (s < 90) paste(ceiling(s), "s") else if (s < 5400) paste(ceiling(s / 60), "min") else paste(round(s / 3600, 1), "h")
}

# Returns done(i), to call when `i` of `total` are finished: a bar with the time left, or a line now and
# then where a line cannot be written over (a log, a report). `wait`: seconds before it first shows.
.progress_bar <- function(total, what, show = TRUE, wait = 0, live = interactive()) {
  t0 <- last <- proc.time()[[3L]]; seen <- FALSE; tenth <- 0L
  function(i) {
    force(i)                    # (also while nothing is shown: the caller may count in the argument)
    now <- proc.time()[[3L]]
    if (!show || now - t0 < wait) return(invisible())
    left <- if (i < total) paste0("about ", .time_text((now - t0) / i * (total - i)), " left") else paste0("done in ", .time_text(now - t0))
    if (live) {
      if (seen && i < total && now - last < 0.2) return(invisible())
      n <- as.integer(20 * i / total)
      .say_step(sprintf("\r%s [%s%s] %d of %d, %-22s", what, strrep("=", n), strrep(" ", 20L - n), i, total, left), end = if (i < total) "" else "\n")
    } else {
      # (the first, then each tenth)
      if (seen && i < total && (10 * i) %/% total <= tenth) return(invisible())
      .say_step(sprintf("%s: %d of %d, %s", what, i, total, left))
    }
    seen <<- TRUE; last <<- now; tenth <<- (10 * i) %/% total
    invisible()
  }
}
