#!/usr/bin/env Rscript
# Check reader-facing documents against the package source.
#
#   Rscript script/check-doc-calls.R          every pigauto call in README.md,
#                                             pkgdown/index.md and vignettes/
#                                             uses an exported function and existing argument names
#   Rscript script/check-doc-calls.R --a11y   figure chunks carry fig.alt, heading
#                                             levels are not skipped, link text
#                                             says where the link goes
#
# Run from the package root. Prints one line per problem, then GATE_OK <mode>
# and exits 0, or exits 1.

args <- commandArgs(trailingOnly = TRUE)
a11y <- "--a11y" %in% args
files <- setdiff(args, "--a11y")
if (!length(files)) {
  files <- c("README.md", "pkgdown/index.md",
             sort(list.files("vignettes", "\\.Rmd$", full.names = TRUE, recursive = TRUE)))
}
stopifnot(file.exists("DESCRIPTION"), all(file.exists(files)))

# ---- split a document into prose lines and R chunks ------------------------
split_doc <- function(path) {
  x <- readLines(path, warn = FALSE)
  open <- grepl("^\\s*```+\\s*(\\{\\s*r\\b.*\\}|r)\\s*$", x)
  fence <- grepl("^\\s*```+", x)
  chunks <- list()
  in_code <- logical(length(x))
  i <- 1L
  while (i <= length(x)) {
    if (fence[i]) {
      j <- i + 1L
      while (j <= length(x) && !grepl("^\\s*```+\\s*$", x[j])) j <- j + 1L
      in_code[i:min(j, length(x))] <- TRUE
      if (open[i]) {
        chunks[[length(chunks) + 1L]] <- list(
          header = x[i], line = i,
          code = if (j > i + 1L) x[(i + 1L):(j - 1L)] else character()
        )
      }
      i <- j + 1L
    } else {
      i <- i + 1L
    }
  }
  list(lines = x, in_code = in_code, chunks = chunks)
}

# Arguments that exist only on the Sparse Joint preview branch (checked against
# its formals at c61940ac). Only the article about that build may use them.
preview_file <- "vignettes/articles/large-tree-imputation.Rmd"
preview_args <- list(impute = c("engine", "targets"), multi_impute = "engine")

problems <- character()
note <- function(path, line, msg) {
  problems <<- c(problems, sprintf("%s:%d: %s", path, line, msg))
}

# ---- mode 1: calls ----------------------------------------------------------
check_calls <- function() {
  suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = FALSE))
  exports <- getNamespaceExports("pigauto")
  n_calls <- 0L
  n_unparsed <- 0L
  ns <- asNamespace("pigauto")
  # Argument names a function accepts. When it has `...`, follow the dots to
  # the pigauto functions they are passed to; if they reach a function outside
  # pigauto the names cannot be checked and NULL is returned.
  allowed_args <- function(fname, seen = character()) {
    fun <- get(fname, envir = ns)
    fm <- names(formals(fun))
    if (!"..." %in% fm) return(fm)
    out <- setdiff(fm, "...")
    open <- FALSE
    targets <- character()
    find_dots <- function(e) {
      if (is.call(e)) {
        has_dots <- any(vapply(as.list(e)[-1L], function(a) identical(a, as.name("...")), logical(1)))
        if (has_dots) {
          f <- e[[1L]]
          nm <- if (is.name(f)) as.character(f) else NA_character_
          if (!is.na(nm) && exists(nm, envir = ns, inherits = FALSE) &&
              is.function(get(nm, envir = ns))) {
            targets <<- c(targets, nm)
          } else if (!is.na(nm) && nm %in% c("list", "c", "names", "length", "missing")) {
            # captured, not forwarded: nothing to add
          } else {
            open <<- TRUE
          }
        }
        for (k in seq_along(e)) {
          if (!identical(e[[k]], quote(expr = )) && (is.call(e[[k]]) || is.pairlist(e[[k]]))) find_dots(e[[k]])
        }
      } else if (is.pairlist(e)) {
        for (k in seq_along(e)) if (!identical(e[[k]], quote(expr = )) && is.call(e[[k]])) find_dots(e[[k]])
      }
    }
    find_dots(body(fun))
    for (t in setdiff(unique(targets), c(seen, fname))) {
      sub <- allowed_args(t, c(seen, fname))
      if (is.null(sub)) return(NULL)
      out <- union(out, sub)
    }
    if (open) NULL else out
  }
  walk <- function(e, path, line) {
    if (is.call(e)) {
      f <- e[[1L]]
      fname <- NULL
      if (is.call(f) && identical(f[[1L]], as.name("::")) &&
          identical(as.character(f[[2L]]), "pigauto")) {
        fname <- as.character(f[[3L]])
        if (!fname %in% exports) note(path, line, sprintf("pigauto::%s is not exported", fname))
      } else if (is.name(f) && as.character(f) %in% exports) {
        fname <- as.character(f)
      }
      if (!is.null(fname) && fname %in% exports) {
        fun <- getExportedValue("pigauto", fname)
        if (is.function(fun)) {
          n_calls <<- n_calls + 1L
          fm <- allowed_args(fname)
          if (!is.null(fm) && identical(path, preview_file)) fm <- c(fm, preview_args[[fname]])
          given <- names(e)[-1L]
          given <- given[!is.na(given) & nzchar(given)]
          if (!is.null(fm)) {
            # exact or unique partial match, as R itself resolves arguments
            ok <- vapply(given, function(g) g %in% fm || sum(startsWith(fm, g)) == 1L, logical(1))
            for (g in given[!ok]) {
              note(path, line, sprintf("%s() has no argument '%s'", fname, g))
            }
          }
        }
      }
      for (k in seq_along(e)) {
        if (identical(e[[k]], quote(expr = ))) next   # empty argument, as in x[, 1]
        if (is.call(e[[k]]) || is.pairlist(e[[k]])) walk(e[[k]], path, line)
      }
    } else if (is.pairlist(e)) {
      for (k in seq_along(e)) {
        if (!identical(e[[k]], quote(expr = )) && is.call(e[[k]])) walk(e[[k]], path, line)
      }
    }
  }
  for (path in files) {
    d <- split_doc(path)
    for (ch in d$chunks) {
      ex <- tryCatch(parse(text = ch$code, keep.source = FALSE), error = function(err) NULL)
      if (is.null(ex)) {
        n_unparsed <- n_unparsed + 1L
        note(path, ch$line, "R chunk does not parse")
        next
      }
      for (e in ex) walk(e, path, ch$line)
    }
  }
  cat(sprintf("checked %d pigauto calls in %d files\n", n_calls, length(files)))
  if (n_calls == 0L) problems <<- c(problems, "no pigauto calls found: the checker is not seeing the documents")
}

# ---- mode 2: accessibility ---------------------------------------------------
check_a11y <- function() {
  n_fig <- 0L
  for (path in files) {
    d <- split_doc(path)
    # the document may switch evaluation off for every chunk
    setup <- unlist(lapply(d$chunks, function(ch) ch$code))
    global_off <- any(grepl("opts_chunk\\$set", setup)) &&
      any(grepl("^\\s*eval\\s*=\\s*FALSE", setup))
    # figure chunks: evaluated chunks that call a plotting function
    for (ch in d$chunks) {
      h <- ch$header
      if (grepl("eval\\s*=\\s*FALSE", h)) next
      if (global_off && !grepl("eval\\s*=\\s*TRUE", h)) next
      code <- ch$code[!grepl("plot\\s*=\\s*FALSE", ch$code)]
      plots <- any(grepl("(^|[^A-Za-z0-9_.$])(plot|ggplot|autoplot|hist|barplot|boxplot|image|plot_[a-z_]+)\\s*\\(", code))
      if (plots) {
        n_fig <- n_fig + 1L
        if (!grepl("fig\\.alt\\s*=", h) && !any(grepl("^#\\|\\s*fig-alt:", ch$code))) {
          note(path, ch$line, "figure chunk has no fig.alt")
        }
      }
    }
    prose <- which(!d$in_code)
    # images written in Markdown need alt text
    for (i in prose) {
      if (grepl("!\\[\\s*\\]\\(", d$lines[i])) note(path, i, "image has empty alt text")
      if (grepl("\\[\\s*(click )?(here|this|link|this link|this page)\\s*\\]\\(", d$lines[i], ignore.case = TRUE)) {
        note(path, i, "link text does not say where the link goes")
      }
    }
    # heading levels may not skip downwards (## to ####)
    hd <- prose[grepl("^#{1,6}\\s+\\S", d$lines[prose])]
    lev <- nchar(sub("^(#+).*", "\\1", d$lines[hd]))
    for (k in seq_along(lev)[-1L]) {
      if (lev[k] > lev[k - 1L] + 1L) {
        note(path, hd[k], sprintf("heading level jumps from %d to %d", lev[k - 1L], lev[k]))
      }
    }
  }
  cat(sprintf("checked %d figure chunks in %d files\n", n_fig, length(files)))
}

if (a11y) check_a11y() else check_calls()

if (length(problems)) {
  cat(problems, sep = "\n")
  cat(sprintf("%d problem(s)\n", length(problems)))
  quit(status = 1L)
}
cat(if (a11y) "GATE_OK A11Y\n" else "GATE_OK DOC\n")
