# Which model fills the table, read from the options:
#   pigauto.joint_model      "two_part" (the joint model for all traits in
#                            R/joint_latent_baseline.R; the default) or "shared"
#                            (the older model of 0.13.0: one lambda, or one
#                            trait at a time)
#   pigauto.mar_shift        the old switch: FALSE means "shared", when
#                            pigauto.joint_model is not set
# impute(), fit_pigauto() and the others choose the model once
# (`.pick_model()`) and hold it for the whole call (`.hold_model()`), so the
# held-out cells, the check fit and the filling fit cannot differ.
# Two options of the older model, both off unless set:
#   pigauto.route_margin_se  "auto" takes the per-column route only when its
#                            validation loss is lower by this many paired SE
#   pigauto.route_curve_guard  drop that margin for a trait whose relation to
#                            the other traits is curved
#' @noRd
.pigauto_shift_opt <- function(name) {
  switch(name,
    model = {
      m <- getOption("pigauto.joint_model",
                     if (isFALSE(getOption("pigauto.mar_shift"))) "shared" else "two_part")
      if (!identical(m, "shared") && !identical(m, "two_part")) {
        warning("options(pigauto.joint_model) must be \"two_part\" (joint model) or \"shared\" (older model). ",
                "Its present value is not known, so the joint model is used. ",
                "The argument trait_model is the simpler way to choose.", call. = FALSE)
        m <- "two_part"
      }
      m
    },
    margin = {
      m <- getOption("pigauto.route_margin_se", 0)
      if (is.numeric(m) && length(m) == 1L && is.finite(m) && m > 0) m else 0
    },
    guard = isTRUE(getOption("pigauto.route_curve_guard", FALSE)))
}

# The model for one call: "two_part" (joint) or "shared" (older). An explicit
# `trait_model` decides; then a baseline that the user supplies; then the
# options; then the joint model, except with the neural network of 0.13.0
# (network = "legacy"), which has only been tested on top of the older model.
.pick_model <- function(trait_model, gnn = FALSE, baseline = NULL, network = "columns") {
  legacy <- isTRUE(gnn) && identical(network[1L], "legacy")
  trait_model <- match.arg(trait_model, c("auto", "joint", "older"))
  if (!is.null(baseline)) {   # ("fallback": the joint model was asked for)
    from <- if (is.null(baseline$joint_model)) "shared" else "two_part"
    if (trait_model != "auto" && (trait_model == "older") != (from == "shared")) {
      warning("The supplied 'baseline' comes from the ", if (from == "shared") "older" else "joint",
              " model, so trait_model = \"", trait_model, "\" is not used. Fit the baseline with ",
              "fit_baseline(..., trait_model = \"", trait_model, "\")",
              if (trait_model == "older") " (deprecated)", ".", call. = FALSE)
    }
    if (legacy && trait_model == "auto" && from == "two_part" &&
        is.null(getOption("pigauto.joint_model"))) {
      message("The supplied 'baseline' comes from the joint model, so the network is trained on top of ",
              "that model, which is not tested enough. For the network of pigauto 0.13.0 fit the baseline ",
              "with fit_baseline(..., trait_model = \"older\") (deprecated: to be removed in the next version).")
    }
    return(from)
  }
  switch(trait_model, joint = return("two_part"), older = return("shared"))
  set <- !is.null(getOption("pigauto.joint_model")) || !is.null(getOption("pigauto.mar_shift"))
  model <- if (!set && legacy) "shared" else .pigauto_shift_opt("model")
  # An option that pigauto holds itself (.hold_model()) is not a request of the user.
  asked <- model == "shared" && !isTRUE(getOption("pigauto.model_held"))
  if (asked) .warn_older(.older_asked_by(legacy))
  if (!is.null(getOption("pigauto.mar_shift")) && !isFALSE(getOption("pigauto.mar_shift"))) {
    .say_once("mar_shift", "options(pigauto.mar_shift = TRUE) is no longer needed: the joint model ",
              "for all traits is the default.")
  }
  model
}
# What the user set that selects the older model, when `trait_model` is "auto".
.older_asked_by <- function(legacy) {
  if (!is.null(getOption("pigauto.joint_model"))) 'options(pigauto.joint_model = "shared")' else
    if (!is.null(getOption("pigauto.mar_shift"))) "options(pigauto.mar_shift = FALSE)" else
      if (legacy) 'network = "legacy"'
}
.hold_model <- function(model, env = parent.frame()) {
  withr::local_options(pigauto.joint_model = model, pigauto.model_held = TRUE, .local_envir = env)
}

# A message that is given once in a session (tests can empty `.said`).
.said <- new.env(parent = emptyenv())
.say_once <- function(key, ...) {
  if (exists(key, envir = .said, inherits = FALSE)) return(invisible())
  assign(key, TRUE, envir = .said)
  message(...)
}
# Asking for the older model is deprecated; that choice is to be removed in the
# next version. One warning in a session, when the user asks for it or for a
# setting that selects it (`what`); never when pigauto uses it by itself (the
# fallback, and traits outside the joint model). TRUE when the warning was given.
.warn_older <- function(what) {
  if (exists("older_deprecated", envir = .said, inherits = FALSE)) return(invisible(FALSE))
  assign("older_deprecated", TRUE, envir = .said)
  warning(structure(class = c("deprecatedWarning", "simpleWarning", "warning", "condition"),
    list(message = paste0(
      "The older model of pigauto 0.13.0 (selected by ", paste(what, collapse = ", "),
      ") is deprecated and will be removed in the next version. Use the default, the joint model ",
      "for all traits (leave ", if (length(what) > 1L) "these" else "this",
      " out). pigauto still uses parts of the older model by itself for traits that the joint ",
      "model cannot take, and when the joint model cannot be fitted."), call = NULL)))
  invisible(TRUE)
}

# The same for other choices that go in the next version: one warning per session for each
# `key`, all in one form. `...` is added after it.
.warn_deprecated_once <- function(key, what, use, ...) {
  if (key %in% .said$quiet || exists(key, envir = .said, inherits = FALSE)) return(invisible())
  assign(key, TRUE, envir = .said)
  warning(structure(class = c("deprecatedWarning", "simpleWarning", "warning", "condition"),
                    list(message = paste0(what, " is deprecated and will be removed in the next version. Use ",
                                          use, ".", ...), call = NULL)))
  invisible()
}
# For pigauto's own calls that pass an old setting: no warning for these `keys` in `expr`.
.quietly_deprecated <- function(keys, expr) {
  old <- .said$quiet
  .said$quiet <- c(old, keys)
  on.exit(.said$quiet <- old)
  expr
}
# The old settings of impute(), predict() and fit_pigauto(). The keys are shared, so that a
# setting that impute() passes on is reported once.
.warn_old_settings <- function(n_imputations = 1L, pool_method = "median", match_observed = "none",
                               pmm_K = 5L, safety_floor = FALSE, phylo_signal_gate = FALSE,
                               phylo_signal_threshold = 0.2, phylo_signal_method = "lambda") {
  if (n_imputations > 1L) {
    .warn_deprecated_once("arg_n_imputations", "`n_imputations` above 1", "multi_impute()")
  }
  if (!identical(pool_method, "median")) {
    .warn_deprecated_once("arg_pool_method", "`pool_method`", "multi_impute()")
  }
  if (!identical(match_observed, "none")) {
    .warn_deprecated_once("arg_match_observed", "`match_observed`", "the default (leave it out)")
  }
  if (pmm_K != 5L) .warn_deprecated_once("arg_pmm_K", "`pmm_K`", "the default (leave it out)")
  if (isTRUE(safety_floor)) {
    .warn_deprecated_once("arg_safety_floor", "`safety_floor = TRUE`", "the default (leave it out)")
  }
  signal <- c(phylo_signal_gate = isTRUE(phylo_signal_gate),
              phylo_signal_threshold = !isTRUE(all.equal(phylo_signal_threshold, 0.2)),
              phylo_signal_method = !identical(phylo_signal_method, "lambda"))
  for (nm in names(signal)[signal]) {
    .warn_deprecated_once(paste0("arg_", nm), paste0("`", nm, "`"),
      "the default (leave it out), where the model estimates how strongly each trait follows the tree")
  }
}

# The same for the settings in `...` of multi_impute(), whose default draws use none of them.
.warn_old_dots <- function(dots) {
  known <- dots[names(dots) %in% names(formals(.warn_old_settings)) & !vapply(dots, is.null, NA)]
  do.call(.warn_old_settings, known)
  old <- c("em_tol", "em_offdiag", "conformal_split_val", "conformal_method")
  old <- c(old[old %in% names(dots)], if (identical(dots$interval_method, "conformal")) "interval_method",
           if (identical(dots$network, "legacy")) "network")
  for (nm in old) {
    set <- if (nm %in% c("interval_method", "network")) paste0(" = \"", dots[[nm]], "\"")
    .warn_deprecated_once(paste0("arg_", nm), paste0("`", nm, set, "`"), "the default (leave it out)")
  }
}
# The old settings of multi_impute() and multi_impute_trees(): only their older draws use them.
.warn_old_draw_settings <- function(gnn = FALSE, epochs = NULL, missing_frac = 0.25,
                                    share_gnn = TRUE, reference_tree = NULL) {
  set <- c(gnn = !isFALSE(gnn), epochs = !is.null(epochs),
           missing_frac = !isTRUE(all.equal(missing_frac, 0.25)),
           share_gnn = !isTRUE(share_gnn), reference_tree = !is.null(reference_tree))
  for (nm in names(set)[set]) {
    .warn_deprecated_once(paste0("draws_arg_", nm), paste0("`", nm, "` in multi_impute() and multi_impute_trees()"),
                          "the default draws (leave it out)")
  }
}

# Is trait `col` curved in the other numeric traits? GLS F test of their
# squares, after whitening by R(lambda) of this trait. Rows with any of
# these cells missing are left out. FALSE when it cannot be tested.
#' @noRd
.pigauto_curve_flag <- function(X, col, other, R, lambda, alpha = 0.01) {
  if (!length(other) || is.null(R) || nrow(X) != nrow(R)) return(FALSE)
  ok <- stats::complete.cases(X[, c(col, other), drop = FALSE])
  p <- length(other)
  if (sum(ok) < 2L * p + 11L) return(FALSE)
  Z <- scale(X[ok, other, drop = FALSE])
  if (!all(is.finite(Z))) return(FALSE)
  lambda <- if (is.finite(lambda)) min(max(lambda, 0), 1) else 1
  V <- lambda * R[ok, ok, drop = FALSE]; diag(V) <- 1
  U <- tryCatch(chol(V), error = function(e) NULL)
  if (is.null(U)) return(FALSE)
  white <- function(M) backsolve(U, M, transpose = TRUE)
  yw <- white(X[ok, col])
  X0 <- white(cbind(1, Z)); X1 <- white(cbind(1, Z, Z^2))
  rss0 <- sum(stats::lm.fit(X0, yw)$residuals^2)
  f1 <- stats::lm.fit(X1, yw)
  df1 <- sum(ok) - f1$rank
  if (df1 < 5L || f1$rank <= p + 1L) return(FALSE)
  rss1 <- sum(f1$residuals^2)
  q <- f1$rank - (p + 1L)
  Fst <- ((rss0 - rss1) / q) / (rss1 / df1)
  is.finite(Fst) && stats::pf(Fst, q, df1, lower.tail = FALSE) < alpha
}
