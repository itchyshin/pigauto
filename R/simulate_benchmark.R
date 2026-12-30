#' Run a simulation benchmark for pigauto
#'
#' \[Deprecated\] `simulate_benchmark()` is deprecated and will be removed in the next version. Use
#' [cross_validate()], with `gnn = TRUE` and `FALSE`, on your own data.
#'
#' Generates trait data under various evolutionary models, introduces
#' missing data, fits the phylogenetic baseline and a pigauto model,
#' and compares performance. GNN training in the pigauto model is controlled
#' by the \code{gnn} argument. Use it for exploratory comparisons
#' and workflow checks. Its default of three replicates, and the one-replicate
#' example, do not by themselves establish performance. For consequential
#' performance claims, pre-specify a design, use replication suited to the
#' question, and account for every requested attempt, including failures.
#' The result summary alone does not preserve that denominator. The baseline
#' is fitted first. It is the joint model, or the older model of version
#' 0.13.0 with \code{trait_model = "older"} or \code{network = "legacy"}
#' (both deprecated). Arguments in \code{...}
#' go to \code{fit_pigauto()}, and those that \code{fit_baseline()} has too,
#' such as \code{trait_model} and \code{lambda_mode}, change both fits.
#'
#' @param threads The most threads the call asks for, or `NULL` (default).
#'   See [impute()] for what it limits and how the default is chosen.
#' @details
#' **Available scenarios:**
#' \describe{
#'   \item{\code{"BM"}}{Independent-trait Brownian-motion control. Each
#'     trait is generated separately; no cross-trait covariance is imposed.
#'     The fitted baseline estimates parameters rather than using known
#'     generating values. Finite-sample changes in GNN performance are
#'     measured outcomes, not a promised benefit from cross-trait correlation.}
#'   \item{\code{"OU"}}{Ornstein-Uhlenbeck traits with a specified
#'     stabilising-selection parameterisation. This differs from the BM
#'     control; the scenario definition alone does not establish which
#'     method predicts better.}
#'   \item{\code{"regime_shift"}}{Two-regime BM with opposite additive
#'     offsets for two clades. The resulting distribution depends on the
#'     tree and offset; bimodality is not guaranteed.}
#'   \item{\code{"nonlinear"}}{Traits are generated with non-linear
#'     inter-trait relationships. Any difference in predictive performance
#'     is an empirical outcome, not a guaranteed advantage for either method.
#'     It has at least two traits, also with \code{n_traits = 1}.}
#'   \item{\code{"mixed"}}{Mixed trait types: 2 continuous + 1 binary +
#'     1 categorical trait (3 levels). This scenario exercises these three
#'     types together; it does not cover every supported trait type.}
#' }
#'
#' If the replicate loop finishes without evaluations, an error reports the attempted
#' replicate count and the first pipeline failure, when available, even
#' when \code{verbose = FALSE}. With no attempted replicates, the error
#' states that no fits were run.
#'
#' @param n_species integer.  Number of tips in the simulated tree
#'   (default 100).
#' @param n_traits integer.  Number of continuous traits (default 4).
#'   Ignored for \code{scenario = "mixed"}, which generates a fixed
#'   trait set.
#' @param scenarios character vector.  Subset of
#'   \code{c("BM", "OU", "regime_shift", "nonlinear", "mixed")}.
#'   Default runs all.
#' @param missing_frac numeric.  Fraction of observed cells held out
#'   (default 0.25).
#' @param n_reps integer.  Number of replicate trees per scenario
#'   (default 3).
#' @param epochs integer.  Maximum GNN training epochs (default 500).
#' @param gnn logical. Whether the pigauto arm trains the GNN. Default
#'   \code{TRUE}, so this function keeps comparing the baseline with the
#'   GNN-corrected model even though \code{\link{fit_pigauto}} and
#'   \code{\link{impute}} default to \code{gnn = FALSE}.
#' @param verbose logical.  Print progress (default \code{TRUE}).
#' @param seed optional integer.  When supplied, makes the generated
#'   benchmark replicates reproducible. Each replicate then starts the tree,
#'   the traits and the held-out cells from the same seed, so these are not
#'   independent draws: some changes along the branches are made from the
#'   same random numbers as branch lengths. This is kept so that a seed
#'   gives the same results as before.
#' @param ... additional arguments passed to \code{\link{fit_pigauto}}.
#'   Those that \code{\link{fit_baseline}} has too are also passed to it.
#' @return An object of class \code{"pigauto_benchmark"} with:
#'   \describe{
#'     \item{results}{data.frame with columns: \code{scenario},
#'       \code{rep}, \code{method}, \code{trait}, \code{type},
#'       \code{metric}, \code{value}, \code{n_test}. When some replicates
#'       succeed, failed pipeline attempts are caught and omitted; their messages are
#'       suppressed when \code{verbose = FALSE}. There is no returned
#'       attempt/failure table.}
#'     \item{summary}{data.frame averaged over surviving metric rows.
#'       Its \code{n_reps} column counts non-missing values for that metric,
#'       rather than all requested attempts.}
#'     \item{scenarios}{character vector of scenarios run.}
#'     \item{n_reps}{integer: requested replicates per scenario.}
#'     \item{n_species}{integer.}
#'   }
#'   For scientific method comparisons, retain a separate attempt/failure
#'   table and reconcile every requested replicate before interpreting the
#'   returned summaries; this function alone does not preserve that denominator.
#' @seealso [cross_validate()], which to use on your own data.
#' @examples
#' \donttest{
#' bench <- simulate_benchmark(n_species = 20L, n_traits = 2L,
#'                             scenarios = "BM", epochs = 5L, n_reps = 1L,
#'                             verbose = FALSE, gnn = FALSE)
#' bench$summary
#' plot(bench)
#' }
#' @export
simulate_benchmark <- function(
    n_species  = 100L,
    n_traits   = 4L,
    scenarios  = c("BM", "OU", "regime_shift", "nonlinear", "mixed"),
    missing_frac = 0.25,
    n_reps     = 3L,
    epochs     = 500L,
    verbose    = TRUE,
    seed       = NULL,
    gnn        = TRUE,
    ..., threads = NULL
) {
  .warn_deprecated_once("simulate_benchmark", "simulate_benchmark()", "cross_validate(), with gnn = TRUE and FALSE")
  .local_threads(threads)
  if (!is.null(seed)) withr::local_preserve_seed()
  .check_no_decimals(list(n_species = n_species, n_traits = n_traits,
                          n_reps = n_reps, epochs = epochs, seed = seed))
  # One model for the splits, the baseline and the fit.
  .hold_model(.pick_model(list(...)$trait_model %||% "auto", gnn, network = list(...)$network))

  all_scenarios <- c("BM", "OU", "regime_shift", "nonlinear", "mixed")
  scenarios <- match.arg(scenarios, all_scenarios, several.ok = TRUE)

  all_results <- list()
  idx <- 0L
  n_attempted <- 0L
  first_failure <- NULL

  for (scen in scenarios) {
    if (verbose) message("\n=== Scenario: ", scen, " ===")

    for (rep in seq_len(n_reps)) {
      n_attempted <- n_attempted + 1L
      rep_seed <- .offset_seed(seed, rep * 100L + match(scen, all_scenarios))
      if (verbose) message("  Rep ", rep, "/", n_reps,
                           if (is.null(rep_seed)) "" else paste0(" (seed ", rep_seed, ")"))

      # ---- Generate tree and traits ------------------------------------------
      if (!is.null(rep_seed)) set.seed(rep_seed)
      tree <- ape::rtree(as.integer(n_species))

      if (scen == "mixed") {
        df <- simulate_mixed_traits(tree, seed = rep_seed)
      } else if (scen == "BM") {
        df <- simulate_bm_traits(tree, n_traits, seed = rep_seed)
      } else {
        df <- .simulate_non_bm(tree, n_traits = n_traits,
                              scenario = scen, seed = rep_seed)
      }

      # ---- Pipeline ----------------------------------------------------------
      # (a function, so that a setting of the older model holds for one table)
      one <- function() {
        pd  <- preprocess_traits(df, tree, log_transform = FALSE)
        .hold_older(pd, list(...))
        spl <- make_missing_splits(pd$X_scaled, missing_frac = missing_frac,
                                   seed = rep_seed, trait_map = pd$trait_map)
        bl  <- do.call(fit_baseline, c(list(pd, tree, splits = spl), .baseline_args(list(...))))
        fit <- fit_pigauto(pd, tree, splits = spl, baseline = bl,
                           epochs = as.integer(epochs),
                           verbose = FALSE, seed = rep_seed, gnn = gnn, ...)
        ev <- evaluate(fit, data = pd, splits = spl)
        ev$scenario <- scen
        ev$rep <- rep
        ev
      }
      result <- tryCatch(one(), error = function(e) {
        if (is.null(first_failure)) {
          first_failure <<- sprintf("%s replicate %d: %s", scen, rep,
                                     conditionMessage(e))
        }
        if (verbose) message("    ERROR: ", conditionMessage(e))
        NULL
      })

      if (!is.null(result)) {
        idx <- idx + 1L
        all_results[[idx]] <- result
      }
    }
  }

  if (length(all_results) == 0L) {
    detail <- if (is.null(first_failure)) "No fits were run." else
      paste0("First failure: ", first_failure)
    stop(sprintf("No benchmark replicates succeeded (0 of %d). %s",
                 n_attempted, detail), call. = FALSE)
  }

  results <- do.call(rbind, all_results)
  rownames(results) <- NULL

  # Summarise across replicates
  summary_df <- do.call(rbind, lapply(
    split(results, paste(results$scenario, results$method,
                         results$trait, results$metric)),
    function(d) {
      data.frame(
        scenario = d$scenario[1],
        method   = d$method[1],
        trait    = d$trait[1],
        type     = d$type[1],
        metric   = d$metric[1],
        mean     = mean(d$value, na.rm = TRUE),
        sd       = stats::sd(d$value, na.rm = TRUE),
        n_reps   = sum(!is.na(d$value)),
        stringsAsFactors = FALSE
      )
    }
  ))
  rownames(summary_df) <- NULL

  structure(
    list(
      results    = results,
      summary    = summary_df,
      scenarios  = scenarios,
      n_reps     = n_reps,
      n_species  = n_species
    ),
    class = "pigauto_benchmark"
  )
}


# ---- Print / summary methods -----------------------------------------------

#' @rdname simulate_benchmark
#' @param x A benchmark object.
#' @section Printing:
#' Prints requested replicates and aggregate metrics from surviving result rows. The `...` argument is currently unused.
#' @return The print method returns `x` invisibly.
#' @export
print.pigauto_benchmark <- function(x, ...) {
  cat("pigauto simulation benchmark\n")
  cat(sprintf("  Scenarios: %s\n", paste(x$scenarios, collapse = ", ")))
  cat(sprintf("  Species: %d | Replicates: %d\n", x$n_species, x$n_reps))
  cat(sprintf("  Total evaluations: %d rows\n", nrow(x$results)))

  # Quick comparison: BM vs pigauto mean RMSE
  rmse_rows <- x$summary[x$summary$metric == "rmse", ]
  if (nrow(rmse_rows) > 0L) {
    cat("\n  Mean RMSE by method:\n")
    for (m in unique(rmse_rows$method)) {
      sub <- rmse_rows[rmse_rows$method == m, ]
      cat(sprintf("    %s: %.4f\n", m, mean(sub$mean, na.rm = TRUE)))
    }
  }
  invisible(x)
}


#' @rdname simulate_benchmark
#' @param object A benchmark object to summarize.
#' @section Summary method:
#' `summary()` prints scenario metrics and relative RMSE changes using the
#' surviving rows. The value after +/- is the SD, across replicates, of the
#' average over traits; SDs of single traits are in `object$summary`. Relative changes can be undefined for a zero baseline RMSE.
#' Its `...` argument is unused.
#' @return The summary method returns `object$summary` invisibly.
#' @export
summary.pigauto_benchmark <- function(object, ...) {
  cat("pigauto simulation benchmark summary\n")
  cat(strrep("=", 60), "\n")
  cat("Mean over traits (+/- SD of that mean across replicates)\n")

  # Average the traits within each replicate, then take the SD of the averages.
  spread <- function(rows) {
    if (is.null(object$results)) return(NA_real_)
    d <- merge(object$results, rows[c("scenario", "method", "trait", "metric")])
    stats::sd(tapply(d$value, d$rep, mean, na.rm = TRUE))
  }

  for (scen in object$scenarios) {
    sub <- object$summary[object$summary$scenario == scen, ]
    cat("\nScenario: ", scen, "\n")
    cat(strrep("-", 50), "\n")

    for (m in c("baseline", "pigauto")) {
      ms <- sub[sub$method == m, ]
      if (nrow(ms) == 0L) next

      # RMSE for continuous traits
      rmse_rows <- ms[ms$metric == "rmse" & ms$type == "continuous", ]
      if (nrow(rmse_rows) > 0L) {
        cat(sprintf("  %8s  RMSE: %.4f (+/- %.4f)\n", m,
                    mean(rmse_rows$mean), spread(rmse_rows)))
      }

      # Accuracy for discrete traits
      acc_rows <- ms[ms$metric == "accuracy" &
                       ms$type %in% c("binary", "categorical"), ]
      if (nrow(acc_rows) > 0L) {
        cat(sprintf("  %8s  Accuracy: %.1f%% (+/- %.1f%%)\n", m,
                    100 * mean(acc_rows$mean), 100 * spread(acc_rows)))
      }
    }
  }

  # Relative improvement
  cat("\n", strrep("=", 60), "\n")
  cat("Relative improvement (pigauto vs baseline):\n")
  cat(strrep("-", 50), "\n")

  for (scen in object$scenarios) {
    sub <- object$summary[object$summary$scenario == scen, ]
    bl  <- sub[sub$method == "baseline" & sub$metric == "rmse", ]
    pa  <- sub[sub$method == "pigauto"  & sub$metric == "rmse", ]
    if (nrow(bl) > 0L && nrow(pa) > 0L) {
      bl_mean <- mean(bl$mean, na.rm = TRUE)
      pa_mean <- mean(pa$mean, na.rm = TRUE)
      pct <- 100 * (bl_mean - pa_mean) / bl_mean
      cat(sprintf("  %18s: %+.1f%% RMSE\n", scen, pct))
    }
  }
  cat("\n")
  invisible(object$summary)
}


#' Plot a pigauto benchmark
#'
#' \strong{[Deprecated]} It plots the result of [simulate_benchmark()], and both will be removed in the next version. To
#' compare settings on your own data, use [cross_validate()].
#'
#' @param x pigauto_benchmark object.
#' @param metric character. Which metric to plot: \code{"rmse"} (default), \code{"pearson_r"},
#'   \code{"mae"}, \code{"accuracy"}, \code{"spearman_rho"} or \code{"brier"}.
#' @param ... passed to base plot functions.
#' @return Invisible \code{NULL}.
#' @importFrom graphics par barplot axis text legend mtext
#' @importFrom grDevices adjustcolor
#' @seealso [simulate_benchmark()].
#' @examples
#' benchmark <- structure(list(summary = data.frame(
#'   scenario = rep("BM", 2), trait = rep("trait1", 2),
#'   method = c("baseline", "pigauto"), metric = rep("rmse", 2),
#'   mean = c(1, 0.8)
#' )), class = "pigauto_benchmark")
#' plot(benchmark)
#' @export
plot.pigauto_benchmark <- function(x, metric = "rmse", ...) {
  metric <- match.arg(metric, c("rmse", "pearson_r", "mae", "accuracy",
                                "spearman_rho", "brier"))

  sub <- x$summary[x$summary$metric == metric, ]
  if (nrow(sub) == 0L) {
    message("No results for metric '", metric, "'")
    return(invisible(NULL))
  }

  scenarios <- unique(sub$scenario)
  n_scen <- length(scenarios)
  methods  <- c("baseline", "pigauto")

  opar <- par(mfrow = c(1, n_scen), mar = c(5, 4, 3, 1), oma = c(0, 0, 2, 0))
  on.exit(par(opar), add = TRUE)

  col_bl <- "#636363"
  col_pa <- "#2b8cbe"

  # One scale for all scenarios, so that their bars can be compared.
  top <- max(0, sub$mean[sub$method %in% methods], na.rm = TRUE)
  ylim <- c(min(0, sub$mean[sub$method %in% methods], na.rm = TRUE), if (top > 0) 1.25 * top else 1)
  better <- if (metric %in% c("rmse", "mae", "brier")) "(lower is better)" else "(higher is better)"

  for (scen in scenarios) {
    ss <- sub[sub$scenario == scen, ]
    traits <- unique(ss$trait)

    vals_bl <- vapply(traits, function(t) {
      v <- ss$mean[ss$trait == t & ss$method == "baseline"]
      if (length(v) == 0L) NA_real_ else v[1]
    }, numeric(1))

    vals_pa <- vapply(traits, function(t) {
      v <- ss$mean[ss$trait == t & ss$method == "pigauto"]
      if (length(v) == 0L) NA_real_ else v[1]
    }, numeric(1))

    # Remove traits with only NA
    ok <- !is.na(vals_bl) | !is.na(vals_pa)
    if (!any(ok)) { plot.new(); next }
    traits <- traits[ok]; vals_bl <- vals_bl[ok]; vals_pa <- vals_pa[ok]

    mat <- rbind(vals_bl, vals_pa)
    colnames(mat) <- traits

    .draw(barplot, list(height = mat, beside = TRUE, col = c(col_bl, col_pa),
                        main = scen, ylab = paste(toupper(metric), better), ylim = ylim,
                        las = 2, cex.names = 0.8), list(...))

    if (scen == scenarios[1]) {
      legend("topright", legend = c("Baseline", "pigauto"),
             fill = c(col_bl, col_pa), bty = "n", cex = 0.8)
    }
  }

  mtext("pigauto Simulation Benchmark", outer = TRUE, line = 0.5,
        cex = 1.2, font = 2)
  invisible(NULL)
}


# ---- Internal: simulate pure BM traits ----------------------------------------

simulate_bm_traits <- function(tree, n_traits, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  sp <- tree$tip.label
  df <- data.frame(row.names = sp)
  for (j in seq_len(n_traits)) {
    trait <- ape::rTraitCont(tree, model = "BM", sigma = 1.0,
                             root.value = j * 0.5)
    df[[paste0("trait", j)]] <- as.numeric(trait[sp])
  }
  df
}


# ---- Internal: simulate mixed-type traits ------------------------------------

simulate_mixed_traits <- function(tree, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  sp <- tree$tip.label
  n  <- length(sp)

  # 2 continuous traits (BM)
  t1 <- ape::rTraitCont(tree, model = "BM", sigma = 1.0, root.value = 0)
  t2 <- ape::rTraitCont(tree, model = "BM", sigma = 1.0, root.value = 1)

  # 1 binary trait (threshold on a latent BM)
  latent_bin <- ape::rTraitCont(tree, model = "BM", sigma = 1.0,
                                root.value = 0)
  bin_vals <- ifelse(as.numeric(latent_bin[sp]) > 0, "yes", "no")

  # 1 categorical trait (3 levels from thresholds on two latent BMs)
  latent_cat1 <- ape::rTraitCont(tree, model = "BM", sigma = 1.0,
                                 root.value = 0)
  latent_cat2 <- ape::rTraitCont(tree, model = "BM", sigma = 1.0,
                                 root.value = 0)
  lc1 <- as.numeric(latent_cat1[sp])
  lc2 <- as.numeric(latent_cat2[sp])
  cat_vals <- ifelse(lc1 > 0.5, "A",
                     ifelse(lc2 > 0, "B", "C"))

  data.frame(
    row.names = sp,
    cont1 = abs(as.numeric(t1[sp])) + 0.1,
    cont2 = abs(as.numeric(t2[sp])) + 0.1,
    binary_trait = factor(bin_vals, levels = c("no", "yes")),
    cat_trait    = factor(cat_vals, levels = c("A", "B", "C"))
  )
}
