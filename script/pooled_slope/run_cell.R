#!/usr/bin/env Rscript
# One simulated dataset of the pooled-slope study
# (docs/dev-log/arc/2026-12-22-pooled-slope-plan.md, steps 2 to 4).
#
# Usage, from the package root with pigauto installed:
#   Rscript script/pooled_slope/run_cell.R <setting> <rep> <outdir>
#
# Data: vec(Y) ~ N(0, Sig %x% (lambda R + (1 - lambda) I)), R = cov2cor(vcv(tree)),
# Sig = [1 0.7; 0.7 1], so the true slope of y on x is 0.7. This is the October
# campaign's in-model simulator (script/mi_gls/dgp_v2.R, regimes 25 to 40): the
# same seed formula, tree, draws and masks (checked: same gaps, values equal to
# 3e-7). Repetitions above 500 are new data.
#
# Every table is analysed twice: lambda fixed at 1 (as in October) and lambda
# estimated by REML between 0 and 1. Tables:
#   complete    no values missing
#   posterior   pooled over multi_impute(draws_method = "posterior")
#   plugin      the same model with its parameters held at their posterior means
#   known       pooled over draws given the true parameters (bias study only)
args <- commandArgs(TRUE)
setting_id <- args[[1L]]; rep_i <- as.integer(args[[2L]]); outdir <- args[[3L]]
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")

settings <- read.csv(text = "
setting,seed_id,n,lambda,mechanism,missing,known,study
bias_300_1,9,300,1,MCAR,both,TRUE,bias
bias_300_09,9,300,0.9,MCAR,both,TRUE,bias
bias_1000_1,11,1000,1,MCAR,both,TRUE,bias
bias_1000_09,11,1000,0.9,MCAR,both,TRUE,bias
regime_26,2,300,0.5,MCAR,x_only,FALSE,main
regime_28,4,1000,0.5,MCAR,x_only,FALSE,main
regime_34,10,300,0.5,MCAR,both,FALSE,main
regime_38,14,300,0.5,MAR_phylo,both,FALSE,main
lambda09_300,101,300,0.9,MCAR,both,FALSE,main
lambda09_1000,102,1000,0.9,MCAR,both,FALSE,main
", stringsAsFactors = FALSE)

M <- as.integer(Sys.getenv("PS_M", "50"))
RHO <- 0.7

# Masks: the two functions of script/mi_gls/dgp_v2.R, taken from that file.
dgp <- parse(file.path("script", "mi_gls", "dgp_v2.R"), keep.source = FALSE)
for (e in as.list(dgp)) {
  if (is.call(e) && identical(e[[1L]], as.name("<-")) &&
      as.character(e[[2L]]) %in% c("mar_phylo_mask", "mcar_mask", ".mi_gls_v2_seed")) eval(e)
}

simulate_setting <- function(s, rep_i) {
  seed <- .mi_gls_v2_seed(s$seed_id, rep_i)
  set.seed(seed)
  tree <- ape::rtree(s$n)
  R <- stats::cov2cor(ape::vcv(tree))
  V <- s$lambda * R + (1 - s$lambda) * diag(s$n)
  Sig <- matrix(c(1, RHO, RHO, 1), 2)
  Z <- t(chol(V + 1e-8 * diag(s$n))) %*% matrix(stats::rnorm(s$n * 2), s$n, 2) %*% chol(Sig)
  truth <- data.frame(row.names = tree$tip.label, x = Z[, 1L], y = Z[, 2L])
  mask <- function() if (s$mechanism == "MCAR") mcar_mask(s$n) else mar_phylo_mask(tree)
  mask_x <- mask()
  mask_y <- if (s$missing == "both") mask() else rep(FALSE, s$n)
  df <- truth; df$x[mask_x] <- NA; df$y[mask_y] <- NA
  list(seed = seed, tree = tree, R = R, truth = truth, df = df)
}

# Regression of y on x with covariance s2 (lambda R + (1 - lambda) I), using one
# eigendecomposition of R for all tables of a dataset. `lambda = NULL` estimates it.
make_fitter <- function(R) {
  e <- eigen(R, symmetric = TRUE); n <- nrow(R)
  function(d, lambda = NULL) {
    X <- crossprod(e$vectors, cbind(1, d$x)); y <- crossprod(e$vectors, d$y)
    solve_at <- function(l) {
      v <- pmax(l * e$values + 1 - l, 1e-12)
      A <- crossprod(X / v, X); b <- solve(A, crossprod(X / v, y))
      s2 <- sum((y - X %*% b)^2 / v) / (n - 2)
      nll <- 0.5 * ((n - 2) * log(s2) + sum(log(v)) + as.numeric(determinant(A)$modulus))
      list(b = b, V = s2 * solve(A), nll = nll)
    }
    if (is.null(lambda)) {
      lambda <- stats::optimize(function(l) solve_at(l)$nll, c(0, 1), tol = 1e-7)$minimum
      if (solve_at(1)$nll <= solve_at(lambda)$nll) lambda <- 1
      if (solve_at(0)$nll <= solve_at(lambda)$nll) lambda <- 0
    }
    f <- solve_at(lambda)
    nm <- c("(Intercept)", "x")
    structure(list(coef = stats::setNames(drop(f$b), nm),
                   vcov = matrix(f$V, 2, dimnames = list(nm, nm)),
                   lambda = lambda, df = n - 2), class = "ps_fit")
  }
}
coef.ps_fit <- function(object, ...) object$coef
vcov.ps_fit <- function(object, ...) object$vcov
df.residual.ps_fit <- function(object, ...) object$df
for (g in c("coef", "vcov", "df.residual")) {
  registerS3method(g, "ps_fit", get(paste0(g, ".ps_fit")), envir = asNamespace("stats"))
}

analyse <- function(tables, method, fitter) {
  do.call(rbind, lapply(c("fixed", "estimated"), function(a) {
    fits <- lapply(tables, fitter, lambda = if (a == "fixed") 1 else NULL)
    if (length(fits) == 1L) {
      est <- fits[[1L]]$coef[["x"]]; se <- sqrt(fits[[1L]]$vcov["x", "x"]); df <- fits[[1L]]$df
    } else {
      p <- pigauto::pool_mi(fits); p <- p[p$term == "x", ]
      est <- p$estimate; se <- p$std.error; df <- p$df
    }
    q <- stats::qt(0.975, df)
    data.frame(method = method, analysis = a, estimate = est, se = se, df = df,
               lower = est - q * se, upper = est + q * se,
               lambda_hat = mean(vapply(fits, `[[`, 0, "lambda")))
  }))
}

if (!interactive() && !identical(Sys.getenv("PS_SOURCE_ONLY"), "1")) {
  s <- settings[settings$setting == setting_id, ]
  stopifnot(nrow(s) == 1L, rep_i >= 1L, rep_i < 10000L)
  out_f <- file.path(outdir, sprintf("%s_rep_%05d.rds", setting_id, rep_i))
  if (isTRUE(file.size(out_f) > 0)) { cat("SKIP", out_f, "\n"); quit(save = "no") }
  t0 <- proc.time()[["elapsed"]]
  cell <- simulate_setting(s, rep_i)
  fitter <- make_fitter(cell$R)
  res <- analyse(list(cell$truth), "complete", fitter)

  both <- s$missing == "both"
  mi <- pigauto::multi_impute(cell$df, cell$tree, m = M, draws_method = "posterior",
    posterior_control = list(n_chains = 4L, keep_draws = 1000L, seed = cell$seed,
                             param_uncertainty = if (both) "both" else "full"),
    verbose = FALSE, seed = cell$seed)
  tab <- function(d) d[rownames(cell$truth), c("x", "y")]
  t_impute <- proc.time()[["elapsed"]] - t0
  res <- rbind(res, analyse(lapply(mi$datasets, tab), "posterior", fitter))
  if (both) res <- rbind(res, analyse(lapply(mi$posterior_improper$datasets, tab), "plugin", fitter))

  if (s$known) {
    prob <- pigauto:::.mip_problem(as.matrix(cell$df), cell$tree)
    Sig <- matrix(c(1, RHO, RHO, 1), 2)
    SE <- if (s$lambda == 1) diag(1e-6, 2L) else (1 - s$lambda) * Sig
    set.seed(cell$seed + 555555L)
    fx <- pigauto:::.mip_fixed_draws(prob, s$lambda * Sig, SE, M, mu = c(0, 0))
    known <- lapply(seq_len(M), function(d) {
      Z <- as.matrix(cell$df); Z[prob$miss] <- fx$ymis[, d]; as.data.frame(Z)
    })
    res <- rbind(res, analyse(known, "known", fitter))
  }

  # Trial only: does the fast regression agree with nlme::gls(corPagel, REML)?
  check <- NULL
  if (identical(Sys.getenv("PS_CHECK"), "1")) {
    for (nm in c("complete", "imputed_1")) {
      d <- if (nm == "complete") cell$truth else tab(mi$datasets[[1L]])
      d$species <- rownames(d)
      fast <- fitter(d)
      # Same lambda: slope and SE must agree. Free lambda: corPagel has no upper
      # limit, so it can pass 1 where the fast regression stops at 1.
      pagel <- function(fixed) tryCatch(nlme::gls(y ~ x, data = d, method = "REML",
        correlation = ape::corPagel(fast$lambda, cell$tree, form = ~species, fixed = fixed)),
        error = identity)
      g <- pagel(TRUE); free <- pagel(FALSE)
      ok <- !inherits(g, "error"); ok2 <- !inherits(free, "error")
      check <- rbind(check, data.frame(table = nm,
        d_slope = if (ok) coef(g)[["x"]] - fast$coef[["x"]] else NA,
        d_se = if (ok) sqrt(vcov(g)["x", "x"]) - sqrt(fast$vcov["x", "x"]) else NA,
        lambda_fast = fast$lambda,
        lambda_gls = if (ok2) as.numeric(coef(free$modelStruct$corStruct, unconstrained = FALSE)) else NA,
        d_slope_free = if (ok2) coef(free)[["x"]] - fast$coef[["x"]] else NA,
        error = if (!ok) conditionMessage(g) else if (!ok2) conditionMessage(free) else NA))
    }
  }

  sig_mean <- function(nm) apply(mi$posterior$params[[nm]], c(1, 2), mean)
  saveRDS(list(setting = setting_id, rep = rep_i, seed = cell$seed, m = M,
    results = cbind(setting = setting_id, rep = rep_i, res),
    converged = isTRUE(mi$posterior$converged),
    Sigma_P = sig_mean("Sigma_P"), Sigma_E = sig_mean("Sigma_E"),
    sd_obs = vapply(cell$df, stats::sd, 0, na.rm = TRUE),
    check = check, t_impute = t_impute, t_total = proc.time()[["elapsed"]] - t0,
    sha = Sys.getenv("PS_SHA"), pigauto = as.character(utils::packageVersion("pigauto")),
    host = Sys.info()[["nodename"]]), paste0(out_f, ".tmp"))
  # A full disk can leave an empty file without an error, so read it back.
  saved <- tryCatch(readRDS(paste0(out_f, ".tmp")), error = identity)
  if (inherits(saved, "error") || !identical(saved$seed, cell$seed)) {
    stop("the result was not saved: ", out_f, call. = FALSE)
  }
  file.rename(paste0(out_f, ".tmp"), out_f)
  cat(sprintf("OK %s rep %d: impute %.0fs total %.0fs converged %s\n", setting_id, rep_i,
              t_impute, proc.time()[["elapsed"]] - t0, isTRUE(mi$posterior$converged)))
}
