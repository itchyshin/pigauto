.sparse_chains <- function(y, binary, top, m, warm, keep, thin = 1L, verbose = FALSE,
                           cores = 1L, separate = FALSE, refresh_every = 0L) {
  counts <- tabulate((seq_len(m)-1L) %% 4L+1L,4L)
  sampler <- if (separate) flexible_cpp else tree_draws_cpp
  if (separate && ncol(y)!=2L) stop("Separate covariance currently requires two traits.")
  if (cores>1L && (.Platform$OS.type=="windows" || interactive())) {
    stop("Run parallel chains in a non-interactive Unix Rscript or use cores=1.")
  }
  if (cores>1L) seeds <- sample.int(.Machine$integer.max,4L)
  chain <- function(i) {
    if (cores>1L) set.seed(seeds[i])
    if (verbose) message("Sparse Joint chain ",i," of 4")
    save <- as.integer(ceiling(seq_len(counts[i])*keep/counts[i]))
    args <- list(y, as.integer(binary), top$parent, top$child, top$edge_length,
                 top$sqrt_depth, warm, keep, thin, save, c(.15,.4,.65,.9)[i])
    if (!separate) args$refresh_every <- refresh_every
    do.call(sampler, args)
  }
  runs <- parallel::mclapply(1:4,chain,mc.cores=cores,mc.set.seed=FALSE)
  if (!all(vapply(runs,function(r) is.list(r) && is.matrix(r$trace),TRUE)))
    stop("A Sparse Joint chain failed. No pooled results are available.")
  if (verbose) message("All four chains completed. Checking convergence.")
  k <- ncol(y)
  nm <- c("lambda",paste0("location_",seq_len(k)),unlist(lapply(seq_len(k),
    function(j) c(if(j>1) paste0("cor_",j,"_",seq_len(j-1)),paste0("var_",j)))))
  if (separate) nm <- c("location_1","location_2","phylo_var_1","phylo_cor",
                        "phylo_var_2","resid_var_1","resid_cor","resid_var_2")
  diagnostics <- do.call(rbind,lapply(seq_along(nm),function(j) {
    sims <- vapply(runs,function(r) r$trace[,j],numeric(keep))
    data.frame(parameter=nm[j],rhat=.mip_rhat(sims),ess_bulk=.mip_ess_bulk(sims),
               mean=mean(sims))
  }))
  ok <- with(diagnostics,all(is.finite(rhat) & rhat<1.05 & is.finite(ess_bulk) & ess_bulk>400))
  list(converged=ok,diagnostics=diagnostics,acceptance=vapply(runs,"[[",0,"acceptance"),
       draws=do.call(c,lapply(runs,"[[","draws")))
}

.sparse_mi <- function(traits, tree, types, logged, m, seed, control, verbose,
                       method, targets = NULL, summary_only = FALSE, engine = "sparse_joint",
                       requested_method = method, reml_base = NULL) {
  original <- traits
  top <- .sparse_tree_topology(tree)
  reml <- method %in% c("fit_once", "reml_bootstrap", "reml_profile")
  check_count <- function(x,lo) is.numeric(x) && length(x)==1L && is.finite(x) &&
    x>=lo && x<=.Machine$integer.max && x==floor(x)
  defaults <- list(n_iter=6000L,burnin=1000L,thin=1L,cores=1L,covariance="shared",targets=NULL,refresh_every=0L)
  if (!is.list(control) || (length(control)>0L && (is.null(names(control)) ||
      anyDuplicated(names(control)) || !all(names(control) %in% names(defaults))))) {
    stop("Sparse Joint accepts n_iter, burnin, thin, cores, covariance, targets and refresh_every in posterior_control.")
  }
  if (reml && any(names(control) != "targets")) {
    stop("Only targets is accepted in posterior_control for ", method, ".")
  }
  if (!is.null(targets) && "targets" %in% names(control)) {
    stop("Supply targets only once.")
  }
  defaults[names(control)] <- control
  if (!is.null(targets)) defaults$targets <- targets
  if (!check_count(defaults$cores,1) || defaults$cores>4 ||
      !is.character(defaults$covariance) || length(defaults$covariance)!=1 ||
      !defaults$covariance %in% c("shared","separate")) stop("Use cores 1 to 4 and shared or separate covariance.")
  input <- .sparse_input(traits, tree, types, defaults$targets, logged, draws = TRUE)
  targets <- input$targets
  if (reml && !check_count(m,4)) stop("Require integer m >= 4.")
  if (!reml && (!check_count(m,4) || !check_count(defaults$n_iter,20) ||
      !check_count(defaults$burnin,1) || !check_count(defaults$thin,1) ||
      defaults$burnin+as.double(defaults$n_iter)*defaults$thin>.Machine$integer.max ||
      m>4*defaults$n_iter)) stop("Require m >= 4, m <= 4*n_iter and valid integer chain lengths.")
  m <- as.integer(m)
  binary <- unname(input$types == "binary")
  logcol <- names(traits) %in% input$logged
  y <- matrix(NA_real_, top$n_tip, ncol(traits), dimnames = list(tree$tip.label, names(traits)))
  ix <- match(rownames(traits), tree$tip.label)
  centers <- numeric(ncol(y))
  scales <- rep(1, ncol(y))
  for (j in seq_along(traits)) {
    x <- input$x[[j]]
    if (any(!is.finite(x[!is.na(x)])) || sum(!is.na(x)) < 10 || stats::sd(x,na.rm=TRUE) <= 0) {
      stop("Need at least ten finite observations and variation in ", names(traits)[j])
    }
    if (!binary[j]) {
      centers[j] <- mean(x, na.rm = TRUE)
      scales[j] <- stats::sd(x, na.rm = TRUE)
      x <- (x - centers[j]) / scales[j]
    }
    y[ix,j] <- x
  }
  traits <- traits[match(targets,rownames(traits)),,drop=FALSE]
  rownames(traits) <- targets
  ix <- match(targets,tree$tip.label)
  if (all(binary) || !anyNA(traits)) stop("Need a continuous trait and missing cells.")
  if (!check_count(defaults$refresh_every, 0L)) {
    stop("refresh_every must be a nonnegative integer.")
  }
  if (defaults$refresh_every > 0L &&
      (defaults$covariance != "shared" || !identical(binary, c(FALSE, TRUE)))) {
    stop("Refresh requires shared covariance and two traits ordered continuous, binary.")
  }
  classic <- engine == "classic"
  analytic <- classic && summary_only && method == "fit_once"
  if (classic && (any(logcol) || ncol(y) != 2L || any(binary) ||
                  sum(colSums(is.na(y)) > 0) != 1L)) {
    stop("Classic joint REML requires two identity-scale continuous traits, ",
         "one incomplete response and a predictor observed on every tree tip.")
  }
  if (!is.null(seed)) set.seed(seed)
  start <- proc.time()[["elapsed"]]
  if (reml) {
    f <- if (method == "reml_profile") {
      .sparse_profile_draws(y, binary, top, m, ix, classic = engine == "classic")
    } else if (classic) {
      .profile_dense_reml(y, top, m, ix, method == "reml_bootstrap", analytic,
                          base = reml_base)
    } else {
      .sparse_reml_draws(y, binary, top, m, ix, verbose,
                         refit = method == "reml_bootstrap", base = reml_base)
    }
    ix <- seq_along(ix)
  } else {
    f <- .sparse_chains(y,binary,top,m,defaults$burnin,defaults$n_iter,defaults$thin,verbose,
                        defaults$cores,defaults$covariance=="separate",
                        as.integer(defaults$refresh_every))
  }
  if (summary_only && !reml && !f$converged) {
    stop("Sparse Joint chains failed diagnostics. Use multi_impute() to inspect posterior$diagnostics.")
  }
  missing <- is.na(traits)
  point <- traits
  datasets <- if (!summary_only) rep(list(traits),m)
  se <- matrix(0,nrow(traits),ncol(traits),dimnames=dimnames(traits))
  prob <- list()
  for (j in seq_along(traits)) {
    rows <- which(missing[,j])
    if (!length(rows)) next
    z <- matrix(vapply(f$draws,function(d) d[ix[rows],j],numeric(length(rows))),nrow=length(rows))
    if (binary[j]) {
      z <- 1*(z>0)
      prob[[names(traits)[j]]] <- stats::setNames(rowMeans(z),rownames(traits)[rows])
    } else {
      z <- z*scales[j]+centers[j]
      if (logcol[j]) z <- exp(z)
    }
    se[rows,j] <- if (analytic) f$sd[ix[rows], j] * scales[j] else apply(z,1,stats::sd)
    if (any(!is.finite(z)) || any(!is.finite(se[rows,j]))) stop("Non-finite predictive draws or SD.")
    decode <- function(v) {
      if (is.factor(traits[[j]])) levels(traits[[j]])[v+1L] else
        if (is.logical(traits[[j]])) as.logical(v) else v
    }
    point[[j]][rows] <- decode(if(binary[j]) 1*(rowMeans(z)>=.5) else rowMeans(z))
    if (!summary_only) for (i in seq_len(m)) datasets[[i]][[j]][rows] <- decode(z[,i])
  }
  out <- list(datasets = datasets, m = m, engine = engine, draws_method = method,
              requested_draws_method = requested_method,
              pooled_point = point, se = se, probabilities = prob, imputed_mask = missing, tree = tree)
  wall <- proc.time()[["elapsed"]] - start
  if (method == "reml_profile") {
    out$mi_workflow <- if (engine == "classic") "classic_profile_diagnostic" else "sparse_profile_diagnostic"
    out$profile <- c(f$diagnostics, list(wall_s = wall))
    class(out) <- c("pigauto_mi", "list")
  } else if (method == "fit_once") {
    out$mi_workflow <- "sparse_fit_once_diagnostic"
    out$fit_once <- list(lambda = f$lambda, binary = binary, wall_s = wall)
    class(out) <- c("pigauto_mi", "list")
  } else if (reml) {
    out$mi_workflow <- if (any(binary)) "sparse_binary_diagnostic" else "sparse_reml_bootstrap_v1"
    out$bootstrap <- list(lambda = f$lambda, refits = f$refits, binary = binary, wall_s = wall)
    class(out) <- c("pigauto_bootstrap_mi", "pigauto_mi", "list")
  } else {
    if (!f$converged) warning("Sparse Joint chains failed diagnostics. Pooling disabled. Inspect posterior$diagnostics.")
    out$mi_workflow <- if (f$converged) "pigauto_posterior_mi_v1" else "sparse_unconverged"
    out$posterior <- list(converged = f$converged, diagnostics = f$diagnostics, control = defaults,
                          acceptance = f$acceptance, wall_s = wall)
    class(out) <- c("pigauto_posterior_mi", "pigauto_mi", "list")
  }
  if (classic) {
    out$mi_workflow <- paste0("classic_", method, "_diagnostic")
    class(out) <- c("pigauto_mi", "list")
    if (analytic) out$m <- NULL
  }
  if (summary_only) {
    result <- .sparse_draw_summary(out, traits, binary)
    if (analytic) {
      result$reml_fit <- .reml_draw_source(original, tree, input$types, targets,
                                           logged, f$base, engine)
    }
    return(result)
  }
  out
}

# The same decoded samples determine the MI summary and the long point table.
.sparse_draw_summary <- function(out, traits, binary) {
  rows <- lapply(seq_along(traits), function(j) {
    nm <- names(traits)[j]
    obs <- traits[[j]]
    observed <- if (is.factor(obs)) as.integer(obs) - 1L else as.numeric(obs)
    estimate <- observed
    fill <- out$imputed_mask[, j]
    if (any(fill)) {
      estimate[fill] <- if (binary[j]) out$probabilities[[nm]] else out$pooled_point[[j]][fill]
    }
    sd <- unname(out$se[, j])
    data.frame(species = rownames(traits), trait = nm,
               type = if (binary[j]) "binary" else "continuous",
               observed = observed, estimate = estimate, variance = sd^2,
               predictive_sd = sd, status = ifelse(unname(fill), "imputed", "observed"))
  })
  list(engine = out$engine, method = "joint", draws_method = out$draws_method,
       requested_draws_method = out$requested_draws_method,
       m = out$m, completed = out$pooled_point, imputed_mask = out$imputed_mask,
       predictions = do.call(rbind, rows), diagnostics = out$profile %||% out$bootstrap %||% out$fit_once %||% out$posterior)
}
