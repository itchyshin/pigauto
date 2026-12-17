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

.sparse_mi <- function(traits, tree, types, logged, m, seed, control, verbose, bootstrap = FALSE) {
  top <- .sparse_tree_topology(tree)
  if (!is.data.frame(traits) || anyDuplicated(names(traits)) || ncol(traits)<2 ||
      any(!nzchar(names(traits))) || anyNA(names(traits)) ||
      !all(rownames(traits) %in% tree$tip.label) || !is.logical(logged) ||
      length(logged)!=1L || is.na(logged)) {
    stop("Supply at least two named traits, one row per species on the tree, and logical log_transform.")
  }
  if (!is.null(types) && (!is.character(types) || is.null(names(types)) ||
      anyDuplicated(names(types)) || !all(names(types) %in% names(traits)) ||
      !all(types %in% c("continuous","binary")))) stop("Declare continuous or binary traits by name.")
  check_count <- function(x,lo) is.numeric(x) && length(x)==1L && is.finite(x) &&
    x>=lo && x<=.Machine$integer.max && x==floor(x)
  defaults <- list(n_iter=6000L,burnin=1000L,thin=1L,cores=1L,covariance="shared",targets=NULL,refresh_every=0L)
  if (!is.list(control) || (length(control)>0L && (is.null(names(control)) ||
      anyDuplicated(names(control)) || !all(names(control) %in% names(defaults))))) {
    stop("Sparse Joint accepts n_iter, burnin, thin, cores, covariance, targets and refresh_every in posterior_control.")
  }
  if (bootstrap && any(names(control) != "targets")) {
    stop("Only targets is accepted in posterior_control for reml_bootstrap.")
  }
  defaults[names(control)] <- control
  if (!check_count(defaults$cores,1) || defaults$cores>4 ||
      !is.character(defaults$covariance) || length(defaults$covariance)!=1 ||
      !defaults$covariance %in% c("shared","separate")) stop("Use cores 1 to 4 and shared or separate covariance.")
  targets <- .sparse_targets(defaults$targets, traits, tree)
  if (bootstrap && !check_count(m,4)) stop("Require integer m >= 4.")
  if (!bootstrap && (!check_count(m,4) || !check_count(defaults$n_iter,20) ||
      !check_count(defaults$burnin,1) || !check_count(defaults$thin,1) ||
      defaults$burnin+as.double(defaults$n_iter)*defaults$thin>.Machine$integer.max ||
      m>4*defaults$n_iter)) stop("Require m >= 4, m <= 4*n_iter and valid integer chain lengths.")
  m <- as.integer(m)
  binary <- logcol <- logical(ncol(traits))
  y <- matrix(NA_real_,top$n_tip,ncol(traits),dimnames=list(tree$tip.label,names(traits)))
  ix <- match(rownames(traits),tree$tip.label)
  centers <- numeric(ncol(y))
  scales <- rep(1,ncol(y))
  for (j in seq_along(traits)) {
    x <- traits[[j]]
    nm <- names(traits)[j]
    binary[j] <- if(nm %in% names(types)) types[[nm]]=="binary" else is.logical(x) || is.factor(x)
    if (binary[j]) {
      if (is.factor(x) && !is.ordered(x) && nlevels(x)==2L) x <- as.integer(x)-1L
      if (!(is.logical(x) || is.numeric(x)) || is.object(x) ||
          !all(x[!is.na(x)] %in% 0:1)) stop("Expected two binary states in ",nm)
    } else if (!is.numeric(x) || is.object(x) || (is.integer(x) && !nm %in% names(types))) {
      stop("Declare integer measurements continuous or binary in trait_types.")
    }
    if (is.matrix(x) || any(!is.finite(x[!is.na(x)])) || sum(!is.na(x))<10 ||
        stats::sd(x,na.rm=TRUE)<=0) stop("Need at least ten finite observations and variation in ",nm)
    if (!binary[j]) {
      logcol[j] <- logged && all(x>0,na.rm=TRUE)
      if (logcol[j]) x <- log(x)
      centers[j] <- mean(x,na.rm=TRUE)
      scales[j] <- stats::sd(x,na.rm=TRUE)
      x <- (x-centers[j])/scales[j]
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
  if (!is.null(seed)) set.seed(seed)
  start <- proc.time()[["elapsed"]]
  if (bootstrap) {
    f <- .sparse_bootstrap(y, binary, top, m, ix, verbose)
    ix <- seq_along(ix)
  } else {
    f <- .sparse_chains(y,binary,top,m,defaults$burnin,defaults$n_iter,defaults$thin,verbose,
                        defaults$cores,defaults$covariance=="separate",
                        as.integer(defaults$refresh_every))
  }
  missing <- is.na(traits)
  point <- traits
  datasets <- rep(list(traits),m)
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
    se[rows,j] <- apply(z,1,stats::sd)
    if (any(!is.finite(z)) || any(!is.finite(se[rows,j]))) stop("Non-finite predictive draws or SD.")
    decode <- function(v) {
      if (is.factor(traits[[j]])) levels(traits[[j]])[v+1L] else
        if (is.logical(traits[[j]])) as.logical(v) else v
    }
    point[[j]][rows] <- decode(if(binary[j]) 1*(rowMeans(z)>=.5) else rowMeans(z))
    for (i in seq_len(m)) datasets[[i]][[j]][rows] <- decode(z[,i])
  }
  if (bootstrap) {
    return(structure(list(
      datasets = datasets, m = m, engine = "sparse_joint", draws_method = "reml_bootstrap",
      pooled_point = point, se = se, probabilities = prob, imputed_mask = missing, tree = tree,
      mi_workflow = if (any(binary)) "sparse_binary_diagnostic" else "sparse_reml_bootstrap_v1",
      bootstrap = list(lambda = f$lambda, refits = f$refits, binary = binary,
                       wall_s = proc.time()[["elapsed"]] - start)),
      class = c("pigauto_bootstrap_mi", "pigauto_mi", "list")))
  }
  if (!f$converged) warning("Sparse Joint chains failed diagnostics. Pooling disabled. Inspect posterior$diagnostics.")
  structure(list(datasets=datasets,m=m,engine="sparse_joint",draws_method="posterior",
    pooled_point=point,se=se,probabilities=prob,imputed_mask=missing,tree=tree,
    mi_workflow=if(f$converged) "pigauto_posterior_mi_v1" else "sparse_unconverged",
    posterior=list(converged=f$converged,diagnostics=f$diagnostics,control=defaults,
                   acceptance=f$acceptance,wall_s=proc.time()[["elapsed"]]-start)),
    class=c("pigauto_posterior_mi","pigauto_mi","list"))
}
