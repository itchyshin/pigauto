test_that("Sparse summaries and completed draws agree on the original scale", {
  set.seed(808)
  tree <- ape::rtree(90)
  x <- data.frame(size=exp(rnorm(90)), state=factor(rep(c("no","yes"),45)),
                  row.names=rev(tree$tip.label))
  x$size[1:16] <- NA
  x$state[9:25] <- NA
  ids <- rownames(x)[c(30,11,1,20,2)]
  before <- .Random.seed
  for (method in c("posterior", "reml_bootstrap")) {
    args <- list(traits=x, tree=tree, targets=ids, engine="sparse_joint",
                 draws_method=method, m=20L, seed=123L, verbose=FALSE)
    if (method == "posterior") args$posterior_control <- list(n_iter=4000L, burnin=400L)
    mi <- do.call(multi_impute, args)
    fit <- do.call(impute, args)
    expect_identical(.Random.seed, before)
    expect_identical(completed_data(fit), mi$pooled_point)
    expect_identical(fit$imputed_mask, mi$imputed_mask)
    expect_identical(rownames(fit$completed), ids)
    expect_null(fit$datasets)
    expect_identical(fit$draws_method, method)
    p <- fit$predictions
    expect_equal(p$predictive_sd, as.vector(mi$se))
    expect_equal(p$variance, p$predictive_sd^2)
    expect_equal(p$estimate[p$status=="observed"], p$observed[p$status=="observed"])
    for (j in seq_along(x)) {
      z <- vapply(mi$datasets, function(d) {
        y <- d[[j]]
        if (is.factor(y)) as.integer(y)-1L else y
      }, numeric(length(ids)))
      rows <- p$trait==names(x)[j]
      expect_equal(p$estimate[rows], rowMeans(z), ignore_attr=TRUE)
      expect_equal(p$predictive_sd[rows], apply(z,1,sd), ignore_attr=TRUE)
    }
  }
})

test_that("fit-once draws retain measured values and cannot be pooled", {
  set.seed(19)
  tree <- ape::rtree(60)
  x <- data.frame(y=rnorm(60), b=rep(c(TRUE,FALSE),30), row.names=tree$tip.label)
  x$y[1:10] <- NA
  x$b[4:12] <- NA
  args <- list(traits=x, tree=tree, engine="sparse_joint", draws_method="fit_once")
  point <- do.call(impute,args)
  automatic <- impute(x, tree, engine = "sparse_joint")
  expect_identical(point$requested_draws_method, "fit_once")
  expect_identical(automatic$requested_draws_method, "auto")
  expect_identical(point$draws_method, "fit_once")
  expect_identical(automatic$draws_method, "fit_once")
  fields <- setdiff(names(point), "requested_draws_method")
  expect_identical(point[fields], automatic[fields])
  f <- do.call(multi_impute,c(args,list(seed=417L,m=1000L,verbose=FALSE)))
  expect_output(print(f),"prediction only")
  expect_error(with_imputations(f,identity),"prediction only")
  expect_equal(f$fit_once$lambda,point$diagnostics$y$parameters$lambda)
  expect_true(all(vapply(f$datasets,function(d) identical(d$y[11:60],x$y[11:60]) &&
    identical(d$b[-(4:12)],x$b[-(4:12)]),TRUE)))
  p <- point$predictions
  expect_lt(max(abs(f$pooled_point$y[1:10]-p$estimate[1:10])/p$predictive_sd[1:10]),.15)
  expect_lt(max(abs(f$probabilities$b-p$estimate[60+(4:12)])),.08)
  expect_error(do.call(impute,c(args,list(m=20L))),"Analytic")
  expect_error(do.call(multi_impute,c(args,list(posterior_control=list(n_iter=20)))),"targets")
  expect_error(do.call(multi_impute,c(args,list(targets=rownames(x),
    posterior_control=list(targets=rownames(x))))),"only once")
  expect_error(multi_impute(x,tree,draws_method="fit_once"),"sparse_joint")
  expect_error(impute(x,tree,draws_method="posterior"),"sparse_joint")
  expect_error(impute(x,tree,engine="sparse_joint",draws_method="posterior",
    posterior_control=list(n_iter=20L,burnin=10L),m=4L,verbose=FALSE),"failed diagnostics")
})
