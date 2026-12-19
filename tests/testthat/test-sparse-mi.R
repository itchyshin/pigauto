test_that("star-tree joint predictive draws agree with conjugate moments", {
  set.seed(905)
  tree <- ape::stree(32)
  tree$edge.length <- rep(1,32)
  top <- .sparse_tree_topology(tree)
  y <- matrix(rnorm(64),32,2)
  y[,2] <- y[,2]+.8*y[,1]
  y[31:32,] <- NA
  a <- y[1:30,]
  # 30 independent measurements, flat intercept, IW(I,4) prior.
  expected <- (diag(2)+crossprod(scale(a,scale=FALSE)))/30
  f <- tree_draws_cpp(y,c(0L,0L),top$parent,top$child,top$edge_length,
    top$sqrt_depth,40L,8000L,1L,1:8000,.5)
  z <- t(vapply(f$draws,function(m)m[31,],numeric(2)))
  expect_lt(max(abs(colMeans(z)-colMeans(a))),.06)
  expect_lt(max(abs(cov(z)-expected*31/30)),.1)
  expect_true(all(vapply(f$draws,function(m) identical(m[1:30,],a),TRUE)))
})

test_that("Sparse Joint MI retains types and observations, and pools only after checks", {
  set.seed(808)
  tree <- ape::rtree(90)
  x <- data.frame(size=exp(rnorm(90)),state=factor(rep(c("no","yes"),45)),
                  row.names=rev(tree$tip.label))
  x$size[1:16] <- NA
  x$state[9:25] <- NA
  run <- function(n) suppressWarnings(multi_impute(x,tree,engine="sparse_joint",draws_method="posterior",
    seed=123,m=20L,verbose=FALSE,posterior_control=list(n_iter=n,burnin=400L)))
  short <- run(25L)
  expect_false(short$posterior$converged)
  expect_error(with_imputations(short,identity))
  f <- run(4000L)
  expect_true(f$posterior$converged)
  expect_length(f$datasets,20)
  expect_true(all(vapply(f$datasets,function(d) {
    identical(rownames(d),rownames(x)) && !anyNA(d) && all(d$size>0) &&
      identical(d$size[17:90],x$size[17:90]) &&
      identical(d$state[-(9:25)],x$state[-(9:25)])
  },TRUE)))
  expect_equal(unname(f$se[1,1]),sd(vapply(f$datasets,function(d)d$size[1],0)))
  expect_true(all(f$probabilities$state %in% (0:20/20)))
  fits <- with_imputations(f,function(d) lm(log(size)~state,d))
  expect_true(all(is.finite(pool_mi(fits)$std.error)))
  expect_error(multi_impute(x,tree,engine="sparse_joint",draws_method="posterior",gnn=TRUE),"without GNN")
  expect_error(multi_impute(x,tree,engine="sparse_joint",draws_method="posterior",posterior_control=list(foo=1)),"n_iter")
})

test_that("target-only MI includes tree-only tips and respects observed binary states", {
  set.seed(16)
  tree <- ape::rtree(40)
  x <- data.frame(a=rnorm(39), state=rep(c(TRUE,FALSE),length.out=39),
                  row.names=tree$tip.label[-40])
  target <- tree$tip.label[c(40,1,39)]
  for (model in c("shared","separate")) {
    fit <- suppressWarnings(multi_impute(x,tree,m=8,engine="sparse_joint",draws_method="posterior",seed=7,
      verbose=FALSE,posterior_control=list(targets=target,n_iter=30,burnin=10,covariance=model)))
    expect_identical(rownames(fit$pooled_point),target)
    expect_identical(fit$pooled_point[2:3,],x[c(1,39),])
    expect_true(all(vapply(fit$datasets,function(d) !anyNA(d) && is.logical(d$state),TRUE)))
    expect_false(fit$posterior$converged)
  }
})
