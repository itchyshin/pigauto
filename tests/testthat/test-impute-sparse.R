test_that("sparse output matches requested species and retains observations", {
  set.seed(83)
  tree <- ape::rtree(80)
  x <- data.frame(size = rnorm(80), state = factor(rep(c("no", "yes"), 40)),
                  row.names = tree$tip.label)
  x[1:10, ] <- NA
  types <- c(size = "continuous", state = "binary")
  target <- c(rownames(x)[c(4, 6, 17, 20)], "outside")
  fit <- impute_sparse(x[sample.int(80), ], tree, types, target)
  full <- impute_sparse(x, tree, types)
  expect_identical(rownames(fit$completed), target)
  expect_identical(fit$completed[1:4, ], full$completed[target[1:4], ])
  expect_identical(fit$completed[3:4, ], x[c(17, 20), ])
  expect_identical(levels(fit$completed$state), levels(x$state))
  expect_true(all(is.na(fit$completed[5, ])))
  p <- fit$predictions
  expect_true(all(p$status[p$species == "outside"] == "target_not_in_tree"))
  expect_true(all(is.finite(p$predictive_sd[p$status == "imputed"])))
  expect_false(anyNA(full$completed))
  expect_error(impute_sparse(x, tree, c(state = "categorical")), "Declare")
  expect_error(impute_sparse(x, tree, types, rep("a", 2)), "distinct")
})

test_that("joint sparse predictions agree with the fitted exact latent model", {
  set.seed(64019)
  tree <- ape::rtree(100)
  x <- data.frame(size = rnorm(100), state = factor(rep(c("no","yes"), 50)),
                  row.names = tree$tip.label)
  x$size[1:25] <- NA
  x$state[15:36] <- NA
  types <- c(size = "continuous", state = "binary")
  fast <- impute_sparse(x[sample.int(100), ], tree, types, rownames(x), method = "joint")
  expect_identical(rownames(fast$completed), rownames(x))
  expect_identical(fast$completed[37:100, ], x[37:100, ])
  L <- scale(cbind(x$size, as.numeric(x$state)))
  ref <- .tree_reml(L, .sparse_tree_topology(tree))
  p <- split(fast$predictions, fast$predictions$trait)
  a <- 1:25
  b <- 15:36
  expect_equal(p$size$estimate[a], ref$mu[a,1] * sd(x$size, na.rm=TRUE) +
                 mean(x$size, na.rm=TRUE), tolerance = 1e-6)
  expect_equal(p$size$predictive_sd[a], sqrt(ref$var[a,1]) *
                 sd(x$size, na.rm=TRUE), tolerance = 1e-6)
  prob <- .tree_binary_probability(ref$mu[b,2], ref$var[b,2], ref$beta[2],
                                   ref$Sigma[2,2], mean(x$state=="yes",na.rm=TRUE))
  expect_equal(p$state$estimate[b], unname(prob), tolerance = 1e-6)
  x$size <- 1
  expect_error(impute_sparse(x, tree, types, method = "joint"), "variation")
})

test_that("impute selects Sparse Joint explicitly and keeps the estimate on the input scale", {
  set.seed(701)
  tree <- ape::rtree(60)
  x <- data.frame(y = exp(rnorm(60)), state = rep(c(TRUE,FALSE),30), row.names=tree$tip.label)
  x$y[1:5] <- NA
  x$state[5:8] <- NA
  ids <- c(tree$tip.label[c(5,1,10,6)],"outside")
  f <- impute(x, tree, engine="sparse_joint", targets=ids)
  z <- impute(transform(x, y=log(y)), tree, engine="sparse_joint",
              targets=ids, log_transform=FALSE)
  expect_identical(f$engine,"sparse_joint")
  expect_identical(rownames(f$completed),ids)
  expect_identical(f$completed[3,], x[10,])
  expect_identical(f$imputed_mask[,1],setNames(c(TRUE,TRUE,FALSE,FALSE,FALSE),ids))
  expect_true(is.logical(f$completed$state))
  expect_equal(f$completed$y[1:2],exp(z$completed$y[1:2]))
  v <- z$predictions$variance[1:2]
  expect_equal(f$predictions$predictive_sd[1:2],exp(z$completed$y[1:2]+v/2)*sqrt(expm1(v)))
  expect_error(impute(x,tree,engine="sparse_joint",gnn=TRUE),"baseline")
  expect_error(impute(x,tree,engine="sparse_joint",epochs=2),"epochs")
  expect_error(impute(x,tree,targets=ids),"targets")
  expect_error(impute(x,tree,engine="sparse_joint",trait_types=c(y="ordinal")),"continuous")
})
