test_that("tree REML agrees with dense likelihood, scores and universal kriging", {
  for (k in c(2L,4L)) {
    set.seed(8490+k)
    n <- 24
    tree <- ape::rtree(n)
    top <- .sparse_tree_topology(tree)
    y <- matrix(rnorm(n*k),n,k)
    y[sample(length(y),floor(length(y)*.42))] <- NA
    y[1:6,] <- NA
    o <- which(!is.na(y))
    m <- which(is.na(y))
    X <- kronecker(diag(k),matrix(1,n,1))
    R <- cov2cor(ape::vcv(top$tree)[tree$tip.label,tree$tip.label])
    A <- t(chol(.45^abs(outer(1:k,1:k,"-"))))
    j <- lower.tri(A,diag=TRUE)
    theta <- c(A[j],.76)
    dense <- function(x) {
      A[j] <- x[-length(x)]
      lambda <- tail(x,1)
      C <- kronecker(tcrossprod(A),lambda*R+(1-lambda)*diag(n))
      W <- solve(C[o,o])
      V <- solve(crossprod(X[o,],W %*% X[o,]))
      b <- V %*% crossprod(X[o,],W %*% y[o])
      r <- y[o]-X[o,] %*% b
      T <- C[m,o] %*% W
      D <- X[m,]-T %*% X[o,]
      ld <- function(Z) as.numeric(determinant(Z,logarithm=TRUE)$modulus)
      list(nll=drop(.5*(ld(C[o,o])-ld(V)+crossprod(r,W %*% r)+(length(o)-k)*log(2*pi))),
           mu=drop(X[m,] %*% b+T %*% r),
           var=diag(C[m,m]-T %*% C[o,m]+D %*% V %*% t(D)))
    }
    ref <- dense(theta)
    step <- diag(length(theta))*1e-5
    grad <- apply(step,2,function(h)(dense(theta+h)$nll-dense(theta-h)$nll)/2e-5)
    for (want in c(FALSE,TRUE)) {
      fit <- tree_reml_cpp(y,A,top$parent,top$child,top$edge_length,top$sqrt_depth,.76,want)
      expect_equal(fit$nll,ref$nll,tolerance=1e-8)
      expect_equal(c(fit$grad[j],fit$lambda_grad),grad,tolerance=1e-6)
      if (want) {
        expect_equal(fit$mu[m],ref$mu,tolerance=1e-8)
        expect_equal(fit$var[m],ref$var,tolerance=1e-8)
        expect_identical(fit$mu[o],y[o])
      }
    }
  }
})
