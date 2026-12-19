args <- commandArgs(TRUE)
if (length(args) != 3L) stop("Usage: Rscript diagnose-profile-coverage.R LIBRARY OFFSET OUTPUT.csv")
library(pigauto, lib.loc = normalizePath(args[1]))
offset <- as.integer(args[2])
stopifnot(length(offset) == 1L, offset %in% seq(0L, 56L, by = 8L))

# The same Gaussian truth and response masks as in the slope study.
slope_panel <- function(i,binary,beta) {
  set.seed(760000L+i)
  n <- 150L; tree <- ape::rtree(n)
  K <- .9*cov2cor(ape::vcv(tree)[tree$tip.label,tree$tip.label])+.1*diag(n)
  L <- t(chol(K))
  z <- L%*%matrix(rnorm(n*2),n)
  x <- if(binary) as.double(z[,1]>median(z[,1])) else z[,1]
  y <- beta*x + if(binary) z[,2] else sqrt(1-beta^2)*z[,2]
  held <- sort(sample.int(n,120))
  observed <- data.frame(y=y,x=x,row.names=tree$tip.label)
  if(binary) observed$x <- factor(x,levels=0:1)
  observed$y[held] <- NA_real_
  list(tree=tree,L=L,K=K,held=held,observed=observed,x=x,y=y,beta=beta,binary=binary)
}

rows <- list()
for (panel in offset + seq_len(8L)) for (beta in c(0, .55)) {
  a <- slope_panel(panel, FALSE, beta)
  h <- a$held
  o <- setdiff(seq_along(a$y), h)
  B <- a$K[h, o, drop=FALSE] %*% solve(a$K[o, o, drop=FALSE])
  mu <- beta * a$x[h] + drop(B %*% (a$y[o] - beta * a$x[o]))
  sd <- sqrt((1-beta^2) * (diag(a$K)[h] - rowSums(B * a$K[h, o, drop=FALSE])))
  yy <- a$y[h]
  upper <- yy >= quantile(yy, .95)
  point <- suppressWarnings(impute(a$observed, a$tree, engine="sparse_joint", log_transform=FALSE))
  p <- subset(point$predictions, trait=="y")
  stopifnot(identical(p$species[h], rownames(a$observed)[h]))
  fit <- multi_impute(fit=point, draws_method="reml_profile", m=1000L,
                      seed=910000L+panel, verbose=FALSE)
  z <- vapply(fit$datasets, function(d) d$y[h], numeric(length(h)))
  score <- function(method, band) {
    covered <- yy >= band[1,] & yy <= band[2,]
    data.frame(panel,beta,method,coverage=mean(covered),upper=mean(covered[upper]),
       low_miss=mean(yy<band[1,]),high_miss=mean(yy>band[2,]),width=mean(band[2,]-band[1,]))
  }
  add <- list(score("true_model",rbind(mu-qnorm(.975)*sd,mu+qnorm(.975)*sd)),
              score("analytic",rbind(p$estimate[h]-qnorm(.975)*p$predictive_sd[h],
                                     p$estimate[h]+qnorm(.975)*p$predictive_sd[h])),
              score("profile_40_range",apply(z[,1:40],1,range)))
  for (m in c(40,200,1000)) {
    add[[length(add)+1L]] <- score(paste0("profile_",m),
      apply(z[,seq_len(m)],1,quantile,probs=c(.025,.975)))
  }
  rows <- c(rows, add)
}
write.csv(do.call(rbind, rows),args[3],row.names=FALSE)
