suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(1)
iid <- matrix(rnorm(4000), 1000, 4)
cat("iid: rhat", .mip_rhat(iid), " ess", .mip_ess_bulk(iid), "\n")
ar <- sapply(1:4, function(i) as.numeric(arima.sim(list(ar=0.9), 1000)))
cat("ar0.9: rhat", .mip_rhat(ar), " ess", .mip_ess_bulk(ar), " (theory ~", 4000*(1-.9)/(1+.9), ")\n")
# offset chains
off <- iid; off[,1] <- off[,1] + 3
cat("shifted chain: rhat", .mip_rhat(off), "\n")
# odd n
cat("odd n rhat", .mip_rhat(iid[1:999,]), " ess", .mip_ess_bulk(iid[1:999,]), "\n")
# single chain
cat("1 chain rhat", .mip_rhat(iid[,1,drop=FALSE]), " ess", .mip_ess_bulk(iid[,1,drop=FALSE]), "\n")
if (requireNamespace("posterior", quietly=TRUE)) { cat("posterior pkg: rhat", posterior::rhat(iid), " ess", posterior::ess_bulk(iid), " ar:", posterior::rhat(ar), posterior::ess_bulk(ar), "\n") }
