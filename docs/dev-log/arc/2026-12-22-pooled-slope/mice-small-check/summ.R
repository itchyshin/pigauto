options(width=200)
for (pre in c("lam0","lam09")) {
  f <- list.files("out", paste0("^",pre,"_[0-9]+\\.csv$"), full.names=TRUE); if(!length(f)) next
  x <- do.call(rbind, lapply(f, read.csv)); cat("\n==", pre, "datasets", length(unique(x$rep)), "\n")
  s <- do.call(rbind, lapply(split(x, x$method), function(d) data.frame(method=d$method[1], n=nrow(d), mean=mean(d$estimate),
     bias_pct=100*(mean(d$estimate)/0.7-1), mcse_pct=100*sd(d$estimate)/sqrt(nrow(d))/0.7, cov=mean(d$lower<=0.7&d$upper>=0.7), lambda=mean(d$lambda_hat), se_ratio=mean(d$se)/sd(d$estimate))))
  print(format(s[order(s$method),], digits=3), row.names=FALSE)
  dg <- do.call(rbind, lapply(list.files("out", paste0("^",pre,"_[0-9]+_diag\\.csv$"), full.names=TRUE), read.csv))
  cat("nearest-relative correlation of filled x (imputed tips vs their nearest observed relative)\n")
  print(format(aggregate(cbind(cor_nn,cor_nn_true)~method, dg, mean), digits=3), row.names=FALSE)
}
