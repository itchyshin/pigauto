for (dr in commandArgs(TRUE)) { r <- lapply(list.files(dr, full.names=TRUE), readRDS); bad <- sapply(r, function(x) !is.null(x$err)); if (any(bad)) { cat("errors", sum(bad), "\n"); print(r[[which(bad)[1]]]) }; r <- r[!bad]
  key <- sapply(r, function(x) paste(x$trait, x$pattern, x$frac))
  for (k in unique(key)) { A <- do.call(rbind, lapply(r[key==k], function(x) x$acc)); df <- A - A[,"pigauto"]; cat("\n##", dr, k, "sets", nrow(A), "\n")
    print(data.frame(acc=round(100*colMeans(A),1), minus_pig=round(100*colMeans(df),1), mcse=round(100*apply(df,2,sd)/sqrt(nrow(A)),1)))
    mp <- unlist(lapply(r[key==k], `[[`, "maxp")); ok <- unlist(lapply(r[key==k], `[[`, "ok")); b <- cut(mp, c(0,.5,.7,.9,1)); cat("calibration bins: n, mean said, right\n"); print(round(cbind(n=tabulate(b,4), said=tapply(mp,b,mean), right=tapply(ok,b,mean)),3)) } }
