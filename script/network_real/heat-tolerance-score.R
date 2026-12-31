f <- list.files("ctmax", "^j", full.names = TRUE); L <- lapply(f, readRDS); D <- do.call(rbind, lapply(L, `[[`, "d")); cat("fits", length(L), "\n")
print(table(unlist(lapply(L, function(x) paste(x$job$arm, "|", substr(x$msg, 1, 110))))))
S <- data.frame(do.call(rbind, lapply(L, `[[`, "job")), sec = sapply(L, `[[`, "sec")); print(aggregate(sec ~ arm + split, S, median))
A <- aggregate(pred ~ arm + split + row + species + y, D[grepl("network", D$arm), ], mean); A$arm <- paste(A$arm, "mean of 3"); A$seed <- 0
B <- rbind(D[c("arm", "split", "row", "species", "y", "pred", "seed")], A[c("arm", "split", "row", "species", "y", "pred", "seed")])
one <- function(x) { e <- (x$pred - x$y)^2; c(rows = nrow(x), rmse = sqrt(mean(e)), by_species = sqrt(mean(tapply(e, as.character(x$species), mean)))) }
n <- table(D$species[D$arm == "default" & D$split == "rows"]); B$single <- n[as.character(B$species)] == 1
R <- do.call(rbind, by(B, B[c("arm", "seed", "split")], function(x) data.frame(x[1, c("split", "arm", "seed")], t(one(x)), alone = one(x[x$single, ])[["rmse"]]))); print(R[order(R$split, R$arm), ], digits = 4, row.names = FALSE)
D$cov <- D$y >= D$lo & D$y <= D$up; D$w <- D$up - D$lo; print(aggregate(cbind(cov, w) ~ arm + split, D, mean), digits = 3)
