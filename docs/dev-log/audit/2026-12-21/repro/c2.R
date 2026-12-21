suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(404); tr <- ape::rtree(34)
P <- matrix(rgamma(34*4, 2), 34); P <- P / rowSums(P)
df <- data.frame(x = rnorm(34), p1 = P[,1], p2 = P[,2], p3 = P[,3], p4 = P[,4], row.names = tr$tip.label)
df$p2[5] <- NA                       # one of four missing
df[9, c("p1","p3")] <- NA            # two of four missing
df[12, c("p1","p2","p3","p4")] <- NA # fully missing
r <- suppressWarnings(impute(df, tr, multi_proportion_groups = list(comp = c("p1","p2","p3","p4")), verbose = FALSE, seed = 8))
cc <- c("p1","p2","p3","p4")
print(round(cbind(rowsum = rowSums(r$completed[c(5,9,12), cc])), 4))
print(r$imputed_mask[c(5,9,12), cc])
cat("observed p1,p3,p4 at row 5 kept unchanged:", isTRUE(all.equal(unlist(r$completed[5, c("p1","p3","p4")]), unlist(df[5, c("p1","p3","p4")]), check.attributes=FALSE)), "\n")
