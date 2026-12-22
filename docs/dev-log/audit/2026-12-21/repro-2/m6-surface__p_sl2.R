suppressMessages(pkgload::load_all(".", quiet = TRUE))
data(avonet300, tree300)
tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(30L)])
traits <- avonet300[match(tree$tip.label, avonet300$Species_Key), c("Mass","Wing.Length"), drop=FALSE]
rownames(traits) <- tree$tip.label; traits$Mass[1:3] <- NA
res <- impute(traits, tree, epochs = 5L, verbose = FALSE, gnn = TRUE)
p <- tempfile(); suppressMessages(save_pigauto(res$fit, p)); f2 <- load_pigauto(p)
a <- predict(res$fit); b <- predict(f2)
cat("equal:", isTRUE(all.equal(a$imputed, b$imputed)), "\n")
print(max(abs(as.matrix(a$imputed) - as.matrix(b$imputed))))
