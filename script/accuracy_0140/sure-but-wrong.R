library(pigauto); data(avonet300, tree300); rownames(avonet300) <- avonet300$Species_Key
r <- lapply(c(list.files("racc-out-small-0.4-groups", full.names = TRUE), list.files("racc-out-small-0.1-groups", full.names = TRUE)), readRDS); r <- Filter(function(x) is.null(x$err) && x$trait == "Trophic.Level", r)
d <- do.call(rbind, lapply(r, function(x) data.frame(frac = x$frac, seed = x$seed, sp = names(x$maxp), p = x$maxp, ok = x$ok)))
h <- d[d$p > .9, ]; h$fam <- avonet300[h$sp, "Family1"]; if (is.null(h$fam)) print(names(avonet300)); h$class <- avonet300[h$sp, "Trophic.Level"]
print(sort(table(h$sp[!h$ok]), decreasing = TRUE)[1:25]); cat("distinct wrong species", length(unique(h$sp[!h$ok])), "sets", length(unique(paste(h$frac, h$seed)[!h$ok])), "of", length(r), "\n"); print(table(h$class, h$ok))
w <- unique(h$sp[!h$ok]); m <- ape::getMRCA(tree300, w); cat("tips under their common ancestor", if (length(m)) length(ape::extract.clade(tree300, m)$tip.label), "wrong", length(w), "\n")
print(avonet300[head(w, 12), c("Mass", "Beak.Length_Culmen", "Tarsus.Length", "Wing.Length", "Trophic.Level", "Primary.Lifestyle", "Migration")])
print(table(avonet300$Trophic.Level)); D <- ape::cophenetic.phylo(tree300); hd <- max(D); cat("right by dist? median dist to nearest other-tip outside clade", median(apply(D[w, setdiff(rownames(D), w)], 1, min)) / hd, "\n")
hb <- setdiff(w, "Balearica_pavonina"); q <- d[d$sp %in% hb, ]; cat("hummingbird gaps", nrow(q), "above 0.9:", sum(q$p > .9), "right", sum(q$ok), "\n"); n <- table(paste(q$frac, q$seed)); print(table(n)); print(tapply(q$p > .9, unname(n[paste(q$frac, q$seed)]), mean))
