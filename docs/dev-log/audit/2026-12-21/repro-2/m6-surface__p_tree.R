suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(1); tr <- ape::rtree(6)
f <- tempfile(fileext=".nex"); ape::write.nexus(tr, file=f)
r <- tryCatch(read_tree(f), error=function(e) e)
print(class(r)); if (inherits(r,"phylo")) print(all.equal(r$tip.label, tr$tip.label))
# nexus with translate and 2 trees
f2 <- tempfile(fileext=".nex"); ape::write.nexus(c(tr, ape::rtree(6)), file=f2)
r2 <- tryCatch(read_tree(f2), error=function(e) e); print(class(r2))
