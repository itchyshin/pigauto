suppressMessages(pkgload::load_all("src", quiet=TRUE))
data(avonet300, tree300)
tr <- ape::keep.tip(tree300, tree300$tip.label[1:40])
tr2 <- ape::rotateConstr(tr, rev(tr$tip.label)) 
tr2 <- ape::keep.tip(tr, rev(tr$tip.label)) # reorders tips
print(identical(tr$tip.label, tr2$tip.label))
df <- avonet300[match(tr$tip.label, avonet300$Species_Key), c("Mass","Wing.Length")]; rownames(df)<-tr$tip.label
df$Mass[c(3,10,20)] <- NA
trees <- structure(list(tr, tr2), class="multiPhylo")
a <- suppressWarnings(multi_impute_trees(df, trees, m_per_tree=1L, share_gnn=FALSE, gnn=FALSE, seed=1L, verbose=FALSE))
b <- suppressWarnings(multi_impute_trees(df, trees, m_per_tree=1L, share_gnn=TRUE, gnn=FALSE, seed=1L, verbose=FALSE))
for (i in 1:2) print(cbind(a=a$datasets[[i]]$Mass[c(3,10,20)], b=b$datasets[[i]]$Mass[c(3,10,20)]))
