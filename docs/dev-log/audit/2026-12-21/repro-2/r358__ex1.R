suppressMessages(pkgload::load_all("src", quiet=TRUE))
data(avonet300, trees300)
tree_sample <- trees300[1:3]
species <- Reduce(intersect, lapply(tree_sample, function(tree) tree$tip.label))
bird <- intersect("Nothoprocta_pentlandii", species)
print(bird)
species <- c(bird, head(setdiff(species, bird), 59L))
tree_sample <- lapply(tree_sample, ape::keep.tip, tip = species)
print(class(tree_sample))
traits <- avonet300[match(species, avonet300$Species_Key), "Mass", drop = FALSE]
rownames(traits) <- species
measured_g <- traits[bird, "Mass"]
traits[bird, "Mass"] <- NA_real_
mi <- multi_impute_trees(traits, tree_sample, m_per_tree = 1L, share_gnn = FALSE, gnn = FALSE, seed = 7L, verbose = FALSE)
predicted_g <- vapply(mi$datasets, function(d) d[bird, "Mass"], numeric(1))
print(data.frame(tree = mi$tree_index, predicted_g = round(predicted_g, 1), measured_g = measured_g))
print(range(predicted_g))
