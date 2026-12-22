suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(5); tree <- ape::rtree(60)
df <- cbind(simulate_binary_traits(tree, 1), simulate_ordinal_traits(tree, 1), simulate_zi_count_traits(tree, 1),
            simulate_proportion_traits(tree, 1), simulate_categorical_traits(tree,1))
mp <- simulate_multi_proportion_traits(tree, K = 3); names(mp) <- paste0("mp", 1:3)
df <- cbind(df, mp)
pd <- preprocess_traits(df, tree, trait_types = c(zi1 = "zi_count", prop1 = "proportion"),
                        multi_proportion_groups = list(comp = names(mp)))
spl <- make_missing_splits(pd$X_scaled, missing_frac = 0.3, seed = 2, trait_map = pd$trait_map)
fit <- suppressWarnings(fit_pigauto(pd, tree, splits = spl, gnn = FALSE, verbose = FALSE, seed = 1))
ev <- evaluate(fit); ev <- ev[ev$method == "pigauto" & ev$metric != "conformal_coverage_95" & !grepl("^accuracy_", ev$metric), ]
pr <- predict(fit, return_se = TRUE, evaluation = TRUE)
ei <- evaluate_imputation(pr, pd$X_scaled, spl); ei <- ei[ei$split == "test", ]
long <- do.call(rbind, lapply(seq_len(nrow(ei)), function(i) { r <- ei[i,]; m <- names(r)[sapply(r, is.numeric) & !is.na(r) & !names(r) %in% "n"]; data.frame(trait=r$trait, metric=m, value=unlist(r[m]), n=r$n) }))
mm <- merge(ev, long, by = c("trait","metric"), suffixes = c(".eval",".ei"))
mm$diff <- mm$value.eval - mm$value.ei
print(mm[, c("trait","metric","value.eval","value.ei","n_test","n","diff")])
