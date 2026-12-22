# Verify M6-3 in a realistic workflow: impute() returns predictions in tree-tip order;
# the user's truth data.frame is in input order, so plot_uncertainty() pairs the wrong species.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(4242); tr <- ape::rcoal(30)
truth <- data.frame(body = as.numeric(ape::rTraitCont(tr, sigma = 1)) + 5, row.names = tr$tip.label)
truth <- truth[order(rownames(truth)), , drop = FALSE]     # alphabetical input order (not tip order)
obs <- truth; obs$body[c(3, 8, 15, 22)] <- NA
res <- suppressWarnings(suppressMessages(impute(obs, tr, gnn = FALSE, verbose = FALSE, seed = 9L)))
cat("prediction row order equals input order:", identical(rownames(res$prediction$imputed), rownames(obs)), "\n")
p <- plot_uncertainty(res, truth = truth, trait_name = "body")
d <- p$layers[[3]]$data
sp_sorted <- rownames(res$prediction$imputed)[order(res$prediction$imputed$body)]
right <- truth[sp_sorted, "body"]
cat("overlay truth == truth of the plotted species:", isTRUE(all.equal(d$truth, right[is.finite(right)])), "\n")
cat("cor(pred, overlaid truth) =", round(cor(d$pred, d$truth), 3),
    "  cor(pred, correctly aligned truth) =", round(cor(d$pred, right), 3), "\n")
