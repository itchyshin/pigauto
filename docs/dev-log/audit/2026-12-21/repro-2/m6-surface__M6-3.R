# plot_uncertainty overlays `truth` by position, not by species name.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
pred <- list(imputed = data.frame(mass = c(10, 12, 15), row.names = c("a","b","c")),
             se = matrix(c(1, 1.5, 2), ncol = 1, dimnames = list(c("a","b","c"), "mass")))
truth_ok  <- data.frame(mass = c(10, 12, 15), row.names = c("a","b","c"))
truth_rev <- truth_ok[c("c","b","a"), , drop = FALSE]      # same data, different row order
p1 <- plot_uncertainty(pred, truth_ok,  "mass")
p2 <- plot_uncertainty(pred, truth_rev, "mass")
print(p1$layers[[3]]$data[, c("pred","truth")])
print(p2$layers[[3]]$data[, c("pred","truth")])
