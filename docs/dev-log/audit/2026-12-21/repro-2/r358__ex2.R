suppressMessages(pkgload::load_all("src", quiet=TRUE))
pdf(NULL)
scores <- data.frame(trait = rep(c("Body mass", "Wing length", "Bill depth"), each = 2), type = "continuous", metric = "rmse", method = rep(c("baseline", "pigauto"), 3), value = c(0.82, 0.63, 0.55, 0.68, 0.74, 0.60))
plot_comparison(scores)
classes <- data.frame(trait = rep(c("Diet", "Habitat"), each = 2), type = "categorical", metric = "accuracy", method = rep(c("baseline", "pigauto"), 2), value = c(0.70, 0.76, 0.81, 0.75))
combined <- rbind(scores, classes)
plot_comparison(combined, metric = "accuracy")
plot_comparison(combined)
plot_comparison(scores, methods=c("baseline","pigauto"), cex.axis=0.8)
r <- try(plot_comparison(scores, xlab="x")); 
# single-valued ties / one trait
plot_comparison(scores[1:2,])
# custom methods labels, names with 'worse' legend
cat("ok\n")
