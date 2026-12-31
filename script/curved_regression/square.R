# Slope of a squared term after multi_impute(): as now, and with the square given as a trait of its own ("just another variable"). 100 tables, 200 species, 30% gaps.
suppressMessages(library(pigauto)); library(parallel)
one <- function(i) tryCatch({ set.seed(i); tr <- ape::rcoal(200); R <- .6 * ape::vcv(tr, corr = TRUE); diag(R) <- 1; C <- t(chol(R)); x <- drop(C %*% rnorm(200)); y <- .5 * x + .5 * x^2 + .6 * drop(C %*% rnorm(200))
  o <- NULL; W <- solve(R); V <- function(d, l) { M <- cbind(1, d$x, d$x2); A <- solve(t(M) %*% W %*% M); b <- A %*% t(M) %*% W %*% d$y; e <- d$y - M %*% b; c(b[2], b[3], sqrt(A[3, 3] * drop(t(e) %*% W %*% e) / 197)) }
  for (k in c("y", "x", "x_depends_on_y")) { d <- data.frame(x, y, row.names = tr$tip.label); h <- if (k == "x_depends_on_y") order(-y + rnorm(200))[1:60] else sample(200, 60); if (k == "y") d$y[h] <- NA else d$x[h] <- NA
    f <- V(data.frame(x, y, x2 = x^2)); o <- rbind(o, data.frame(gaps = k, way = "full data", slope = f[1], square = f[2], covered = abs(f[2] - .5) < 1.97 * f[3]))
    for (w in c("now", "square")) { g <- d; if (w == "square") g$x2 <- g$x^2
      m <- suppressWarnings(suppressMessages(multi_impute(g, tr, m = 20L, seed = i, log_transform = FALSE, verbose = FALSE)))
      e <- sapply(m$datasets, function(z) { if (is.null(z$x2)) z$x2 <- z$x^2; z$sp <- rownames(z); V(z) }); q <- mean(e[2, ]); T <- mean(e[3, ]^2) + 1.05 * var(e[2, ])
      o <- rbind(o, data.frame(gaps = k, way = w, slope = mean(e[1, ]), square = q, covered = abs(q - .5) < 1.98 * sqrt(T))) } }; o }, error = function(e) { message(i, " ", conditionMessage(e)); NULL })
r <- mclapply(1:100, one, mc.cores = 12, mc.preschedule = FALSE); r <- do.call(rbind, r[vapply(r, is.data.frame, NA)]); cat("tables", nrow(r) / 9, "(truth 0.5 and 0.5)\n"); print(aggregate(cbind(slope, square, covered) ~ way + gaps, r, mean), digits = 3)
print(aggregate(square ~ way + gaps, r, function(v) sd(v) / sqrt(length(v))), digits = 2)
