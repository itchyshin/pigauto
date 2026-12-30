# Rscript ru.R <library> <species> <case> <first> <last>: do 95% limits from Rubin's rules hold the true slope?  y = 0.5 x + 0.5 (k = B) - 0.4 (k = C) + 0.4 yes + error with a tree part
# case: mcar (gaps at random), mar (gaps in y, k and yes depend on a measured trait), num (numbers only), rows (3 rows per species, mixed model)
B <- path.expand("~/hsq_work/pigauto-recovery-tests-20261224"); a <- commandArgs(TRUE); .libPaths(c(file.path(B, "lib", a[1]), .libPaths())); suppressMessages(library(pigauto)); lib <- a[1]; n <- as.integer(a[2]); case <- a[3]; M <- 40L
beta <- c(x = .5, kB = .5, kC = -.4, yesTRUE = .4)
for (s in as.integer(a[4]):as.integer(a[5])) { set.seed(90000 + s); tree <- ape::rcoal(n); R <- if (case == "rows") 3L else 1L; sp <- rep(seq_len(n), each = R); N <- length(sp)
  h <- max(ape::node.depth.edgelength(tree)); bm <- function() as.numeric(ape::rTraitCont(tree, sigma = 1 / sqrt(h))[tree$tip.label])
  g <- if (case == "rows") function(l = .6) (sqrt(l) * rnorm(n))[sp] + sqrt(1 - l) * rnorm(N) else function(l = .6) sqrt(l) * bm() + sqrt(1 - l) * rnorm(N)
  w <- g(); x <- .5 * w + sqrt(.75) * g(); k <- factor(LETTERS[max.col(cbind(g() + .5 * x, g(), g() - .5 * x))], levels = c("A", "B", "C")); yes <- .5 * x + g() > 0
  y <- .5 * x + (if (case == "num") 0 else .5 * (k == "B") - .4 * (k == "C") + .4 * yes) + .8 * g(.5)
  d <- data.frame(w = w, x = x, y = y); if (case != "num") { d$k <- k; d$yes <- yes }; full <- d
  p <- if (case == "mar") plogis(-1.1 + 1.2 * w) else rep(.3, N); for (j in setdiff(names(d), "w")) d[[j]][runif(N) < if (j == "x") .2 else p] <- NA
  form <- if (case == "num") y ~ x else y ~ x + k + yes; b0 <- if (case == "num") beta["x"] else beta
  if (case == "rows") { d <- cbind(species = tree$tip.label[sp], d); full <- cbind(species = d$species, full); fit <- function(D) lme4::lmer(update(form, . ~ . + (1 | species)), D); est <- function(f) list(b = lme4::fixef(f), v = diag(as.matrix(vcov(f)))) }
  else { rownames(d) <- rownames(full) <- tree$tip.label; fit <- function(D) { D <- D[complete.cases(D), ]; phylolm::phylolm(form, D, ape::keep.tip(tree, rownames(D)), model = "lambda") }; est <- function(f) list(b = coef(f), v = diag(f$vcov) * f$n / (f$n - f$d)) }
  out <- tryCatch({ mi <- suppressWarnings(suppressMessages(if (case == "rows") multi_impute(d, tree, species_col = "species", m = M, seed = s, threads = 1) else multi_impute(d, tree, m = M, seed = s, threads = 1)))
    E <- lapply(mi$datasets, function(D) est(fit(D))); Q <- sapply(E, `[[`, "b")[names(b0), , drop = FALSE]; U <- sapply(E, `[[`, "v")[match(names(b0), names(E[[1]]$b)), , drop = FALSE]
    q <- rowMeans(Q); u <- rowMeans(U); bv <- apply(Q, 1, var); T <- u + (1 + 1 / M) * bv; lam <- (1 + 1 / M) * bv / T; nu0 <- N - length(E[[1]]$b); nu <- 1 / (lam^2 / (M - 1) + 1 / ((nu0 + 1) / (nu0 + 3) * nu0 * (1 - lam)))
    f <- est(fit(full)); cc <- est(fit(d)); list(mi = list(q, sqrt(T), qt(.975, nu)), full = list(f$b[names(b0)], sqrt(f$v[names(f$b) %in% names(b0)]), qt(.975, nu0)), cases = list(cc$b[names(b0)], sqrt(cc$v[names(cc$b) %in% names(b0)]), qt(.975, sum(complete.cases(d)) - length(cc$b)))) }, error = function(e) { message("ERROR ", conditionMessage(e)); NULL })
  for (w in names(out)) for (j in seq_along(b0)) cat("RUB", lib, n, case, s, w, names(b0)[j], signif(c(out[[w]][[1]][j] - b0[j], out[[w]][[2]][j], out[[w]][[3]]) [c(1, 2, if (w == "mi") 2 + j else 3)], 5), "\n") }
