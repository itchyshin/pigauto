# make(kind, n, i): list(d = traits (with gaps), tree, x = covariates or NULL, truth, hide, target, useful, type)
sc <- function(z) as.numeric(scale(z))
make <- function(kind, n, i) {
  set.seed(7e5 + 1000 * i + n + sum(utf8ToInt(kind)) * 13)
  tr <- ape::rcoal(n); L <- t(chol(ape::vcv(tr, corr = TRUE) + diag(1e-9, n)))
  tree <- function() drop(L %*% rnorm(n))
  rest <- function(lambda) sqrt(lambda) * tree() + sqrt(1 - lambda) * rnorm(n)
  lambda <- 0.3
  U <- function(k, nm = paste0("x", seq_len(k))) as.data.frame(matrix(runif(k * n, -2, 2), n, dimnames = list(NULL, nm)))
  N <- function(k) as.data.frame(matrix(rnorm(k * n), n, dimnames = list(NULL, paste0("x", seq_len(k)))))
  mix <- function(f, a = 0.85, b = 0.53, lambda = 0.3) a * sc(f) + b * rest(lambda)
  x <- NULL; extra <- list(); type <- "num"; hide <- NULL; y <- NULL
  if (kind == "weak6") { x <- N(8); f <- with(x, tanh(2*x1) + exp(-x2^2)*1.6 + abs(x3) + sin(1.5*x4) + pmax(x5, 0)*1.3 - .5*x6^2); y <- mix(f); useful <- paste0("x", 1:6) }
  else if (kind == "steps") { x <- U(6); f <- with(x, (x1 > .6) + .8 * (x2 < -.8) + .7 * (abs(x3) < .5) + .6 * (x4 > 1)); y <- mix(f); useful <- paste0("x", 1:4) }
  else if (kind == "satlevel") { x <- as.data.frame(matrix(runif(6 * n, 0, 3), n, dimnames = list(NULL, paste0("x", 1:6)))); f <- with(x, (1 + 1.5 * (x3 > 1.5)) * x1 / (0.3 + x1) + 1.2 * x2 / (0.3 + x2)); y <- mix(f); useful <- paste0("x", 1:3) }
  else if (kind == "ratio") { a <- exp(.5*rest(.5)); b <- exp(.5*rest(.5)); y <- sc(a / b) * .9 + .3 * rest(.3); extra <- list(a = a, b = b, c1 = rnorm(n), c2 = rest(.5)); useful <- c("a", "b") }
  else if (kind %in% c("factor3", "factor5", "factor8")) {
    K <- as.integer(sub("factor", "", kind)); g <- sample(rep_len(seq_len(K), n)); x <- N(3); z <- x$x1
    sh <- list(exp(-z^2)*2, -exp(-z^2)*2, tanh(2*z), -tanh(2*z), z^2/2, -z^2/2, abs(z - .5), sin(2*z))
    pick <- switch(as.character(K), "3" = c(1, 3, 6), "5" = c(1, 2, 3, 6, 7), "8" = 1:8)
    f <- numeric(n); for (k in 1:K) f[g == k] <- sh[[pick[k]]][g == k] - mean(sh[[pick[k]]][g == k]) + rnorm(1, 0, .5)
    x$group <- factor(letters[g]); y <- mix(f); useful <- c("x1", paste0("group.", letters[1:K])) }
  else if (kind == "opposite") { g <- sample(rep_len(1:2, n)); x <- N(4); f <- ifelse(g == 1, 1, -1) * (exp(-x$x1^2) - .577); x$group <- factor(c("a", "b")[g]); y <- mix(f); useful <- c("x1", "group.a", "group.b") }
  else if (kind == "many10") { x <- N(14); W <- list(function(z) tanh(2*z), function(z) exp(-z^2), abs, function(z) sin(2*z), function(z) pmax(z,0), function(z) z^2, function(z) (z>0)+0, function(z) exp(-(z-1)^2), function(z) pmin(z,0)^2, function(z) cos(2*z)); f <- Reduce(`+`, lapply(1:10, function(j) sc(W[[j]](x[[j]])))); y <- mix(f); useful <- paste0("x", 1:10) }
  else if (kind == "corr") { h <- rnorm(n); x <- as.data.frame(sapply(1:6, function(j) .93 * h + .37 * rnorm(n))); names(x) <- paste0("x", 1:6); f <- with(x, exp(-((x1 - x2) / .5)^2)); y <- mix(f); useful <- c("x1", "x2") }
  else if (kind == "count") { x <- N(5); f <- with(x, 1.3 * exp(-x1^2) + .6 * tanh(2*x2) - .25 * x3^2); y <- rpois(n, exp(1.6 + f + .35 * rest(lambda))); type <- "count"; useful <- paste0("x", 1:3) }
  else if (kind == "binary") { x <- N(5); f <- with(x, 3.5 * (exp(-x1^2) - .58) + 1.5 * abs(x2) - 1.2 + .8 * rest(lambda)); y <- factor(ifelse(runif(n) < plogis(1.8 * f), "yes", "no"), c("no", "yes")); type <- "class"; useful <- c("x1", "x2") }
  else if (kind == "ordered") { x <- N(5); f <- with(x, mix(2 * exp(-x1^2) + abs(x2) + .7 * tanh(2 * x3))); y <- factor(cut(f, quantile(f, 0:5/5), include.lowest = TRUE, labels = c("a","b","c","d","e")), ordered = TRUE); type <- "class"; useful <- paste0("x", 1:3) }
  else if (kind == "threeway") { x <- N(5); y <- mix(x$x1 * x$x2 * x$x3); useful <- paste0("x", 1:3) }
  else if (kind == "gapsdep") { x <- N(5); t1 <- .8 * x$x1 + .6 * rest(.5); f <- with(x, exp(-(x1 - .5)^2) + .5 * tanh(2 * x2)); y <- mix(f); extra <- list(t1 = t1); p <- plogis(2.5 * sc(t1)); hide <- sample.int(n, round(.3 * n), prob = p); useful <- c("x1", "x2") }
  else if (kind == "treestrong") { x <- N(5); f <- with(x, exp(-x1^2) + .5 * tanh(2 * x2) + .3 * abs(x3)); y <- .6 * sc(f) + .8 * rest(.95); useful <- paste0("x", 1:3) }
  else if (kind == "lognormal") { x <- N(5); f <- with(x, exp(-x1^2) + .5 * tanh(2 * x2) + .3 * abs(x3)); y <- exp(1 + .7 * mix(f)); type <- "log"; useful <- paste0("x", 1:3) }
  else if (kind == "driver") { h <- rnorm(n); G <- list(function(z) z, function(z) tanh(2*z), function(z) z^2, function(z) abs(z), function(z) exp(-z^2), function(z) sin(1.5*z), function(z) pmax(z, 0), function(z) -z); extra <- setNames(lapply(2:8, function(j) .7 * sc(G[[j]](h)) + .7 * rest(.3)), paste0("t", 2:8)); y <- .8 * sc(sin(1.5 * h) + .5 * h^2) + .6 * rest(.3); useful <- paste0("t", 2:8) }
  else if (kind == "driverweak") { h <- rest(.2); extra <- setNames(lapply(1:12, function(j) .5 * h + .87 * rnorm(n)), paste0("t", 1:12)); y <- .85 * sc(exp(-h^2) + .4 * h) + .53 * rest(.3); useful <- paste0("t", 1:12) }
  else if (kind == "season") { x <- N(4); day <- runif(n, 0, 365); x <- cbind(data.frame(day = day), x[1:3]); y <- mix(cos(4 * pi * (day - 100) / 365)); useful <- "day" }
  else if (kind == "optimum") { x <- U(6); f <- with(x, exp(-((x1 - .4)^2 + (x2 + .4)^2 + (x3)^2) / 1.2)); y <- mix(f); useful <- paste0("x", 1:3) }
  else if (kind == "dissim") { x <- N(6); f <- with(x, abs(x1 - x2) + abs(x3 - x4)); y <- mix(f); useful <- paste0("x", 1:4) }
  else if (kind == "widenoise") { x <- N(40); f <- with(x, x1 * x2 + exp(-x3^2) * 1.5); y <- mix(f); useful <- paste0("x", 1:3) }
  else if (kind == "bigfactor") { K <- 12; g <- sample(rep_len(1:K, n)); x <- N(3); b <- seq(-1.5, 1.5, length = K)[sample(K)]; f <- b[g] * tanh(1.5 * x$x1); x$group <- factor(letters[g]); y <- mix(f); useful <- c("x1", paste0("group.", letters[1:K])) }
  else if (kind == "modulated") { x <- N(5); y <- mix(x$x2 * exp(-x$x1^2)); useful <- c("x1", "x2") }
  else if (kind == "opposite3") { g <- sample(rep_len(1:3, n)); x <- N(4); f <- c(1, 0, -1)[g] * (exp(-x$x1^2) - .577); x$group <- factor(c("a", "b", "c")[g]); y <- mix(f); useful <- c("x1", "group.a", "group.b", "group.c") }
  else if (kind == "nullfac") { x <- N(5); x$group <- factor(letters[sample(rep_len(1:6, n))]); y <- mix(x$x1 + .5 * x$x2 + .4 * as.integer(x$group) / 3); useful <- "x1" }
  else if (kind == "theirs") {   # close to nonlinear_cov of script/sim_bench/ablation_use_trait_attention.R
    env <- rnorm(n); x <- data.frame(env = env); b <- tree(); y <- sqrt(.4) * b + sqrt(.4) * sin(2 * env) + sqrt(.2) * rnorm(n)
    t2 <- .7 * y + sqrt(.51) * tree(); t2[sample.int(n, round(.3 * n))] <- NA; extra <- list(t2 = t2); useful <- c("env", "t2") }
  # new kinds: related traits with gaps beside covariates with curves
  else if (kind == "gapcurve") { x <- N(3); y <- mix(exp(-x$x1^2)); extra <- list(t2 = .6 * y + .8 * rest(.5), t3 = rest(.5)); useful <- c("x1", "t2") }
  else if (kind == "gapmany") { x <- N(4); y <- mix(exp(-x$x1^2) + .5 * abs(x$x2)); extra <- setNames(lapply(1:8, function(j) if (j <= 3) .6 * y + .8 * rest(.5) else rest(.5)), paste0("t", 1:8)); useful <- c("x1", "x2", "t1", "t2", "t3") }
  else if (kind == "gapnull") { x <- N(4); y <- mix(exp(-x$x1^2)); extra <- setNames(lapply(1:8, function(j) rest(.5)), paste0("t", 1:8)); useful <- "x1" }
  else if (kind == "gapline") { x <- N(3); y <- mix(x$x1); extra <- list(t2 = .6 * y + .8 * rest(.5), t3 = rest(.5)); useful <- character() }
  else stop("unknown ", kind)
  if (startsWith(kind, "gap") && kind != "gapsdep") for (v in names(extra)) extra[[v]][sample.int(n, round(.4 * n))] <- NA
  if (is.null(hide)) hide <- sample.int(n, round(.3 * n))
  d <- as.data.frame(c(list(y = y), extra), row.names = tr$tip.label, optional = TRUE); rownames(d) <- tr$tip.label
  truth <- d$y; d$y[hide] <- NA
  if (length(extra) && kind %in% c("ratio", "driver", "driverweak")) for (v in setdiff(names(d), "y")) d[[v]][sample.int(n, round(.1 * n))] <- NA
  list(d = d, tree = tr, x = x, truth = truth, hide = hide, useful = useful, type = type)
}
