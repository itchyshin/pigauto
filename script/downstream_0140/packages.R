# Do the packages agree, and do their 95% intervals hold the true slope? No gaps here.
suppressMessages({library(ape); library(parallel)})
one <- function(seed, n, reps, lam) { set.seed(seed); tr <- rcoal(n); tr$tip.label <- paste0("s", 1:n); tr$edge.length <- tr$edge.length / max(node.depth.edgelength(tr)); A <- vcv(tr, corr = TRUE); L <- t(chol(A)); sp <- rep(1:n, each = reps)
  x <- (drop(L %*% rnorm(n)) * sqrt(.5) + rnorm(n) * sqrt(.5))[sp]; if (reps > 1) x <- x * sqrt(.5) + rnorm(n * reps) * sqrt(.5)
  y <- .5 * x + (drop(L %*% rnorm(n)) * sqrt(lam))[sp] + (if (reps > 1) rnorm(n)[sp] * sqrt((1 - lam) / 2) + rnorm(n * reps) * sqrt((1 - lam) / 2) else rnorm(n) * sqrt(1 - lam))
  d <- data.frame(y, x, species = factor(tr$tip.label[sp], levels = rownames(A)), one = factor(1)); if (reps == 1) rownames(d) <- tr$tip.label
  f <- function(name, fit, get) { w <- 0; t0 <- proc.time()[3]; r <- tryCatch(withCallingHandlers({ m <- fit(); get(m) }, warning = function(c) { w <<- w + 1; invokeRestart("muffleWarning") }), error = function(e) c(NA, NA)); data.frame(seed, n, reps, lam, name, est = r[1], se = r[2], warn = w, sec = proc.time()[3] - t0) }
  gm <- function(m) { s <- summary(m)$coefficients$cond; c(s["x", 1], s["x", 2]) }
  dm <- function(m) { b <- coef(m, "mu"); v <- vcov(m); i <- grep("(^|:)x$", rownames(v))[1]; c(b[["x"]], sqrt(v[i, i])) }
  ph <- quote(NULL)
  if (reps == 1) rbind(
    f("lm (no tree)", function() lm(y ~ x, d), function(m) summary(m)$coefficients["x", 1:2]),
    f("nlme gls ML", function() nlme::gls(y ~ x, d, correlation = corPagel(.5, tr, form = ~ species), method = "ML"), function(m) c(coef(m)[["x"]], sqrt(vcov(m)["x", "x"]))),
    f("nlme gls REML", function() nlme::gls(y ~ x, d, correlation = corPagel(.5, tr, form = ~ species)), function(m) c(coef(m)[["x"]], sqrt(vcov(m)["x", "x"]))),
    f("phylolm", function() phylolm::phylolm(y ~ x, d, tr, model = "lambda"), function(m) summary(m)$coefficients["x", 1:2]),
    f("glmmTMB REML", function() glmmTMB::glmmTMB(y ~ x + propto(0 + species | one, A), d, REML = TRUE), gm),
    f("drmTMB", function() drmTMB::drmTMB(drmTMB::bf(y ~ x + phylo(1 | species, tree = tr)), data = d), dm))
  else rbind(
    f("lme4-type (no tree)", function() lme4::lmer(y ~ x + (1 | species), d), function(m) summary(m)$coefficients["x", 1:2]),
    f("glmmTMB REML", function() glmmTMB::glmmTMB(y ~ x + (1 | species) + propto(0 + species | one, A), d, REML = TRUE), gm),
    f("drmTMB", function() drmTMB::drmTMB(drmTMB::bf(y ~ x + (1 | species) + phylo(1 | species, tree = tr)), data = d), dm)) }
if (!nzchar(Sys.getenv("REPS"))) print(rbind(one(1, 100, 1, .5), one(1, 100, 5, .5))) else {
g <- expand.grid(seed = 1:as.integer(Sys.getenv("REPS")), lam = c(.5, .9), reps = c(1, 5)); r <- do.call(rbind, mclapply(seq_len(nrow(g)), function(i) one(g$seed[i], 100, g$reps[i], g$lam[i]), mc.cores = 40, mc.preschedule = FALSE)); saveRDS(r, "na_pk.rds")
o <- do.call(rbind, lapply(split(r, list(r$reps, r$lam, r$name), drop = TRUE), function(q) { k <- is.finite(q$est) & is.finite(q$se); data.frame(rows = q$reps[1], lambda = q$lam[1], package = q$name[1], failed = sum(!k), warned = sum(q$warn > 0), slope = round(mean(q$est[k]), 3), true_sd = round(sd(q$est[k]), 4), mean_se = round(mean(q$se[k]), 4), cover = round(100 * mean(abs(q$est[k] - .5) <= 1.96 * q$se[k]), 1), sec = round(median(q$sec), 2)) })); print(o, row.names = FALSE) }
