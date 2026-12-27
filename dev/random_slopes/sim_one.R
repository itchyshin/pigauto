# One simulated table, all asked methods. Rscript sim_one.R <cell> <rep> <outdir> <methods> <tag>
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1)
a <- commandArgs(TRUE); cell <- as.integer(a[1]); rep <- as.integer(a[2]); out <- a[3]; meth <- strsplit(a[4], ",")[[1]]; tag <- a[5]
here <- Sys.getenv("RS_HOME", "."); .libPaths(c(file.path(here, "lib"), .libPaths()))
suppressMessages({library(ape); library(lme4)}); Rcpp::sourceCpp(file.path(here, "slope_pass.cpp"), cacheDir = file.path(here, "cpp")); source(file.path(here, "proto.R")); source(file.path(here, "settings.R"))
if (any(meth %in% c("default", "gnn", "gnn_split", "joint", "jointgnn"))) suppressMessages(library(pigauto))
if (any(grepl("gnn", meth))) { options(pigauto.device = "cpu"); torch::torch_set_num_threads(1L) }
g <- settings[cell, ]; set.seed(1e4 * cell + rep); S <- g$S; K <- g$K; s2 <- .5; beta <- .5
tree <- rphylo(S, 1, 0); tree$edge.length <- tree$edge.length / max(node.depth.edgelength(tree)); tree$tip.label <- sprintf("s%03d", 1:S)
R <- vcv(tree); cR <- t(chol(R)); rt <- function(C, L) { e <- eigen(C, symmetric = TRUE); L %*% matrix(rnorm(S * ncol(C)), S) %*% t(e$vectors %*% diag(sqrt(pmax(e$values, 0)), ncol(C))) }
# levels and slopes: level variances lam / 1 - lam, slope variances vP / vS, level-slope correlation rho, traits correlated 0.6
CK <- matrix(.6, K, K); diag(CK) <- 1; co <- matrix(c(1, g$rho, g$rho, 1), 2) %x% CK
U <- rt(co * tcrossprod(sqrt(rep(c(g$lam, g$vP), each = K))), cR) + rt(co * tcrossprod(sqrt(rep(c(1 - g$lam, g$vS), each = K))), diag(S))
ni <- switch(g$kind, rows12 = sample(1:2, S, TRUE), ed = pmin(1 + rgeom(S, 1 / g$n), 120), rep(g$n, S)); sp <- rep(1:S, ni)
xb <- (drop(cR %*% rnorm(S)) + rnorm(S)) * sqrt(.5) * (if (g$z == "raw") 1.5 else 1)
w <- rnorm(length(sp)); w <- w - ave(w, sp); w <- w * sqrt(ni / pmax(ni - 1, 1))[sp]; if (g$kind == "xconst") w[sp %in% sample(S, .8 * S)] <- 0
sp <- c(sp, rep(1:S, 2)); w <- c(w, rep(c(-1, 1), each = S)); probe <- seq_along(sp) > sum(ni)       # two probe rows per species, never measured
x <- xb[sp] + w; z <- if (g$z == "raw") x else w; W <- s2 * CK; e <- matrix(rnorm(length(sp) * K), ncol = K) %*% chol(W); grp <- NULL; fx <- 0
if (g$kind == "ed") { grp <- factor(sample(20, length(sp), TRUE, prob = 20:1), 1:20); grp[probe] <- rep(grp[which(probe)[1:S]], 2); ge <- rnorm(20, 0, .3); ge[3] <- -1; fx <- ge[grp] }
Y0 <- sapply(1:K, function(k) (if (k == 1) beta else .3) * w + -.3 * xb[sp] + (if (g$z == "raw") U[sp, K + k] * x else U[sp, K + k] * w) + U[sp, k] + e[, k] + fx + if (g$kind == "curved") .3 * w^2 else 0)
gone <- sample(S, round((if (K == 2) .1 else .2) * S)); pr <- .25; h2 <- rep(FALSE, length(sp))
if (K == 2) { h2 <- !probe & (runif(length(sp)) < .2 | sp %in% gone[seq_len(length(gone) / 2)]); pr <- ifelse(h2, .25, plogis(-1.2 + 1.2 * drop(scale(Y0[, K])))) }   # two traits: trait 2 gets its gaps first; gaps of trait 1 depend on trait 2 only where that is measured. Half of the unmeasured species have neither trait
hid <- !probe & (sp %in% gone | runif(length(sp)) < pr); for (i in setdiff(1:S, gone)) { r <- which(sp == i & !probe); if (all(hid[r])) hid[r[1]] <- FALSE }
Y <- Y0; Y[probe, ] <- NA; Y[hid, 1] <- NA; if (K == 2) Y[h2, 2] <- NA
y0 <- Y0[, 1]; X <- cbind(1, w, xb[sp]); if (!is.null(grp)) X <- cbind(X, model.matrix(~ grp)[, -1]); X <- X[, apply(X, 2, function(v) any(v != 0)), drop = FALSE]
d <- data.frame(y = Y[, 1], w, xb = xb[sp], x, z, sp = factor(sp, 1:S), species = tree$tip.label[sp]); if (!is.null(grp)) d$grp <- grp
new <- hid & sp %in% gone; old <- hid & !(sp %in% gone); far <- old & abs(w) > 1.25; ts <- beta + U[, K + 1]; ms <- !(1:S %in% gone); gd <- gp_data(Y, X, z, sp, S, tree)
truth <- c(b = beta, v = g$vP + g$vS, vP = g$vP, vS = g$vS, rho = if (g$vP + g$vS > 0) g$rho * (sqrt(g$lam * g$vP) + sqrt((1 - g$lam) * g$vS)) / sqrt(g$vP + g$vS) else NA); res <- list()
score <- function(m, fill = NULL, lo = NULL, hi = NULL, b = NA, se = NA, ci = b + c(-1.96, 1.96) * se, v = c(NA, NA), rho = NA, vci = NULL, ess = NA, gate = NA, conv = NA, vt = sum(v), t0) {
  sl <- if (is.null(fill)) rep(NA_real_, S) else (fill[probe][S + 1:S] - fill[probe][1:S]) / 2; tm <- mean(ts); rmse <- function(k) if (is.null(fill) || !any(k)) NA else sqrt(mean((fill[k] - y0[k])^2))
  cv <- function(k) if (is.null(lo) || !any(k)) NA else mean(y0[k] >= lo[k] & y0[k] <= hi[k]); r2 <- function(e) sqrt(mean(e^2))
  data.frame(g, rep, method = m, rmse_old = rmse(old), rmse_new = rmse(new), rmse_far = rmse(far), rmse_with = if (K == 2) rmse(old & !h2) else NA, rmse_without = if (K == 2) rmse(old & h2) else NA, rmse_none = if (K == 2) rmse(new & sp %in% gone[seq_len(length(gone) / 2)]) else NA, cov_old = cv(old), cov_new = cv(new), cov_far = cv(far), width_old = if (is.null(lo)) NA else mean((hi - lo)[old]),
    fslope = mean(sl), tslope_mean = tm, fslope_rmse_old = r2((sl - ts)[ms]), fslope_rmse_new = r2((sl - ts)[!ms]), const_rmse_old = r2(ts[ms] - tm), const_rmse_new = r2(ts[!ms] - tm),
    b, b_se = se, b_cov = ci[1] <= beta & beta <= ci[2], v_tot = vt, v_P = v[1], v_S = v[2], v_cov = if (is.null(vci)) NA else vci[1] <= truth["v"] & truth["v"] <= vci[2], rho_hat = rho, rho_true = truth["rho"], ess, gate, conv, rbar = mean(R[upper.tri(R)]), secs = proc.time()[[3]] - t0, row.names = NULL) }
do <- function(m, f) if (m %in% meth) { t0 <- proc.time()[[3]]; r <- tryCatch(suppressWarnings(suppressMessages(f(t0))), error = function(e) { cat("FAIL", m, cell, rep, conditionMessage(e), "\n"); NULL }); if (!is.null(r)) res[[length(res) + 1]] <<- r }
pig <- function(m, gnn, joint) do(m, function(t0) { options(pigauto.mar_shift = joint); tr <- data.frame(species = d$species, y = d$y); if (K == 2) tr$y2 <- Y[, 2]; cvr <- if (m == "gnn_split") d[c("w", "xb")] else d["x"]; if (!is.null(grp)) cvr$grp <- grp
  f <- impute(tr, tree, species_col = "species", covariates = cvr, log_transform = FALSE, gnn = gnn, seed = rep, verbose = FALSE); fill <- completed_data(f)$y; o <- f$data$input_row_order; q <- f$prediction
  back <- function(v) { u <- rep(NA_real_, nrow(d)); u[o] <- v; u }; lo <- hi <- NULL; se <- back(q$se[, "y"])
  if (joint && !gnn && any(is.finite(se))) { lo <- fill - 1.96 * se; hi <- fill + 1.96 * se } else if (!is.null(q$conformal_lower)) { lo <- back(q$conformal_lower[, "y"]); hi <- back(q$conformal_upper[, "y"]) }
  b <- bs <- NA; if (joint && is.null(grp)) { dv <- x - ave(x, sp); l <- pigauto:::.latent_rows(d$y, sp, S, dev = cbind(dv)); if (!is.null(l$slope)) { b <- l$slope[1]; k <- !is.na(d$y); u <- dv[k] - ave(dv[k], sp[k]); bs <- sqrt(l$within / sum(u^2)) } }   # SE worked out here from the package's own within-species variance
  if (m == "joint" && !is.null(q$conformal_lower)) res[[length(res) + 1]] <<- score("joint_conf", fill, back(q$conformal_lower[, "y"]), back(q$conformal_upper[, "y"]), t0 = t0)   # the package's default intervals
  score(m, fill, lo, hi, b, bs, gate = if (gnn) as.numeric(f$fit$r_cal_gnn)[1] else NA, t0 = t0) })
pig("default", FALSE, FALSE); pig("gnn", TRUE, FALSE); pig("gnn_split", TRUE, FALSE); pig("joint", FALSE, TRUE); pig("jointgnn", TRUE, TRUE)
fx_rho <- function(m) { V <- m$SP + m$SS; k <- K + 1; if (V[k, k] > 1e-8) V[1, k] / sqrt(V[1, 1] * V[k, k]) else NA }; bi <- 2; M0 <- list()
gen <- function(m, ...) do(m, function(t0) { f <- gp_fit(gd, ...); M0[[m]] <<- f; p <- gp_pred(gd, f); s <- 1.96 * sqrt(p$var[, 1]); score(m, p$mu[, 1], p$mu[, 1] - s, p$mu[, 1] + s, f$b[bi], sqrt(f$Vb[bi, bi]), v = c(f$SP[K + 1, K + 1], f$SS[K + 1, K + 1]), rho = fx_rho(f), conv = f$conv, t0 = t0) })
gen("proto"); gen("proto_tree", slopeS = FALSE); gen("proto_non", slopeP = FALSE); gen("common", slopeP = FALSE, slopeS = FALSE)                       # the general model; the same with one common slope
do("draws", function(t0) { f <- if (is.null(M0$proto)) gp_fit(gd) else M0$proto; D <- lapply(1:4, function(k) attr(gp_draws(gd, f, 1, burn = 3000, gap = 3000), "chain")); pr <- f$pr; V <- function(ch) { k <- apply(ch, 1, function(th) { m <- pr$mats(th); c(m$SP[K + 1, K + 1], m$SS[K + 1, K + 1]) }); t(k) }   # 4 chains
  L <- lapply(D, function(ch) ch[seq(15, nrow(ch), 15), ]); VV <- lapply(L, V); tot <- coda::mcmc.list(lapply(VV, function(v) coda::mcmc(sqrt(rowSums(v))))); th <- do.call(rbind, lapply(L, function(l) l[seq(2, nrow(l), 2), ]))
  B <- apply(th, 1, function(q) { m <- pr$mats(q); g <- gp_at(gd, m$SP, m$SS, m$W); c(g$b[bi], g$Vb[bi, bi]) }); b <- rnorm(10 * ncol(B), B[1, ], sqrt(B[2, ])); va <- do.call(rbind, VV)
  score("draws", b = mean(B[1, ]), se = sd(b), ci = quantile(b, c(.025, .975)), v = c(median(va[, 1]), median(va[, 2])), vt = median(rowSums(va)), vci = quantile(rowSums(va), c(.025, .975)), ess = sum(coda::effectiveSize(tot)), gate = coda::gelman.diag(tot, autoburnin = FALSE)$psrf[1, 1], t0 = t0) })
fm <- if (is.null(grp)) y ~ w + xb + (1 + z | sp) else y ~ w + xb + grp + (1 + z | sp)
do("lmer", function(t0) { f <- lmer(fm, d, control = lmerControl(check.nobs.vs.nRE = "ignore", calc.derivs = FALSE)); V <- VarCorr(f)$sp; fill <- as.numeric(predict(f, d, allow.new.levels = TRUE)); lo <- hi <- NULL
  if (K == 1) { h <- gp_at(gd, matrix(0, 2, 2), matrix(as.numeric(V), 2), matrix(sigma(f)^2), 1); p <- gp_pred(gd, h); stopifnot(max(abs(p$mu[, 1] - fill)) < 1e-3); s <- 1.96 * sqrt(p$var[, 1]); lo <- fill - s; hi <- fill + s }   # variances at lme4's own estimates
  score("lmer", fill, lo, hi, fixef(f)[["w"]], sqrt(vcov(f)["w", "w"]), v = c(0, V[2, 2]), rho = attr(V, "correlation")[1, 2], t0 = t0) })
do("mcmc", function(t0) { suppressMessages(library(MCMCglmm)); stopifnot(K == 1); d$animal <- d$spn <- d$species; px <- list(V = diag(2), nu = 2, alpha.mu = c(0, 0), alpha.V = diag(2)); k <- as.numeric(Sys.getenv("RS_THIN", 10))
  f <- MCMCglmm(y ~ w + xb, random = ~ us(1 + z):animal + us(1 + z):spn, data = d, ginverse = list(animal = inverseA(tree, scale = FALSE)$Ainv), prior = list(G = list(G1 = px, G2 = px), R = list(V = 1, nu = .002)), nitt = 3000 + 1000 * k, burnin = 3000, thin = k, pr = TRUE, verbose = FALSE)
  s <- as.matrix(f$Sol); A <- function(t, u) s[, sprintf("%s.%s.%s", t, u, tree$tip.label)]; L <- A("(Intercept)", "animal") + A("(Intercept)", "spn"); B <- A("z", "animal") + A("z", "spn"); V <- as.matrix(f$VCV)
  mu <- s[, 1:3] %*% t(cbind(1, w, xb[sp])) + L[, sp] + B[, sp] * rep(z, each = nrow(s)); q <- apply(mu + rnorm(length(mu)) * sqrt(V[, "units"]), 2, quantile, c(.025, .975)); vP <- V[, "z:z.animal"]; vS <- V[, "z:z.spn"]
  score("mcmc", colMeans(mu), q[1, ], q[2, ], mean(s[, "w"]), sd(s[, "w"]), quantile(s[, "w"], c(.025, .975)), v = c(median(vP), median(vS)), vt = median(vP + vS), vci = quantile(vP + vS, c(.025, .975)), ess = as.numeric(coda::effectiveSize(coda::as.mcmc(vP + vS))), t0 = t0) })
do("bace", function(t0) { suppressMessages(library(BACE)); b <- data.frame(y = d$y, w, xb = xb[sp], Species = d$species); f <- bace("y ~ w + xb", "~ 1 | Species", phylo = tree, data = b, species = TRUE, runs = 2, n_final = 20, nitt = 6000, burnin = 1000, thin = 5, skip_conv = TRUE, verbose = FALSE, plot = FALSE, seed = rep)
  Z <- sapply(f$final_results$all_datasets, function(v) v$y); m <- rowMeans(Z); s <- qt(.975, 19) * apply(Z, 1, sd) * sqrt(1 + 1 / 20); score("bace", m, m - s, m + s, t0 = t0) })
# filled tables (20), analysed with the general model for trait 1 and pooled by Rubin's rules; the same analysis on the full data and on the measured rows
ana <- function(y) { f <- gp_fit(gp_data(y[!probe], X[!probe, , drop = FALSE], z[!probe], sp[!probe], S, tree)); c(f$b[bi], f$Vb[bi, bi], f$SP[2, 2], f$SS[2, 2]) }
do("full", function(t0) { r <- ana(y0); score("full", b = r[1], se = sqrt(r[2]), v = r[3:4], t0 = t0) }); do("rows", function(t0) { r <- ana(d$y); score("rows", b = r[1], se = sqrt(r[2]), v = r[3:4], t0 = t0) })
mi <- function(m, from) do(m, function(t0) { M <- 20; D <- if (K == 1) gp_draws(gd, M0[[from]], M) else gp_draws(gd, M0[[from]], M, burn = 20000, gap = 1000); ch <- attr(D, "chain"); pm <- M0[[from]]$pr$is_sd
  es <- min(coda::effectiveSize(coda::as.mcmc(ch[seq(1, nrow(ch), length.out = 2000), pm]))) ; E <- sapply(D, function(v) ana(ifelse(is.na(d$y), v[, 1], d$y))); B <- var(E[1, ]); Ub <- mean(E[2, ]); Tv <- Ub + (1 + 1 / M) * B; df <- (M - 1) * (1 + Ub / ((1 + 1 / M) * B))^2; b <- mean(E[1, ])
  score(m, b = b, se = sqrt(Tv), ci = b + c(-1, 1) * qt(.975, df) * sqrt(Tv), v = rowMeans(E[3:4, ]), gate = attr(D, "accept"), ess = es, t0 = t0) })
mi("mi_slopes", "proto"); mi("mi_common", "common")
dir.create(out, FALSE, TRUE); if (length(res)) saveRDS(do.call(rbind, res), file.path(out, sprintf("c%02d_r%03d_%s.rds", cell, rep, tag)))
