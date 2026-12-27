# Class probabilities of the gaps against exact values. The covariances are drawn by
# the profile sampler; each draw is then weighted by exp(exact - EP evidence), and the
# exact probability of a gap at given covariances is a ratio of two exact evidences.
# Usage: Rscript ep_gaps.R <lib> <out> <cores>
a <- commandArgs(TRUE); suppressMessages(library(pigauto, lib.loc = a[1])); library(parallel)
src <- readLines(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))), "ep_exact.R")); eval(parse(text = src[grep("^exact <-", src):(grep("^job <-", src) - 1)]))
fit_of <- getFromNamespace(".joint_pmm_tree", "pigauto"); draw <- getFromNamespace(".joint_pmm_tree_draws", "pigauto")
job <- function(n, type, seed, m = 4000, pts = 100) {
  s <- table_of(n, type, seed); K <- s$K; set.seed(99 + seed); L <- s$L; g <- sample(setdiff(which(L[, 1] == 1), 2), 1); L[g, 1] <- NA
  if (min(table(L[, 1])) < 2) return(NULL)
  f <- fit_of(L, s$tree, cuts = s$cuts); if (is.null(f)) return(NULL); en <- f$engine
  p1 <- function(d) mean(vapply(d, function(x) x[g, 1] == 2, NA))
  old <- draw(f, m); new <- suppressMessages(draw(f, m, sampler = "profile", control = list(need = 400)))
  X <- attr(new, "par")[seq_len(pts), ]; o <- en$ord; R <- s$R[en$top$tree$tip.label, en$top$tree$tip.label]; at <- match(g, o)
  Z <- t(apply(X, 1, function(x) {
    mm <- en$mats(x); Y <- en$Y; Y[, en$thr] <- NA; lo <- hi <- matrix(NA_real_, n, K)
    for (j in which(en$thr)) { ct <- c(-Inf, s$cuts[[j]], Inf); lo[, j] <- ct[L[o, j]]; hi[, j] <- ct[L[o, j] + 1] }
    z0 <- exact(Y, lo, hi, en$thr, mm$Sp, mm$Sr, R, 2e4)[1]; lo[at, 1] <- 0; hi[at, 1] <- Inf; z1 <- exact(Y, lo, hi, en$thr, mm$Sp, mm$Sr, R, 2e4)[1]
    lo[at, 1] <- -Inf; hi[at, 1] <- 0; z2 <- exact(Y, lo, hi, en$thr, mm$Sp, mm$Sr, R, 2e4)[1]
    m0 <- max(z1, z2); c(m0 + log(exp(z1 - m0) + exp(z2 - m0)) + en$ep$evidence(x, 1e-4)$nll, 1 / (1 + exp(z2 - z1)), diag(mm$Sp)[1])
  }))
  w <- exp(Z[, 1] - max(Z[, 1])); w <- w / sum(w); e <- sum(w * Z[, 2])
  sh <- function(d) mean(apply(attr(d, "par"), 1, function(x) en$mats(x)$Sp[1, 1]))
  data.frame(n = n, type = type, seed = seed, exact = e, mcse = sqrt(sum(w^2 * (Z[, 2] - e)^2)), profile = p1(new), normal = p1(old), fit = f$prob[[1]][g, 2],
             share_exact = sum(w * Z[, 3]), share_profile = sh(new), share_normal = sh(old), sdlw = sd(Z[, 1]), ok = attr(new, "profile")$ok)
}
g <- expand.grid(seed = 1:8, n = c(12, 25), type = c("bin", "bincont", "binbin"), stringsAsFactors = FALSE)
if (length(a) > 3) { g <- g[1, ]; t0 <- Sys.time() }
r <- mclapply(seq_len(nrow(g)), function(i) tryCatch(job(g$n[i], g$type[i], g$seed[i]), error = function(e) conditionMessage(e)), mc.cores = as.integer(a[3]), mc.preschedule = FALSE)
print(Filter(is.character, r)); r <- do.call(rbind, Filter(is.data.frame, r)); saveRDS(r, a[2]); options(width = 200); print(r, digits = 3)
if (length(a) > 3) { print(Sys.time() - t0); quit() }
r$ep_err <- r$profile - r$exact; r$n_err <- r$normal - r$exact
print(aggregate(cbind(abs(ep_err), abs(n_err), mcse, abs(share_profile - share_exact), abs(share_normal - share_exact)) ~ type + n, r, mean), digits = 3)
