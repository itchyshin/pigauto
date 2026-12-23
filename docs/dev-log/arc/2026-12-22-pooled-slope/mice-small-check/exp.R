# mice audit experiment. Usage: Rscript exp.R <set: lam0|lam09> <rep_from> <rep_to> <out csv>
# Read-only use of the lane: sources its simulator, writes only to the scratchpad.
a <- commandArgs(TRUE)
Sys.setenv(PS_SOURCE_ONLY = "1", OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1", PS_M = "20")
suppressMessages(library(mice))
for (e in as.list(parse("script/pooled_slope/run_cell.R", keep.source = FALSE))[-(1:2)]) {
  if (!(is.call(e) && identical(e[[1L]], as.name("if")))) {
    if (!grepl("^(setting_id|rep_i|outdir) *<-", deparse(e)[1L])) eval(e)
  }
}
st <- a[[1L]]; r1 <- as.integer(a[[2L]]); r2 <- as.integer(a[[3L]])
s <- if (st == "lam0") {
  data.frame(setting = "lam0_300", seed_id = 9, n = 300, lambda = 0, mechanism = "MCAR", missing = "both")
} else settings[settings$setting == "bias_300_09", ]
fitter_ols <- function(R) function(d, lambda = NULL) {
  f <- lm(y ~ x, d)
  structure(list(coef = coef(f), vcov = vcov(f), lambda = NA_real_, df = f$df.residual), class = "ps_fit")
}
make_pred <- function(cell, k = 5) {   # mean of the k closest relatives' observed values
  R <- cell$R; diag(R) <- -Inf; df <- cell$df
  one <- function(v) vapply(seq_len(nrow(R)), function(i) {
    ok <- which(!is.na(v)); ok <- ok[ok != i]
    j <- ok[order(R[i, ok], decreasing = TRUE)[1:k]]; mean(v[j]) }, 0)
  data.frame(nbx = one(df$x), nby = one(df$y))
}
fill <- function(d, method, seed, extra = NULL, maxit = 10) {
  dat <- if (is.null(extra)) d else cbind(d, extra)
  meth <- setNames(rep("", ncol(dat)), names(dat)); meth[c("x", "y")] <- method
  imp <- mice(dat, m = M, maxit = maxit, method = meth, seed = seed, printFlag = FALSE)
  lapply(seq_len(M), function(i) complete(imp, i)[c("x", "y")])
}
out <- NULL; diag_out <- NULL
for (rep in r1:r2) {
  cell <- simulate_setting(s, rep); fitter <- make_fitter(cell$R); fols <- fitter_ols(cell$R)
  sd <- cell$seed; df <- cell$df
  ev <- eigen(cell$R, symmetric = TRUE)$vectors
  evf <- function(k) { e <- as.data.frame(scale(ev[, 1:k])); names(e) <- paste0("e", 1:k); e }
  nb <- make_pred(cell)
  # nearest relative (highest R) among tips whose x is observed, for tips with x missing
  gap <- which(is.na(df$x)); Rm <- cell$R; diag(Rm) <- -Inf
  nn <- vapply(gap, function(i) { ok <- which(!is.na(df$x)); ok[which.max(Rm[i, ok])] }, 1L)
  tabs <- list(
    norm_it10 = fill(df, "norm", sd),
    pmm_it10 = fill(df, "pmm", sd),
    norm_it50 = fill(df, "norm", sd, maxit = 50),
    norm_eig10 = fill(df, "norm", sd, evf(10)),
    norm_eig30 = fill(df, "norm", sd, evf(30)),
    norm_nbr5 = fill(df, "norm", sd, nb),
    norm_eig30_nbr5 = fill(df, "norm", sd, cbind(evf(30), nb), maxit = 20))
  for (nm in names(tabs)) {
    r <- analyse(tabs[[nm]], nm, fitter); r <- r[r$analysis == "estimated", ]
    o <- analyse(tabs[[nm]], nm, fols); o <- o[o$analysis == "estimated", ]; o$method <- paste0(nm, "_OLS")
    out <- rbind(out, cbind(setting = s$setting, rep = rep, rbind(r, o)))
    t1 <- tabs[[nm]][[1L]]
    diag_out <- rbind(diag_out, data.frame(setting = s$setting, rep = rep, method = nm,
      cor_nn = cor(t1$x[gap], t1$x[nn]), cor_nn_true = cor(cell$truth$x[gap], cell$truth$x[nn])))
  }
  cc <- analyse(list(cell$truth), "complete", fitter); co <- analyse(list(cell$truth), "complete", fols)
  co$method <- "complete_OLS"
  out <- rbind(out, cbind(setting = s$setting, rep = rep, rbind(cc, co)[c(2, 4), ]))
  cat(st, rep, "\n")
}
write.csv(out, a[[4L]], row.names = FALSE)
write.csv(diag_out, sub("\\.csv$", "_diag.csv", a[[4L]]), row.names = FALSE)
