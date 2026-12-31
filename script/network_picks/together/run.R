# Rscript run.R <new|old> <jobs: kind:n:i1:i2,...> <cores> <out> [steps]
a <- commandArgs(TRUE)
B <- file.path(Sys.getenv("HOME"), "hsq_work/pigauto-recovery-tests-20261224/lib")
.libPaths(c(file.path(B, if (a[1] == "new") Sys.getenv("NEWLIB") else "fastnet"), .libPaths()))
suppressMessages(library(pigauto)); options(pigauto.device = "cpu", pigauto.triples = as.numeric(Sys.getenv("TRIPLES", "0"))); torch::torch_set_num_threads(1)
if (length(a) >= 5) options(pigauto.steps = as.numeric(a[5]))
source("gen.R")
FIX <- Sys.getenv("FIX")
if (nzchar(FIX)) {   # prototype of a fix, in this process only
  e <- asNamespace("pigauto"); f <- get(".useful_columns", e)
  if (grepl("pair", FIX)) { src <- paste(deparse(f, width.cutoff = 500L), collapse = "\n")
    new <- sub("a[ok] * b[ok], cbind(a[ok], b[ok], a[ok]^2, b[ok]^2))", "cbind(a[ok] * b[ok], a[ok]^2 * b[ok], a[ok] * b[ok]^2, a[ok]^2 * b[ok]^2), cbind(a[ok], b[ok], a[ok]^2, b[ok]^2))", src, fixed = TRUE)
    stopifnot(new != src); f <- eval(parse(text = new)); environment(f) <- e }
  g <- f
  if (grepl("group", FIX)) g <- function(Y, X, seen, of, skip, ...) {   # all 0/1 covariate columns are one candidate (one factor in these tables)
    d <- which(of > 1L & apply(X, 2L, function(v) all(v %in% c(0, 1))))
    if (length(d) < 2L) return(f(Y, X, seen, of, skip, ...))
    k <- max(of); new <- of; new[d] <- of[d[1L]]; ids <- unique(new); use <- f(Y, X, seen, match(new, ids), match(skip, ids), ...)
    out <- logical(k); out[of] <- use[match(new, ids)]; out }
  if (grepl("triple|pc", FIX)) { g0 <- g; g <- function(Y, X, seen, of, skip, ...) {
    use <- g0(Y, X, seen, of, skip, ...); Y[!is.finite(Y)] <- NA; rows <- stats::complete.cases(Y); if (sum(rows) < 40L) return(use)
    test <- setdiff(seq_len(max(of)), skip); cols <- which(of %in% test)
    Z <- sapply(cols, function(j) { z <- numeric(nrow(X)); ok <- seen[, j]; if (length(unique(X[ok, j])) > 1L) z[ok] <- stats::qnorm((rank(X[ok, j]) - 0.5) / sum(ok)); z })[rows, , drop = FALSE]
    Y <- Y[rows, , drop = FALSE]; spread <- apply(Y, 2L, function(y) abs(y - mean(y)))
    if (grepl("pc", FIX) && length(cols) > 3L) { P <- stats::prcomp(Z)$x[, 1L]; if (e$.explains(Y, e$.curve_terms(P)) < 0.02) use[test] <- TRUE }
    if (grepl("triple", FIX) && length(cols) >= 3L) {
      h <- apply(Z, 2L, function(z) e$.explains(spread, cbind(z, z^2))); top <- order(h)[seq_len(min(10L, length(cols)))]; three <- utils::combn(top, 3L)
      for (m in seq_len(ncol(three))) { t3 <- three[, m]; ids <- of[cols[t3]]; if (length(unique(ids)) < 3L || all(use[ids])) next
        a <- Z[, t3[1L]]; b <- Z[, t3[2L]]; cc <- Z[, t3[3L]]
        if (e$.explains(Y, cbind(a * b * cc), cbind(a, b, cc, a * b, a * cc, b * cc)) < 0.05 / ncol(three)) use[ids] <- TRUE } }
    use } }
  assignInNamespace(".useful_columns", g, "pigauto")
}
one <- function(kind, n, i) {
  s <- make(kind, n, i); h <- s$hide; id <- rownames(s$d)[h]
  fit <- function(m, gnn) {
    args <- list(s$d, s$tree, seed = i, threads = 1L, verbose = FALSE, gnn = gnn)
    if (!is.null(s$x)) args$covariates <- s$x
    if (s$type != "log" && s$type != "count") args$log_transform <- FALSE
    sec <- system.time(r <- suppressWarnings(suppressMessages(do.call(impute, args))))[[3]]
    p <- completed_data(r)$y[h]; t0 <- s$truth[h]; cover <- NA_real_
    if (s$type == "class") err <- mean(as.character(p) != as.character(t0)) else {
      err <- if (s$type == "log") sqrt(mean((log(p) - log(t0))^2)) else sqrt(mean((p - t0)^2))
      lo <- r$prediction$interval_lower[id, "y"]; up <- r$prediction$interval_upper[id, "y"]; if (length(lo)) cover <- mean(t0 >= lo & t0 <= up) }
    reads <- NULL; nr <- r$fit$model_config$net_reads
    if (!is.null(nr) && "y" %in% dimnames(nr)[[2]]) reads <- colMeans(matrix(nr[, "y", ], nrow = dim(nr)[1], dimnames = list(NULL, dimnames(nr)[[3]])))
    gate <- if (length(r$fit$r_cal_gnn)) mean(r$fit$r_cal_gnn[names(r$fit$r_cal_gnn) == "y" | grepl("^y", names(r$fit$r_cal_gnn))]) else 0
    list(row = data.frame(kind, n, i, m, err, cover, sec, gate), reads = reads, useful = s$useful)
  }
  if (a[1] == "new") list(fit("default", FALSE), fit("new", TRUE)) else list(fit("old", TRUE))
}
J <- do.call(rbind, lapply(strsplit(strsplit(a[2], ",")[[1]], ":"), function(z) data.frame(kind = z[1], n = as.integer(z[2]), i = as.integer(z[3]):as.integer(z[4]))))
J <- J[order(J$i), ]; R <- parallel::mclapply(seq_len(nrow(J)), function(k) { fn <- sprintf("%s/%s_%s_%d_%d.rds", a[4], a[1], J$kind[k], J$n[k], J$i[k]); if (file.exists(fn)) return(readRDS(fn)); r <- tryCatch(one(J$kind[k], J$n[k], J$i[k]), error = function(e) paste("ERROR", J$kind[k], J$n[k], J$i[k], conditionMessage(e))); saveRDS(r, fn); r }, mc.cores = as.integer(a[3]), mc.preschedule = FALSE)
bad <- vapply(R, is.character, NA); cat("jobs", nrow(J), "failed", sum(bad), "\n"); if (any(bad)) print(head(unlist(R[bad]), 5))
