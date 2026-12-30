# confirm.R <first> <last> <cores> <out> <new|old>: the settings of study 1 with new tables, and two kinds it did not have
b <- commandArgs(TRUE); src <- readLines("../pigauto-many-traits/many-traits.R"); commandArgs <- function(...) c("1", "1", "1", "x")
eval(parse(text = src[seq_len(grep("^one <- function", src) - 1L)])); rm(commandArgs)
old_table <- make_table
make_table <- function(n, p, others, x_gaps, i) {
  if (others %in% c("none", "unrelated", "straight", "half")) return(old_table(n, p, others, x_gaps, i))
  # "own": every curved trait has a curve of its own (other centres and slopes); "pair": the first trait depends on x times y2
  s <- old_table(n, p, "unrelated", x_gaps, i); x <- s$truth$x; set.seed(5e6 + i); e <- s$truth
  if (others == "pair") { s$truth$y1 <- .85 * std(x * s$truth$y2) + .53 * tree_trait(t(chol(ape::vcv(s$tree, corr = TRUE) + diag(1e-9, n)))); s$form["y1"] <- "pair" }
  if (others == "own") for (j in seq(3, p - 1, 2)) { v <- paste0("y", j); at <- runif(1, -1.2, 1.2); w <- runif(1, .5, 1.5); g <- if (runif(1) < .5) function(z) exp(-((z - at) / w)^2) else function(z) tanh((z - at) / w * 2)
    s$truth[[v]] <- .85 * std(g(x)) + .53 * e[[v]]; s$kind[v] <- "curved"; s$form[v] <- "own" }
  s
}

orig <- pigauto:::.useful_columns
set <- function(few, level) assignInNamespace(".useful_columns", function(Y, X, seen, of, skip, level0 = 0.1, level = NULL, ...) {
  a <- setdiff(seq_len(max(of)), skip); k <- length(a); r <- orig(Y, X, seen, of, skip, level = lev(level %||% .1), ...); if (k <= few) r[a] <- TRUE; r }, "pigauto")
`%||%` <- function(a, b) if (is.null(a)) b else a
lev <- NULL
V <- list(now = c(0, 1), few1 = c(1, 1), few2 = c(2, 1), few3 = c(3, 1), l2 = c(0, 2), l3 = c(0, 3), few2l2 = c(2, 2))
one <- function(n, p, others, x_gaps, i, which) {
  s <- make_table(n, p, others, x_gaps, i); d <- s$truth; for (v in names(d)) d[[v]][s$gaps[[v]]] <- NA
  if (x_gaps == "dep") { }
  fill <- function(m, ...) { sec <- system.time(r <- suppressWarnings(suppressMessages(impute(d, s$tree, log_transform = FALSE, seed = i, threads = 1L, verbose = FALSE, ...))))[[3]]
    f <- completed_data(r); lo <- r$prediction$interval_lower; up <- r$prediction$interval_upper
    do.call(rbind, lapply(names(d), function(v) { h <- s$gaps[[v]]; if (!length(h)) return(NULL); t0 <- s$truth[[v]][h]; id <- rownames(d)[h]
      data.frame(n, p, others, i, m, trait = v, kind = s$kind[[v]], rmse = sqrt(mean((f[[v]][h] - t0)^2)), cover = mean(t0 >= lo[id, v] & t0 <= up[id, v]), sec) })) }
  if (which == "old") return(fill("old", gnn = TRUE))
  R <- fill("default")
  for (m in names(V)) { mult <- V[[m]][2]; lev <<- local({ q <- mult; function(x) x * q }); set(V[[m]][1], 1); R <- rbind(R, fill(m, gnn = TRUE)) }
  R
}
S <- rbind(data.frame(n = c(100, 300), p = 2, others = "none", x_gaps = TRUE), expand.grid(n = c(100, 300), p = c(4, 8), others = c("unrelated", "straight"), x_gaps = TRUE, stringsAsFactors = FALSE), expand.grid(n = 100, p = c(3), others = "unrelated", x_gaps = TRUE, stringsAsFactors = FALSE))
J <- merge(S, data.frame(i = as.integer(b[1]):as.integer(b[2]))); J <- J[order(-J$n * J$p), ]
R <- parallel::mclapply(seq_len(nrow(J)), function(k) tryCatch(do.call(one, c(J[k, ], which = b[5])), error = function(e) paste("ERROR", conditionMessage(e))), mc.cores = as.integer(b[3]), mc.preschedule = FALSE)
bad <- !vapply(R, is.data.frame, NA); if (any(bad)) print(head(unlist(R[bad]), 5)); saveRDS(do.call(rbind, R[!bad]), b[4]); cat("tables", nrow(J), "failed", sum(bad), "\n")
