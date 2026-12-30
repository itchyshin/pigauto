# Does the neural network still help when a table has many traits and only some follow a curve?
# Rscript many-traits.R <first table> <last table> <cores> <out.rds> [setting numbers, e.g. 1,5]
#
# x and all noise terms are tree traits (lambda 0.7, variance 1). A curved trait is y = 0.85 f(x) + 0.53 noise, so about 80% of its
# variance comes from the curve f: U, S, exp or an off-centre peak, a different one in each fourth table. The first trait is
# always curved. The others are unrelated to x, straight in x, or half of them curved and half straight. 30% of every column is
# hidden, at random and separately for each column; in the "x complete" settings x has no gaps.
# Table i has the same tree, x, first trait and gaps in them in every setting with the same number of species.
a <- commandArgs(TRUE); reps <- as.integer(a[1]):as.integer(a[2]); cores <- as.integer(a[3]); out <- a[4]
suppressMessages(library(pigauto)); options(pigauto.device = "cpu"); torch::torch_set_num_threads(1)

std <- function(v) (v - mean(v)) / sd(v)
curves <- list(U = function(x) std(x^2), S = function(x) std(tanh(2.5 * x)), exp = function(x) std(exp(x)), peak = function(x) std(exp(-(x - .5)^2)))
tree_trait <- function(L) { n <- nrow(L); drop(sqrt(.7) * L %*% rnorm(n) + sqrt(.3) * rnorm(n)) }

make_table <- function(n, p, others, x_gaps, i) {
  set.seed(9e5 + i); tr <- ape::rcoal(n); tr$tip.label <- paste0("s", seq_len(n))
  L <- t(chol(ape::vcv(tr, corr = TRUE) + diag(1e-9, n))); hide <- function() sample.int(n, round(.3 * n))
  shape <- names(curves)[(i - 1L) %% 4L + 1L]
  x <- tree_trait(L); y1 <- .85 * curves[[shape]](x) + .53 * tree_trait(L); gaps <- list(x = hide(), y1 = hide())
  if (!x_gaps) gaps$x <- integer(0)
  d <- data.frame(x = x, y1 = y1); kind <- c(x = "x", y1 = "curved"); form <- c(x = "x", y1 = shape)
  for (j in seq_len(p - 2L)) {
    v <- paste0("y", j + 1L); k <- if (others == "half") c("straight", "curved")[(j - 1L) %% 2L + 1L] else others
    f <- if (k == "curved") names(curves)[(i + j - 1L) %% 4L + 1L] else k; e <- tree_trait(L)
    d[[v]] <- switch(k, unrelated = e, straight = .85 * x + .53 * e, curved = .85 * curves[[f]](x) + .53 * e)
    gaps[[v]] <- hide(); kind[v] <- k; form[v] <- f
  }
  rownames(d) <- tr$tip.label
  list(tree = tr, truth = d, gaps = gaps, kind = kind, form = form)
}

one <- function(setting, n, p, others, x_gaps, i) {
  s <- make_table(n, p, others, x_gaps, i); d <- s$truth; for (v in names(d)) d[[v]][s$gaps[[v]]] <- NA
  score <- function(method, filled, sec, lo = NULL, up = NULL, gate = NULL) do.call(rbind, lapply(intersect(names(filled), names(d)), function(v) {
    h <- s$gaps[[v]]; if (!length(h)) return(NULL)
    t0 <- s$truth[[v]][h]; id <- rownames(d)[h]
    data.frame(setting, n, p, others, x_gaps, i, method, trait = v, kind = s$kind[[v]], form = s$form[[v]], rmse = sqrt(mean((filled[[v]][h] - t0)^2)),
               cover = if (is.null(lo)) NA else mean(t0 >= lo[id, v] & t0 <= up[id, v]), gate = if (length(gate)) gate[[v]] else NA, sec, row.names = NULL)
  }))
  fill <- function(method, columns = names(d), ...) {
    sec <- system.time(r <- suppressWarnings(suppressMessages(impute(d[columns], s$tree, log_transform = FALSE, seed = i, threads = 1L, verbose = FALSE, ...))))[[3]]
    score(method, completed_data(r), sec, r$prediction$interval_lower, r$prediction$interval_upper, r$fit$r_cal_gnn)
  }
  forest <- function() {
    axes <- stats::cmdscale(stats::cophenetic(s$tree)[rownames(d), rownames(d)], k = 10L); colnames(axes) <- paste0("axis", seq_len(ncol(axes)))
    set.seed(i); sec <- system.time(r <- suppressWarnings(missForest::missForest(cbind(d, axes), num.threads = 1L)))[[3]]
    score("forest", r$ximp, sec)
  }
  res <- list(fill("default"), fill("network", gnn = TRUE), forest())
  if (p >= 8) {
    # only x and the first trait: what a user could do who knows which trait follows a curve in which
    two <- c("x", "y1")
    res <- c(res, list(fill("default, two columns", two), fill("network, two columns", two, gnn = TRUE)))
    if (n == 300) res <- c(res, list(fill("network, 256 units", gnn = TRUE, hidden_dim = 256L), fill("network, 2000 epochs", gnn = TRUE, epochs = 2000L)))
  }
  res <- do.call(rbind, res)
  res$peak_gb <- as.numeric(gsub("\\D", "", grep("VmHWM", readLines("/proc/self/status"), value = TRUE))) / 1024^2
  res
}

S <- expand.grid(n = c(300, 1000), p = c(4, 8, 16), others = c("unrelated", "straight", "half"), x_gaps = TRUE, stringsAsFactors = FALSE)
S <- rbind(data.frame(n = c(300, 1000), p = 2, others = "none", x_gaps = TRUE), S,
           data.frame(n = 300, p = c(2, 4, 8, 16), others = c("none", rep("unrelated", 3)), x_gaps = FALSE))
S <- cbind(setting = seq_len(nrow(S)), S)
if (length(a) > 4L) S <- S[as.integer(strsplit(a[5], ",")[[1]]), ]
J <- merge(S, data.frame(i = reps)); J <- J[order(-J$n * J$p, J$i), ]           # (slowest first, so that the cores finish together)
if (sys.nframe() == 0L) {
  R <- parallel::mclapply(seq_len(nrow(J)), function(k) {
    r <- tryCatch(do.call(one, J[k, ]), error = function(e) paste("ERROR", paste(J[k, ], collapse = " "), conditionMessage(e)))
    if (k %% 50L == 0L) cat(format(Sys.time(), "%H:%M:%S"), "table", k, "of", nrow(J), "\n")
    r }, mc.cores = cores, mc.preschedule = FALSE)
  bad <- !vapply(R, is.data.frame, NA); if (any(bad)) print(head(unlist(R[bad]), 10)); saveRDS(do.call(rbind, R[!bad]), out)
  cat("tables", nrow(J), "failed", sum(bad), "\n")
}
