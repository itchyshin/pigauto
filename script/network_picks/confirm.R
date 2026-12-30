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
one <- function(setting, n, p, others, x_gaps, i, which) {
  s <- make_table(n, p, others, x_gaps, i); d <- s$truth; for (v in names(d)) d[[v]][s$gaps[[v]]] <- NA
  fill <- function(method, columns = names(d), ...) {
    sec <- system.time(r <- suppressWarnings(suppressMessages(impute(d[columns], s$tree, log_transform = FALSE, seed = i, threads = 1L, verbose = FALSE, ...))))[[3]]
    f <- completed_data(r); lo <- r$prediction$interval_lower; up <- r$prediction$interval_upper; gate <- r$fit$r_cal_gnn; rd <- r$fit$model_config$net_reads
    do.call(rbind, lapply(columns, function(v) { h <- s$gaps[[v]]; if (!length(h)) return(NULL); t0 <- s$truth[[v]][h]; id <- rownames(d)[h]
      data.frame(setting, n, p, others, x_gaps, i, method, trait = v, kind = s$kind[[v]], form = s$form[[v]], rmse = sqrt(mean((f[[v]][h] - t0)^2)), cover = mean(t0 >= lo[id, v] & t0 <= up[id, v]),
        gate = if (length(gate)) gate[[v]] else NA, reads = if (is.null(rd)) NA else sum(rd[, v, ]) / dim(rd)[1], sec, row.names = NULL) }))
  }
  if (which == "old") return(fill("old", gnn = TRUE))
  res <- rbind(fill("default"), fill("new", gnn = TRUE))
  if (p > 4 && others != "pair") res <- rbind(res, fill("new, two columns", c("x", "y1"), gnn = TRUE))
  res
}
S <- rbind(data.frame(n = c(300, 1000), p = 2, others = "none", x_gaps = TRUE),
  expand.grid(n = c(300, 1000), p = c(4, 8, 16), others = c("unrelated", "straight", "half"), x_gaps = TRUE, stringsAsFactors = FALSE),
  data.frame(n = 300, p = c(2, 4, 8, 16), others = c("none", rep("unrelated", 3)), x_gaps = FALSE),
  expand.grid(n = c(300, 1000), p = c(8, 16), others = c("own", "pair"), x_gaps = TRUE, stringsAsFactors = FALSE))
S <- cbind(setting = seq_len(nrow(S)), S); J <- merge(S, data.frame(i = as.integer(b[1]):as.integer(b[2]))); J <- J[order(-J$n * J$p, J$i), ]
R <- parallel::mclapply(seq_len(nrow(J)), function(k) { r <- tryCatch(do.call(one, c(J[k, ], which = b[5])), error = function(e) paste("ERROR", paste(J[k, ], collapse = " "), conditionMessage(e)))
  if (k %% 100L == 0L) cat(format(Sys.time(), "%H:%M:%S"), "table", k, "of", nrow(J), "\n"); r }, mc.cores = as.integer(b[3]), mc.preschedule = FALSE)
bad <- !vapply(R, is.data.frame, NA); if (any(bad)) print(head(unlist(R[bad]), 10)); saveRDS(do.call(rbind, R[!bad]), b[4]); cat("tables", nrow(J), "failed", sum(bad), "\n")
