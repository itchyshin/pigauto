# Rscript run.R <old|exact|B> <setting id> <block> <outdir>
# The library is chosen with R_LIBS, so that `old` runs on 0.13.0 itself.
a <- commandArgs(TRUE)
method <- a[1]; id <- as.integer(a[2]); block <- as.integer(a[3]); out <- a[4]
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
source(file.path(here, "settings.R")); source(file.path(here, "simulate.R"))
suppressMessages(library(pigauto))
torch::torch_set_num_threads(1)
s <- panel_settings[id, ]
if (method == "B") options(pigauto.mar_shift = TRUE)

score <- function(o, p) {
  one <- function(j) {
    h <- which(is.na(o$x[[j]]) & !is.na(o$truth[[j]]))
    if (!length(h)) return(NULL)
    truth <- o$truth[[j]][h]; type <- o$types[[j]]; fill <- p$imputed[[j]][h]
    pr <- p$probabilities[[j]]
    if (type %in% c("continuous", "count", "zi_count")) {
      g <- if (type != "continuous") log1p else if (o$log) log else identity
      if (type == "zi_count" && !is.null(p$expected_counts)) fill <- p$expected_counts[[j]][h]
      sdv <- sd(g(o$truth[[j]]), na.rm = TRUE)
      e <- (g(fill) - g(truth)) / sdv
      m <- c(error = sqrt(mean(e^2)), shift = mean(e))
      if (type == "zi_count") {
        # log1p(mean) is above mean(log1p), so compare with the mean of log1p(count)
        tm <- p$trait_map[[which(vapply(p$trait_map, `[[`, "", "name") == j)]]
        size <- p$imputed_latent[h, tm$latent_cols[2]] * tm$sd[1] + tm$mean[1]
        e2 <- (pr[h] * size - g(truth)) / sdv
        m <- c(m, error_log = sqrt(mean(e2^2)), shift_log = mean(e2), shift_zero = mean(pr[h] - (truth > 0)))
      }
      if (type == "continuous") {
        tm <- p$trait_map[[which(vapply(p$trait_map, `[[`, "", "name") == j)]]
        k <- tm$latent_cols[1]
        z <- (g(truth) - tm$mean[1]) / tm$sd[1]
        m <- c(m, cover_se = mean(abs(z - p$imputed_latent[h, k]) <= 1.96 * p$se_latent[h, k]),
               cover_conformal = mean(truth >= p$conformal_lower[h, j] & truth <= p$conformal_upper[h, j]))
      }
    } else if (type == "binary") {
      y <- as.character(truth) == levels(o$truth[[j]])[2]
      m <- c(error = mean((pr[h] - y)^2), right = mean(as.character(fill) == as.character(truth)))
    } else if (type == "ordinal") {
      L <- levels(o$truth[[j]])
      m <- c(error = mean(abs(match(as.character(fill), L) - match(as.character(truth), L))),
             right = mean(as.character(fill) == as.character(truth)))
    } else {
      P <- pr[h, , drop = FALSE]
      m <- c(error = mean(rowSums((P - outer(as.character(truth), colnames(P), "=="))^2)),
             right = mean(as.character(fill) == as.character(truth)))
    }
    data.frame(trait = j, type = type, metric = names(m), value = unname(m))
  }
  do.call(rbind, lapply(names(o$truth), one))
}

rows <- list()
for (i in 1:10) {
  seed <- 20270000 + 100000 * id + 10 * (block - 1) + i
  o <- simulate_one(s, seed)
  zi <- names(o$types)[o$types == "zi_count"]
  args <- list(o$x, o$tree, log_transform = o$log, seed = 1, verbose = FALSE,
               trait_types = if (length(zi)) setNames(rep("zi_count", length(zi)), zi))
  if (method == "exact") args$predict_method <- "exact"
  t0 <- proc.time()[[3]]
  r <- tryCatch(suppressWarnings(suppressMessages(do.call(impute, args))), error = identity)
  secs <- proc.time()[[3]] - t0
  res <- if (inherits(r, "error")) {
    message("seed ", seed, ": ", conditionMessage(r))
    data.frame(trait = "", type = "", metric = "failed", value = 1)
  } else {
    score(o, r$prediction)
  }
  rows[[i]] <- cbind(id = id, block = block, seed = seed, method = method, res, secs = secs)
  write.csv(do.call(rbind, rows), file.path(out, sprintf("%s_%d_%d.csv", method, id, block)), row.names = FALSE)
}
