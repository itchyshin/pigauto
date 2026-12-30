# The worked example of the network page: Rscript growth.R page growth_page.rds
# The same on 100 new versions of its data: Rscript growth.R repeat growth_repeat.rds <cores>
suppressMessages(library(pigauto)); options(pigauto.device = "cpu"); torch::torch_set_num_threads(1)
source(file.path(Sys.getenv("PIGAUTO_SOURCE", "../.."), "data-raw/make_growth_sim.R")); data(tree300)
typical_error <- function(predicted, hidden) exp(sqrt(mean(log(predicted / hidden)^2)))
one <- function(d, s) {
  set.seed(s); hidden <- sample(300, 90); g <- data.frame(growth = d$growth, row.names = d$species); g$growth[hidden] <- NA
  x <- d[c("temperature", "rainfall", "nitrogen", "elevation")]; t0 <- d$growth[hidden]; z <- as.data.frame(scale(x))
  curves <- cbind(x, setNames(z^2, paste0(names(z), "_squared")), as.data.frame(model.matrix(~ .^2 - 1, z)[, 5:10]))
  f <- function(x, ...) {
    tt <- system.time(r <- suppressWarnings(suppressMessages(impute(g, tree300, covariates = x, seed = s, verbose = FALSE, threads = 1L, ...))))[[3]]
    p <- completed_data(r)$growth[hidden]; i <- d$species[hidden]
    lo <- r$prediction$interval_lower[i, "growth"]; up <- r$prediction$interval_upper[i, "growth"]
    list(e = typical_error(p, t0), cover = mean(t0 >= lo & t0 <= up), sec = tt, p = p, gate = r$fit$r_cal_gnn[["growth"]])
  }
  off <- f(x); on <- f(x, gnn = TRUE); sq <- f(curves)
  k <- cbind(y = log(g$growth), curves); lm1 <- exp(predict(lm(y ~ ., k), k[hidden, ]))
  list(row = data.frame(s, off = off$e, on = on$e, squares = sq$e, regression = typical_error(lm1, t0),
         guess = typical_error(exp(mean(k$y, na.rm = TRUE)), t0), cover_off = off$cover, cover_on = on$cover, gate = on$gate, sec_off = off$sec, sec_on = on$sec),
       points = data.frame(hidden, off = off$p, on = on$p))
}
a <- commandArgs(TRUE)
if (a[1] == "page") { z <- one(simulate_growth(tree300, 1), 1); print(z$row, digits = 3); saveRDS(z, a[2]) } else {
  R <- parallel::mclapply(1001:1100, function(s) tryCatch(one(simulate_growth(tree300, s), s)$row, error = conditionMessage), mc.cores = as.integer(a[3]), mc.preschedule = FALSE)
  bad <- !vapply(R, is.data.frame, NA); cat("failed", sum(bad), "\n"); if (any(bad)) print(R[bad][[1]]); R <- do.call(rbind, R[!bad]); saveRDS(R, a[2])
  print(colMeans(R), digits = 3); print(c(better_than_default = mean(R$on < R$off), better_than_squares = mean(R$on < R$squares), better_than_regression = mean(R$on < R$regression), gate_zero = mean(R$gate == 0)))
}
