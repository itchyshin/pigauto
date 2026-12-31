# Real data: does the 0.15.0 network fill amphibian heat tolerance (CTmax, issue 260; 2,661 rows, 524 species) better than the default?
# Rscript ctmax.R <prepared.rds> <cores> <out folder>
# RULE, fixed before the run (31 Dec 2026). "Helps" = the mean of 3 network fits has an error at least 5% below the BETTER of the two fits
# without a network (default; default with the square of acclimation temperature), per row AND per species, on rows held out at random.
# Whole species held out are reported in the same way, as a second question. No tuning after seeing results; every arm is reported.
a <- commandArgs(TRUE); p <- readRDS(a[1]); cores <- as.integer(a[2]); out <- a[3]; dir.create(out, FALSE, TRUE)
suppressMessages(library(pigauto)); stopifnot(packageVersion("pigauto") == "0.15.0"); options(pigauto.device = "auto"); torch::torch_set_num_threads(1)
d <- p$data; X <- p$covariates; N <- nrow(d); X2 <- X; X2$acclimation_sq <- as.numeric(scale(X$acclimation_temp))^2
sp <- unique(as.character(d$species)); set.seed(20261231); fs <- setNames(sample(rep_len(1:5, length(sp))), sp)
folds <- list(rows = p$fold, species = unname(fs[as.character(d$species)]))
arms <- rbind(data.frame(arm = c("default", "square"), seed = 1L), expand.grid(arm = c("network", "network no layer"), seed = 1:3, stringsAsFactors = FALSE))
J <- merge(arms, expand.grid(split = names(folds), fold = 1:5, stringsAsFactors = FALSE)); J <- J[order(J$fold, J$split), ]
one <- function(k) { j <- J[k, ]; f <- file.path(out, sprintf("j%03d.rds", k)); if (file.exists(f)) return(NULL)
  h <- which(folds[[j$split]] == j$fold); t <- data.frame(species = d$species, CTmax = d$CTmax); t$CTmax[h] <- NA; msg <- character()
  arg <- list(t, p$tree, species_col = "species", covariates = if (j$arm == "square") X2 else X, log_transform = FALSE, seed = 51000L + j$seed, threads = 1L, verbose = FALSE)
  if (grepl("network", j$arm)) arg$gnn <- TRUE
  if (j$arm == "network no layer") arg$n_gnn_layers <- 0L
  s <- system.time(r <- withCallingHandlers(suppressMessages(do.call(impute, arg)), warning = function(w) { msg <<- c(msg, conditionMessage(w)); invokeRestart("muffleWarning") }))[[3]]
  i <- match(h, r$data$input_row_order)
  saveRDS(list(job = j, sec = s, msg = unique(msg), layers = r$fit$model_config$n_gnn_layers, gate = r$fit$r_cal_gnn, d = data.frame(j, row = h, species = d$species[h], y = d$CTmax[h],
    pred = completed_data(r)$CTmax[h], lo = as.data.frame(r$prediction$interval_lower)$CTmax[i], up = as.data.frame(r$prediction$interval_upper)$CTmax[i])), f) }
e <- parallel::mclapply(seq_len(nrow(J)), function(k) tryCatch(one(k), error = function(e) paste(k, conditionMessage(e))), mc.cores = cores, mc.preschedule = FALSE)
if (length(b <- unlist(Filter(is.character, e)))) print(b); cat("fits", length(list.files(out, "^j")), "of", nrow(J), "\n")
