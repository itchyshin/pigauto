# Exploratory, after seeing the main result: the default with the square of every numeric column added as extra columns, same hidden cells.
# Seven real data sets: network on or off in pigauto 0.15.0, default settings. Rscript real.R <repeats> <cores> <out folder>
# FIXED BEFORE THE RUN (31 Dec 2026): 2,000 random species per repeat (all if fewer), 20% of the measured cells of every scored trait hidden,
# same cells for both arms, 10 repeats. Score: RMSE (log scale where TRUE below), or share wrong for classes. All data sets and traits are reported.
# RULE for a trait: "helps" if the error is on average at least 5% lower and |t| > 2 over the repeats (paired log ratio); "harms" if at least 2% higher and |t| > 2.
# The network is called useful on real data if it helps at least a quarter of the scored traits and harms fewer than it helps.
# Expected beforehand: a curve of lower heat limits (Tmin) on latitude; no expectation for the others.
a <- commandArgs(TRUE); reps <- as.integer(a[1]); cores <- as.integer(a[2]); out <- a[3]; dir.create(out, FALSE, TRUE)
suppressMessages(library(pigauto)); stopifnot(packageVersion("pigauto") == "0.15.0"); options(pigauto.device = "auto"); torch::torch_set_num_threads(1)
get1 <- function(n) { e <- new.env(); load(sprintf("real/%s_traits.rda", n), e); load(sprintf("real/%s_tree.rda", n), e); list(d = e[[paste0(n, "_traits")]], t = e[[paste0(n, "_tree")]]) }
pos <- function(x) { x[!is.na(x) & x <= 0] <- NA; x }
S <- list()                                                   # d: columns given; score: TRUE = log scale, FALSE = raw or classes; cov: covariates
b <- get1("avonet"); b$d$wing_length_mm[which(b$d$wing_length_mm < 1)] <- NA; b$d$tail_length_mm[which(b$d$tail_length_mm < 1)] <- NA
S$birds <- list(d = b$d[c("mass_g", "wing_length_mm", "beak_length_culmen_mm", "tarsus_length_mm", "tail_length_mm", "range_size_km2", "habitat_density", "migration", "trophic_level", "primary_lifestyle", "centroid_lat", "centroid_lon")], t = b$t,
  score = c(mass_g = TRUE, wing_length_mm = TRUE, beak_length_culmen_mm = TRUE, tarsus_length_mm = TRUE, tail_length_mm = TRUE, range_size_km2 = TRUE, habitat_density = FALSE, migration = FALSE, trophic_level = FALSE, primary_lifestyle = FALSE))
p <- read.csv("real/Delhey2019_plumage_lightness.csv"); rownames(p) <- p$TipLabel; data(tree_full, package = "pigauto")
S$plumage <- list(d = p[c("lightness_male", "lightness_female")], t = tree_full, score = c(lightness_male = FALSE, lightness_female = FALSE), cov = p[4:9])
b <- get1("bien"); w <- readRDS("real/bien_worldclim_covariates.rds"); w <- w[c("bio1_median", "bio4_median", "bio12_median", "bio15_median")]; w <- w[complete.cases(w), ]
b$d[] <- lapply(b$d, pos); S$plants <- list(d = b$d[rownames(w), ], t = b$t, score = sapply(b$d, function(x) TRUE), cov = w)
b <- get1("globtherm"); S$ectotherms <- list(d = b$d[1:5], t = b$t, score = c(Tmax = FALSE, Tmin = FALSE))
b <- get1("leptraits"); S$butterflies <- list(d = b$d[c("wingspan_lower", "flight_duration", "n_hostplant_families")], t = b$t, score = c(wingspan_lower = TRUE, flight_duration = TRUE, n_hostplant_families = TRUE))
b <- get1("pantheria"); S$mammals <- list(d = b$d[1:8], t = b$t, score = c(body_mass_g = TRUE, head_body_length_mm = TRUE, gestation_d = TRUE, max_longevity_m = TRUE, litter_size = TRUE, diet_breadth = FALSE, habitat_breadth = FALSE, terrestriality = FALSE))
b <- get1("amphibio"); S$amphibians <- list(d = b$d[1:6], t = b$t, score = c(body_size_mm = TRUE, body_mass_g = TRUE, diurnal = FALSE, nocturnal = FALSE, diet_breadth = FALSE, habitat = FALSE))
S <- S[c("birds","ectotherms","butterflies")]; ALL <- c("birds","plumage","plants","ectotherms","butterflies","mammals","amphibians")
J <- expand.grid(set = names(S), i = seq_len(reps), stringsAsFactors = FALSE)
one <- function(k) { set <- J$set[k]; i <- J$i[k]; f <- file.path(out, sprintf("%s-%02d.rds", set, i)); if (file.exists(f)) return(NULL); s <- S[[set]]
  set.seed(4e5 + 100 * match(set, ALL) + i); d <- s$d[rowSums(!is.na(s$d)) > 0, ]; if (nrow(d) > 2000) d <- d[sort(sample.int(nrow(d), 2000)), ]
  tr <- ape::keep.tip(s$t, rownames(d)); tr$edge.length <- pmax(tr$edge.length, 1e-6); d <- droplevels(d[tr$tip.label, ]); g <- d; H <- list()
  for (v in names(s$score)) { m <- which(!is.na(d[[v]])); H[[v]] <- sample(m, round(.2 * length(m))); g[[v]][H[[v]]] <- NA }
  num <- names(g)[sapply(g, is.numeric)]; for (v in num) { x <- g[[v]]; if (v %in% names(s$score) && s$score[[v]] || v == 'elevation_max') x <- log(pmax(x, 1e-3)); g[[paste0(v, '_sq')]] <- as.numeric(scale(x))^2 }
  arg <- list(g, tr, seed = i, threads = 1L, verbose = FALSE); if (!is.null(s$cov)) arg$covariates <- s$cov[rownames(d), , drop = FALSE]
  R <- NULL; for (net in 0L) { msg <- character(); sec <- system.time(r <- withCallingHandlers(suppressMessages(do.call(impute, c(arg, if (net) list(gnn = TRUE)))), warning = function(w) { msg <<- c(msg, conditionMessage(w)); invokeRestart("muffleWarning") }))[[3]]
    q <- completed_data(r); L <- as.data.frame(r$prediction$interval_lower); U <- as.data.frame(r$prediction$interval_upper)
    for (v in names(H)) { h <- H[[v]]; y <- d[[v]][h]; z <- q[[v]][h]; num <- is.numeric(y); lg <- num && s$score[[v]]; tf <- if (lg) function(x) log(pmax(as.numeric(x), 1e-3)) else as.numeric
      R <- rbind(R, data.frame(set, i, net, trait = v, n = length(h), numeric = num, error = if (num) sqrt(mean((tf(z) - tf(y))^2)) else mean(as.character(z) != as.character(y)), sd = if (num) sd(tf(y)) else NA,
        cover = if (num && v %in% names(L)) mean(y >= L[[v]][h] & y <= U[[v]][h]) else NA, weight = if (net) max(r$fit$r_cal_gnn[grep(paste0("^", v), names(r$fit$r_cal_gnn))]) else 0, curve = any(grepl("curv", msg)), sec)) } }
  saveRDS(R, f) }
e <- parallel::mclapply(seq_len(nrow(J)), function(k) tryCatch(one(k), error = function(e) paste(J$set[k], J$i[k], conditionMessage(e))), mc.cores = cores, mc.preschedule = FALSE)
if (length(b <- unlist(Filter(is.character, e)))) print(b); R <- do.call(rbind, lapply(list.files(out, "rds$", full.names = TRUE), readRDS))
saveRDS(R, "squares.rds"); O <- do.call(rbind, lapply(sprintf("realout/%s-%02d.rds", J$set, J$i), readRDS)); a <- O[O$net == 0, ]; b <- O[O$net == 1, ]; k <- function(x) paste(x$set, x$i, x$trait); R$off <- a$error[match(k(R), k(a))]; R$on <- b$error[match(k(R), k(b))]; stopifnot(all(R$n == a$n[match(k(R), k(a))]))
print(aggregate(cbind(off, squares = error, on) ~ trait + set, R, mean), digits = 3); cat("DONE\n")
