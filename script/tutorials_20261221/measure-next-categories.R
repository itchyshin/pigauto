# Run from the package root: Rscript script/tutorials_20261221/measure-next-categories.R
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
options(pigauto.device = "cpu", width = 110, digits = 4)
L <- "."
suppressMessages(suppressWarnings(pkgload::load_all(L, quiet = TRUE)))
data(avonet300, tree300, ctmax_sim, package = "pigauto", envir = environment())
birds <- avonet300; rownames(birds) <- birds$Species_Key; birds <- birds[tree300$tip.label,-1]
sp <- rownames(birds); n <- length(sp); k <- 10L; nrand <- 4L
st <- ape::subtrees(tree300); sizes <- vapply(st, ape::Ntip, 1L); ok <- which(sizes >= 8 & sizes <= 40)
for (trait in c("Trophic.Level", "Primary.Lifestyle")) for (pattern in c("random","clade")) {
  truth <- birds[[trait]]; names(truth) <- sp
  acc <- function(obs) { x <- setNames(data.frame(truth), trait); rownames(x) <- sp; x[!obs, 1] <- NA
    pd <- preprocess_traits(x, tree300); bl <- suppressWarnings(suppressMessages(fit_baseline(pd, tree300, splits = NULL)))
    tm <- pd$trait_map[[1]]; lv <- tm$levels[max.col(bl$mu[sp, tm$latent_cols], ties.method = "first")]; ifelse(obs, TRUE, lv == as.character(truth)) }
  rk <- function(obs) { x <- setNames(data.frame(truth), trait); rownames(x) <- sp; x[!obs, 1] <- NA
    r <- structure(list(data = preprocess_traits(x, tree300), fit = list(graph = list(R_phy = NULL)), tree = tree300), class = "pigauto_result")
    suggest_next_observation(r, top_n = 1000L)$species }
  out <- NULL
  for (m in 1:30) { set.seed(m); miss <- if (pattern == "random") sample(sp, 120) else { z <- character(0); while (length(z) < 120) z <- union(z, st[[sample(ok, 1)]]$tip.label); z }
    obs <- setNames(!(sp %in% miss), sp); a0 <- mean(acc(obs)[!obs])
    ev <- function(p) { o <- obs; o[p] <- TRUE; mean(acc(o)[!obs]) }
    top <- rk(obs)[1:k]; sq <- character(0); o <- obs; for (i in 1:k) { b <- rk(o)[1]; sq <- c(sq, b); o[b] <- TRUE }
    rnd <- mean(vapply(1:nrand, function(i) ev(sample(miss, k)), 0)); out <- rbind(out, c(start = a0, top = ev(top), seq = ev(sq), random = rnd)) }
  cat(trait, pattern, "accuracy over the gaps (%):", paste(colnames(out), round(100 * colMeans(out), 1)), " wins top", sum(out[, "top"] > out[, "random"]), "seq", sum(out[, "seq"] > out[, "random"]), "of 30\n") }
