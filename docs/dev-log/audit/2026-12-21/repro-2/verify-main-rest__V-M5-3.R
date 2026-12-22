# Verify M5-3: count conformal draw centre uses log1p(round(decoded)) not the latent prediction.
# Synthetic pred object: two missing cells whose latent predictions imply counts 0.55 and 1.45
# (both decode to the integer 1). Latent-centred draws would differ; rounded-centred draws coincide.
suppressMessages(pkgload::load_all(".", quiet = TRUE))
tm <- list(name = "cnt", type = "count", latent_cols = 1L, mean = 0, sd = 1)
z <- log1p(c(0.55, 1.45, 3))                    # latent predictions (mean 0, sd 1)
dec <- as.integer(pmax(round(expm1(z)), 0))     # what predict() puts in $imputed
pred <- list(imputed = data.frame(cnt = dec),
             imputed_latent = matrix(z, ncol = 1, dimnames = list(NULL, "cnt")),
             se_latent = matrix(0.3, 3, 1, dimnames = list(NULL, "cnt")),
             conformal_scores = c(cnt = 0.3 * 1.96),
             probabilities = list())
mask <- matrix(TRUE, 3, 1, dimnames = list(NULL, "cnt"))
cat("decoded point estimates:", dec, "\n")
draws <- sapply(1:4000, function(i) .sample_conformal_draw(pred, mask, list(cnt = tm), seed_i = 1000L + i)$cnt)
cat("P(draw == 0) per cell, rounded-centre (current):", round(rowMeans(draws == 0), 3), "\n")
cat("P(draw == 0) per cell if centred on latent     :", round(pnorm(log(1.5), z, 0.3), 3), "\n")
cat("P(draw == 0) per cell under current centre log1p(1):", round(pnorm(log(1.5), log1p(dec), 0.3), 3), "\n")
cat("mean draw per cell:", round(rowMeans(draws), 3), "\n")
# Ordinal branch (same pattern): latent integer-scale predictions 0.6 and 1.4 both decode to level "b"
tmo <- list(name = "ord", type = "ordinal", latent_cols = 1L, mean = 0, sd = 1, levels = c("a","b","c"))
zo <- c(0.6, 1.4)
predo <- list(imputed = data.frame(ord = factor(c("b","b"), levels = tmo$levels, ordered = TRUE)),
              imputed_latent = matrix(zo, ncol = 1, dimnames = list(NULL, "ord")),
              se_latent = matrix(0.4, 2, 1, dimnames = list(NULL, "ord")),
              conformal_scores = c(ord = 0.4 * 1.96), probabilities = list())
masko <- matrix(TRUE, 2, 1, dimnames = list(NULL, "ord"))
dr <- sapply(1:4000, function(i) as.character(.sample_conformal_draw(predo, masko, list(ord = tmo), seed_i = 5000L + i)$ord))
cat("ordinal P(level a) current:", round(rowMeans(dr == "a"), 3), " latent-centred:", round(pnorm(0.5, zo, 0.4), 3), "\n")
