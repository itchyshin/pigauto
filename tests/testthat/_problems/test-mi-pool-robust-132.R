# Extracted from test-mi-pool-robust.R:132

# test -------------------------------------------------------------------------
sp <- paste0("s", 1:4)
L  <- c("low", "med", "high")
mk <- function(v) ordered(L[v], levels = L)
draws <- list(
    list(imputed = data.frame(row.names = sp, m = mk(c(1, 2, 3, 1)))),
    list(imputed = data.frame(row.names = sp, m = mk(c(1, 2, 3, 1)))),
    list(imputed = data.frame(row.names = sp, m = mk(c(1, 2, 3, 2)))),
    list(imputed = data.frame(row.names = sp, m = mk(c(2, 2, 3, 2)))),
    list(imputed = data.frame(row.names = sp, m = mk(c(3, 2, 3, 2))))
  )
latents <- replicate(5L, matrix(0, nrow = 4, ncol = 1), simplify = FALSE)
trait_map <- list(list(
    name = "m", type = "ordinal",
    levels = L,
    latent_cols = 1L
  ))
pool_fn <- getFromNamespace("pool_imputations", "pigauto")
out_mode <- pool_fn(draws, latents, trait_map, pool_method = "mode")
