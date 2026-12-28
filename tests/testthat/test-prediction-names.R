# Row and column names of the prediction must not depend on whether the
# network (gnn = TRUE) or the baseline alone (gnn = FALSE) made it.

make_names_data <- function(multi_obs) {
  withr::local_seed(11)
  n <- 16
  tree <- ape::rtree(n)
  m <- if (multi_obs) 2L * n else n
  df <- data.frame(
    cont = rnorm(m), cnt = as.integer(rpois(m, 5)),
    ord = ordered(sample(1:3, m, TRUE)),
    bin = factor(sample(c("a", "b"), m, TRUE)),
    cat = factor(sample(c("u", "v", "w"), m, TRUE)),
    prop = runif(m, 0.1, 0.9),
    zic = as.integer(rpois(m, 1.5) * rbinom(m, 1, 0.6)))
  comp <- matrix(rexp(m * 3), ncol = 3)
  df[c("m1", "m2", "m3")] <- as.data.frame(comp / rowSums(comp))
  for (j in c("cont", "cnt", "ord", "bin", "cat", "prop", "zic")) {
    df[sample(m, 5), j] <- NA
  }
  df[sample(m, 4), c("m1", "m2", "m3")] <- NA
  if (multi_obs) {
    df$species <- rep(tree$tip.label, each = 2)
  } else {
    rownames(df) <- tree$tip.label
  }
  list(df = df, tree = tree)
}

predict_for_names <- function(multi_obs, gnn, n_imputations) {
  d <- make_names_data(multi_obs)
  args <- list(d$df, d$tree,
               trait_types = c(prop = "proportion", zic = "zi_count"),
               multi_proportion_groups = list(mp = c("m1", "m2", "m3")),
               gnn = gnn, epochs = 2L, hidden_dim = 8L, n_gnn_layers = 1L,
               n_imputations = n_imputations, verbose = FALSE, seed = 5)
  if (multi_obs) args$species_col <- "species"
  suppressWarnings(suppressMessages(do.call(impute, args)))$prediction
}

test_that("prediction names do not depend on gnn, for all eight types", {
  skip_on_covr()   # (minutes with the unoptimised code of a coverage run; the package checks run it)
  skip_if_no_libtorch()
  skip_if_not_installed("ape")
  withr::local_options(list(pigauto.device = "cpu"))
  for (multi_obs in c(FALSE, TRUE)) {
    for (n_imp in c(1L, 3L)) {
      label <- sprintf("multi_obs = %s, n_imputations = %d", multi_obs, n_imp)
      off <- predict_for_names(multi_obs, FALSE, n_imp)
      on  <- predict_for_names(multi_obs, TRUE, n_imp)
      rows <- rownames(on$se)
      expect_false(is.null(rows), label = label)
      # Probabilities: one vector or matrix per binary / categorical /
      # zero-inflated / composition trait, labelled by row.
      # (Pooled draws, n_imputations > 1, do not report composition
      # probabilities at all, so "mp" is checked for one draw only.)
      for (nm in c("bin", "cat", "zic", if (n_imp == 1L) "mp")) {
        expected <- if (nm == "mp") rownames(on$imputed) else rows
        got <- on$probabilities[[nm]]
        got_rows <- if (is.matrix(got)) rownames(got) else names(got)
        expect_identical(got_rows, expected, info = paste(label, nm))
        expect_identical(dimnames(got), dimnames(off$probabilities[[nm]]),
                         info = paste(label, nm, "dimnames vs gnn = FALSE"))
        if (!is.matrix(got)) {
          expect_identical(names(got), names(off$probabilities[[nm]]),
                           info = paste(label, nm, "names vs gnn = FALSE"))
        }
      }
      for (slot in c("imputed", "se", "conformal_lower", "conformal_upper",
                     "imputed_latent")) {
        expect_identical(dimnames(on[[slot]]), dimnames(off[[slot]]),
                         info = paste(label, slot))
      }
    }
  }
})
