# The seed must reach the random numbers of the network on every device.

test_that("the same seed gives the same random numbers and network", {
  skip_if_no_libtorch()
  dev <- get_device()
  draw <- function(f) { torch::torch_manual_seed(1L); as.numeric(f()$cpu()) }
  for (f in list(torch::torch_rand, torch::torch_randn)) {
    one <- draw(function() .torch_random(f, 50L, dev))
    expect_identical(draw(function() .torch_random(f, 50L, dev)), one)
    expect_gt(length(unique(one)), 40L)
  }
  drop <- seeded_dropout(0.25)
  x <- torch::torch_ones(4000L, device = dev)
  one <- draw(function() drop(x))
  expect_identical(draw(function() drop(x)), one)
  expect_equal(sort(unique(one)), c(0, 4 / 3), tolerance = 1e-6)
  expect_lt(abs(mean(one) - 1), 0.05)
  drop$eval()
  expect_true(all(as.numeric(drop(x)$cpu()) == 1))
  expect_length(drop$state_dict(), 0L)       # (so that saved networks still load)

  expect_true(all(as.numeric(seeded_dropout(1)(x)$cpu()) == 0))
  expect_error(seeded_dropout(-0.1), "between 0 and 1")
  expect_error(seeded_dropout(1.1), "between 0 and 1")

  # attention: the same seed, the same result; with next to no dropout, that of torch
  attention <- function(p) {
    torch::torch_manual_seed(2L)
    torch::nn_multihead_attention(8L, 2L, dropout = p, batch_first = TRUE)$to(device = dev)
  }
  z <- torch::torch_randn(c(5L, 4L, 8L))$to(device = dev)
  attn <- attention(0.3)
  one <- draw(function() seeded_self_attention(attn, z))
  expect_identical(draw(function() seeded_self_attention(attn, z)), one)
  attn <- attention(1e-9)
  one <- draw(function() seeded_self_attention(attn, z))
  attn$eval()
  expect_equal(one, as.numeric(attn(z, z, z)[[1]]$cpu()), tolerance = 1e-5)

  set.seed(1); tree <- ape::rcoal(30)
  d <- data.frame(a = rnorm(30), b = rnorm(30), row.names = tree$tip.label); d$a[1:5] <- NA
  run <- function(seed, ...) suppressWarnings(suppressMessages(impute(d, tree, gnn = TRUE, epochs = 30L, eval_every = 10L,
    warmup_epochs = 5L, hidden_dim = 8L, k_eigen = 3L, seed = seed, n_imputations = 3L, log_transform = FALSE, verbose = FALSE, ...)))
  r <- run(1L)
  expect_equal(run(1L)$prediction$imputed_latent, r$prediction$imputed_latent, tolerance = 1e-4)
  a <- lapply(1:2, function(i) run(1L, use_trait_attention = TRUE)$prediction$imputed_latent)
  expect_equal(a[[2]], a[[1]], tolerance = 1e-4)
  expect_false(isTRUE(all.equal(run(2L)$prediction$imputed_latent, r$prediction$imputed_latent, tolerance = 1e-4)))
})
