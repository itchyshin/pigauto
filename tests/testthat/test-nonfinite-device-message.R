# On Apple Metal the device itself can return non-finite values, so the
# "non-finite output" error should also point to the CPU option there.

test_that("the non-finite message points to the CPU option on Metal only", {
  skip_if_no_libtorch()
  msg <- "GNN refinement produced non-finite output; try a lower learning rate (`lr`)."
  metal <- tryCatch(stop_nonfinite_output(torch::torch_device("mps"), msg),
                    error = conditionMessage)
  expect_match(metal, "non-finite output; try a lower learning rate", fixed = TRUE)
  expect_match(metal, 'On Apple Metal, first try options(pigauto.device = "cpu").',
               fixed = TRUE)
  for (type in c("cpu", "cuda")) {
    other <- tryCatch(stop_nonfinite_output(torch::torch_device(type), msg),
                      error = conditionMessage)
    expect_identical(other, msg)
  }
})

test_that("the refinement error on the CPU keeps its message", {
  skip_if_no_libtorch()
  mu <- torch::torch_zeros(c(3L, 1L))
  # A stand-in network that returns NaN with an open gate.
  model <- function(...) {
    list(rs = torch::torch_ones(c(3L, 1L)),
         delta = torch::torch_full(c(3L, 1L), NaN))
  }
  expect_error(
    pigauto_refine_forward(model, mu, NULL, NULL, NULL, NULL, mu, NULL, NULL,
                           1L, torch::torch_device("cpu")),
    "non-finite output; try a lower learning rate (`lr`).", fixed = TRUE)
  err <- tryCatch(
    pigauto_refine_forward(model, mu, NULL, NULL, NULL, NULL, mu, NULL, NULL,
                           1L, torch::torch_device("cpu")),
    error = conditionMessage)
  expect_false(grepl("pigauto.device", err, fixed = TRUE))
})

test_that("options(pigauto.device = \"cpu\") selects the CPU even when Metal is present", {
  skip_if_no_libtorch()
  testthat::local_mocked_bindings(
    cuda_is_available = function() FALSE,
    backends_mps_is_available = function() TRUE,
    .package = "torch"
  )
  withr::local_options(list(pigauto.device = "auto"))
  expect_identical(get_device()$type, "mps")
  withr::local_options(list(pigauto.device = "cpu"))
  expect_identical(get_device()$type, "cpu")
})
