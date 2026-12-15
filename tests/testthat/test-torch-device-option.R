test_that("the CPU option bypasses accelerator selection", {
  skip_if_no_libtorch()
  withr::local_options(list(pigauto.device = "cpu"))
  testthat::local_mocked_bindings(
    cuda_is_available = function() stop("CUDA should not be probed"),
    backends_mps_is_available = function() stop("MPS should not be probed"),
    .package = "torch"
  )
  expect_identical(get_device()$type, "cpu")
})

test_that("an invalid device option reports the accepted values", {
  withr::local_options(list(pigauto.device = "metal"))
  expect_error(get_device(), 'options\\(pigauto.device = "auto"\\)')
})
