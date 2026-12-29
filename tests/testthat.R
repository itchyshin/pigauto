library(testthat)
library(pigauto)

# On Windows R has stopped without a message in compiled code: where.txt, beside the output, names the test it was in.
if (.Platform$OS.type == "windows") {
  test_check("pigauto", reporter = MultiReporter$new(list(CheckReporter$new(), LocationReporter$new(file = "where.txt"))))
} else {
  test_check("pigauto")
}
