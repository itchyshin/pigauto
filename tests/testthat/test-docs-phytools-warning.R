# Issues #196 / #197 / #198 / #215: docs match the prediction object;
# phytools-missing warning names an install step.

pkg_src <- function(...) {
  file.path(testthat::test_path("../.."), ...)
}

skip_if_no_pkg_src <- function(...) {
  path <- pkg_src(...)
  if (!file.exists(path)) {
    skip(paste("source file not installed during R CMD check:", path))
  }
  path
}

test_that("visualisation uses matrix indexing and evaluate() for coverage", {
  text <- paste(readLines(skip_if_no_pkg_src("vignettes", "visualisation.Rmd")),
                collapse = "\n")
  gs <- paste(readLines(skip_if_no_pkg_src("vignettes", "getting-started.Rmd")),
              collapse = "\n")
  for (page in c(text, gs)) {
    expect_false(grepl('conformal_lower\\[\\["Mass"\\]\\]', page))
    expect_false(grepl("pred\\$conformal_coverage", page))
  }
  expect_match(text, 'conformal_lower[missing_mass, "Mass"]', fixed = TRUE)
  expect_match(text, 'conformal_upper[missing_mass, "Mass"]', fixed = TRUE)
  expect_match(text, "evaluate(result$fit)", fixed = TRUE)
})

test_that("install text identifies the required version and development fallback", {
  rd <- paste(readLines(skip_if_no_pkg_src("README.md")), collapse = "\n")
  gs <- paste(readLines(skip_if_no_pkg_src("vignettes", "getting-started.Rmd")),
              collapse = "\n")
  for (text in c(rd, gs)) {
    expect_match(text, "0.11.1", fixed = TRUE)
    expect_match(text, 'packageVersion("pigauto")', fixed = TRUE)
    expect_match(text, "itchyshin/pigauto", fixed = TRUE)
  }
  expect_match(gs, 'install.packages("pigauto")', fixed = TRUE)
  expect_match(rd, "evaluate(fit)", fixed = TRUE)
})

test_that("phytools-missing warning names an install step", {
  src <- paste(readLines(skip_if_no_pkg_src("R", "phylo_signal.R")), collapse = "\n")
  expect_true(grepl("phytools", src, ignore.case = TRUE))
  expect_true(grepl("install", src, ignore.case = TRUE))
  expect_true(grepl("install.packages", src, fixed = TRUE))
})

test_that("docs state the split-conformal clade assumption", {
  rd <- paste(readLines(skip_if_no_pkg_src("README.md")), collapse = "\n")
  vis <- paste(readLines(skip_if_no_pkg_src("vignettes", "visualisation.Rmd")),
               collapse = "\n")
  expect_true(grepl("clade", rd, ignore.case = TRUE))
  expect_match(rd, "represent errors at the predicted cells", fixed = TRUE)
  expect_match(rd, "exchangeability", fixed = TRUE)
  expect_match(vis, "exchangeable", fixed = TRUE)
  expect_match(vis, "tree position", fixed = TRUE)
})

test_that("Wave 2 coverage figures are not quoted as a new measurement", {
  # Prose only: plot code contains numbers such as `width = 0.18`.
  prose <- function(path) {
    x <- readLines(path)
    fence <- grepl("^\\s*```", x)
    x[!fence & cumsum(fence) %% 2L == 0L]
  }
  blob <- paste(c(prose(skip_if_no_pkg_src("README.md")),
                  prose(skip_if_no_pkg_src("vignettes", "getting-started.Rmd")),
                  prose(skip_if_no_pkg_src("vignettes", "visualisation.Rmd"))),
                collapse = "\n")
  isolated <- function(fig) {
    grepl(paste0("(^|[^0-9.])", gsub("\\.", "\\\\.", fig), "([^0-9]|$)"), blob)
  }
  attributed <- grepl("#215", blob) || grepl("Wave 2", blob) ||
    grepl("07abad3", blob)
  for (fig in c("0.94", "0.88", "0.79", "0.18")) {
    expect_true(!isolated(fig) || attributed, label = paste("figure", fig))
  }
})

test_that("large-tree article keeps its runnable Sparse Joint examples", {
  x <- paste(readLines(skip_if_no_pkg_src("vignettes", "articles",
                                          "large-tree-imputation.Rmd")),
             collapse = "\n")
  for (label in c("sparse-point", "matched-rmse", "large-table",
                  "read-large-table", "read-large-state")) {
    expect_match(x, paste0("```{r ", label, ","), fixed = TRUE)
  }
  expect_match(x, 'engine = "sparse_joint"', fixed = TRUE)
  expect_match(x, "qnorm(.975) * predictive_sd", fixed = TRUE)
  expect_false(grepl("script/plant_sparse", x, fixed = TRUE))
})
