test_that("the three nearest donors are those of a full sort for every species", {
  slow <- function(near, turn, donor) vapply(seq_along(near), function(i) {
    donor[order(abs(near[donor] - near[i]), turn[donor])[rep_len(seq_len(min(3L, length(donor))), 3L)]]
  }, integer(3))
  set.seed(1)
  for (r in 1:200) {
    n <- sample(3:60, 1)
    near <- switch(1 + r %% 4, runif(n), sample(0:3, n, TRUE) / 4, rep(0.5, n), round(rnorm(n), 1))
    turn <- sample(n); donor <- sort(sample(n, sample(n, 1)))
    expect_identical(.three_nearest(near, turn, donor), slow(near, turn, donor))
  }
})
