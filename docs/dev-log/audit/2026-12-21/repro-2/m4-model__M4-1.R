# make_missing_splits: when floor(missing_frac * n_observed) == 0, test_idx becomes NA
suppressMessages(pkgload::load_all(".", quiet = TRUE))
X <- matrix(c(1, 2, 3, NA), 2)       # 3 observed cells; floor(0.25*3) = 0
s <- make_missing_splits(X, seed = 1)
str(s[c("val_idx", "test_idx")]); print(s$mask)
