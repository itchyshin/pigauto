# All settings. vP, vS: slope variance that follows the tree / does not. lam: tree share of the level (total level variance 1, row variance 0.5).
g0 <- function(S, n, vP, vS, lam, kind = "main", rho = .4, z = "w", K = 1) data.frame(S, n, vP, vS, lam, rho, z, K, kind)
main <- expand.grid(S = c(50, 200), n = c(3, 8), v = c(0, .05, .2), ty = c("tree", "non"), lam = c(.3, .8), stringsAsFactors = FALSE)
main <- main[!(main$v == 0 & main$ty == "non"), ]
settings <- rbind(with(main, g0(S, n, ifelse(ty == "tree", v, 0), ifelse(ty == "non", v, 0), lam)),
  g0(200, 8, .1, .1, .5, "both"), g0(50, 8, .1, .1, .5, "both"), g0(200, 3, .1, .1, .5, "both"),
  g0(200, 8, .2, 0, .5, "rho0", 0), g0(200, 8, 0, .2, .5, "rho0", 0),
  g0(20, 3, .1, .1, .5, "small"), g0(20, 8, .1, .1, .5, "small"), g0(20, 8, 0, 0, .5, "small"),
  g0(200, 2, .1, .1, .5, "rows12"), g0(50, 2, .1, .1, .5, "rows12"), g0(200, 8, .1, .1, .5, "xconst"),
  g0(200, 8, .1, .1, .5, "raw", z = "raw"), g0(200, 8, 0, .2, .5, "raw", z = "raw"),
  g0(200, 5, .1, .1, .5, "twotrait", K = 2), g0(200, 8, .1, .1, .5, "curved"), g0(200, 15, .1, .1, .5, "ed", z = "raw", K = 2))
settings <- cbind(cell = seq_len(nrow(settings)), settings); rownames(settings) <- NULL
