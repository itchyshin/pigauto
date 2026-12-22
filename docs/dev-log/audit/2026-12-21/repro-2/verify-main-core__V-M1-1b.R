# Does the M1-1 sigma2 choice reach the DEFAULT exact route (via L_var -> Sigma M-step)?
# In-memory patch only: henderson_bm_predict gets REML sigma2 when sigma2 is NULL.
pkgload::load_all(".", quiet = TRUE)
ns <- asNamespace("pigauto")
orig <- get("henderson_bm_predict", ns)
patched <- function(y, henderson, sigma2 = NULL, eps = 1e-8, cor_scale = FALSE) {
  if (is.null(sigma2)) {
    sigma2 <- get(".v_s2", envir = .GlobalEnv)(y)
  }
  orig(y, henderson, sigma2 = sigma2, eps = eps, cor_scale = cor_scale)
}
run <- function(seeds) {
  zs <- c(); sig <- c()
  for (s in seeds) {
    set.seed(s); n <- 36
    tr <- ape::rtree(n); tr$tip.label <- paste0("sp", 1:n)
    Y <- cbind(a = ape::rTraitCont(tr, "BM"), b = ape::rTraitCont(tr, "BM"))
    rownames(Y) <- tr$tip.label
    M <- Y; M[sample(length(M), 18)] <- NA; mi <- is.na(M)
    R <- phylo_cor_matrix(tr)
    assign(".v_s2", function(y) {  # REML sigma2 on correlation scale, free mean
      o <- !is.na(y); Ro <- R[o, o]; one <- rep(1, sum(o))
      m <- sum(solve(Ro, y[o])) / sum(solve(Ro, one)); e <- y[o] - m
      as.numeric(crossprod(e, solve(Ro, e))) / (sum(o) - 1) }, envir = .GlobalEnv)
    f <- suppressMessages(suppressWarnings(fit_mvn_bm_inhouse(M, tree = tr)))
    mu <- as.matrix(f$anc_recon)[tr$tip.label, ]; v <- as.matrix(f$anc_var)[tr$tip.label, ]
    zs <- c(zs, ((Y - mu) / sqrt(v))[mi]); sig <- c(sig, mean(diag(f$pars$phylocov)))
  }
  c(zsd = sd(zs), cov95 = mean(abs(zs) < 1.96), mean_diag_Sigma = mean(sig))
}
a <- run(601:625)
assignInNamespace("henderson_bm_predict", patched, "pigauto")
b <- run(601:625)
print(rbind(default_exact_as_shipped = a, exact_with_REML_sigma2_in_init = b), digits = 3)
