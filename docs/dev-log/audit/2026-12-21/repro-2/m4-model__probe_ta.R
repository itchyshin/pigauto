suppressMessages(pkgload::load_all(".", quiet = TRUE))
m <- ResidualPhyloDAE(p_latent=5L, hidden=16L, k_eigen=3L, cov_dim=2L, use_trait_attention=TRUE, n_user_cov=0L)
x <- torch::torch_randn(10,5); co <- torch::torch_randn(10,3); cv <- torch::torch_randn(10,2)
adj <- torch::torch_eye(10)
o <- m(x, co, cv, adj, baseline_mu=torch::torch_zeros(10,5)); print(o$shape)
# multi-obs with species lacking observations
o2sp <- torch::torch_tensor(c(1,1,2,2,2,4,4,5,5,5), dtype=torch::torch_long())
m2 <- ResidualPhyloDAE(p_latent=5L, hidden=16L, k_eigen=3L, cov_dim=2L, n_user_cov=2L)
o <- m2(x, torch::torch_randn(6,3), cv, torch::torch_eye(6), obs_to_species=o2sp, baseline_mu=torch::torch_zeros(10,5)); print(o$shape)
