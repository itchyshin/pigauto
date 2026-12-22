# Run from the package root: Rscript script/tutorials_20261221/repeated-rows-network.R
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
options(pigauto.device = "cpu", width = 110, digits = 4)
L <- "."
suppressMessages(suppressWarnings(pkgload::load_all(L, quiet = TRUE)))
data(avonet300, tree300, ctmax_sim, package = "pigauto", envir = environment())
traits <- ctmax_sim[c("species","CTmax")]; temperature <- ctmax_sim["acclim_temp"]; truth <- attr(ctmax_sim,"ctmax_truth")
set.seed(1L); hide <- sample(which(!is.na(traits$CTmax)), 100L); measured <- traits$CTmax[hide]; traits$CTmax[hide] <- NA
none <- !(ctmax_sim$species %in% ctmax_sim$species[!is.na(ctmax_sim$CTmax)])
out <- NULL
for (th in 4L) { torch::torch_set_num_threads(th); for (s in 1:5) { t0 <- proc.time()[[3]]
 r <- suppressWarnings(impute(traits, tree300, species_col="species", covariates=temperature, gnn=TRUE, epochs=200L, seed=s, verbose=FALSE))
 p <- completed_data(r)$CTmax
 o <- data.frame(threads=th, seed=s, rmse=sqrt(mean((p[hide]-measured)^2)), rmse_none=sqrt(mean((p-truth)[none]^2)), gate=as.numeric(r$fit$r_cal_gnn)[1], sec=proc.time()[[3]]-t0)
 print(o, row.names=FALSE); out <- rbind(out,o); } }
print(out)
