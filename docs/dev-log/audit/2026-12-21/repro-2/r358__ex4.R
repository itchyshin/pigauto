suppressMessages(pkgload::load_all("src", quiet=TRUE))
data(avonet300, tree300)
bird_traits <- avonet300[c("Mass", "Wing.Length")]
rownames(bird_traits) <- avonet300$Species_Key
set.seed(42)
held_out <- sample(rownames(bird_traits), 30)
training <- bird_traits
training[held_out, ] <- NA
t0<-Sys.time()
classic <- impute(training, tree300, gnn = FALSE, verbose = FALSE)
print(Sys.time()-t0)
training_median <- c(Mass = median(training$Mass, na.rm = TRUE), Wing.Length = median(training$Wing.Length, na.rm = TRUE))
truth <- bird_traits[held_out, , drop = FALSE]
predicted <- classic$completed[held_out, names(truth), drop = FALSE]
scaled_rmse <- function(o,p,tv) sqrt(mean((o-p)^2))/sd(tv,na.rm=TRUE)
print(c(scaled_rmse(truth$Mass, training_median["Mass"], training$Mass), scaled_rmse(truth$Mass, predicted$Mass, training$Mass), scaled_rmse(truth$Wing.Length, training_median["Wing.Length"], training$Wing.Length), scaled_rmse(truth$Wing.Length, predicted$Wing.Length, training$Wing.Length)))
