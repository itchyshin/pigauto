## ----prepare------------------------------------------------------------------
library(pigauto)
data(avonet300, tree300)

traits <- avonet300["Mass"]
rownames(traits) <- avonet300$Species_Key

# Save one measured value so we can compare it with the imputed value.
target <- which(!is.na(traits$Mass))[1]
measured_mass <- traits$Mass[target]
traits$Mass[target] <- NA_real_

head(traits, 3)

## ----check--------------------------------------------------------------------
check <- check_pigauto(traits, tree300)
print(check)
data.frame(
  matched_species = check$species$matched$count,
  missing_mass = sum(is.na(traits$Mass))
)

## ----impute-------------------------------------------------------------------
result <- impute(traits, tree300, gnn = FALSE, seed = 42L, verbose = FALSE)
completed <- completed_data(result)

data.frame(
  species = rownames(traits)[target],
  measured_g = measured_mass,
  imputed_g = completed$Mass[target]
)

