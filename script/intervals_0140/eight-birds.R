# The example of the page "visualisation", repeated: eight neighbouring birds without a mass (and shifted blocks for the other traits)
suppressMessages(library(pigauto)); data(avonet300, tree300)
one <- function(seed, k) {
  set.seed(seed); tree <- ape::keep.tip(tree300, sample(tree300$tip.label, 80))
  m <- avonet300[match(tree$tip.label, avonet300$Species_Key), c("Mass", "Wing.Length", "Trophic.Level", "Primary.Lifestyle")]
  rownames(m) <- tree$tip.label; b <- function(a) (a - 1 + k) %% 80 + 1; d <- m
  h <- b(1:8); d$Mass[h] <- NA; d$Wing.Length[b(6:13)] <- NA; d$Trophic.Level[b(4:11)] <- NA; d$Primary.Lifestyle[b(10:17)] <- NA
  r <- suppressWarnings(suppressMessages(impute(d, tree, verbose = FALSE, seed = 1, threads = 1L)))
  s <- rownames(m)[h]; lo <- r$prediction$interval_lower[s, "Mass"]; up <- r$prediction$interval_upper[s, "Mass"]
  data.frame(seed, k, species = s, mass = m$Mass[h], pred = r$prediction$imputed[s, "Mass"], lo, up, nowing = h %in% b(6:13))
}
J <- rbind(data.frame(seed = 42, k = 0:79), data.frame(seed = 1001:1400, k = (1001:1400 * 7) %% 80))
R <- parallel::mclapply(seq_len(nrow(J)), function(i) tryCatch(one(J$seed[i], J$k[i]), error = function(e) conditionMessage(e)), mc.cores = 20, mc.preschedule = FALSE)
bad <- vapply(R, is.character, NA); print(sum(bad)); if (any(bad)) print(unique(unlist(R[bad]))); d <- do.call(rbind, R[!bad]); saveRDS(d, "birds8.rds")
d$inside <- d$mass >= d$lo & d$mass <= d$up; d$set <- ifelse(d$seed == 42, "same 80 birds", "new samples")
z <- (log(d$mass) - log(d$pred)) / ((log(d$up) - log(d$lo)) / 3.92); d$z <- z
print(aggregate(inside ~ set + nowing, d, mean)); print(aggregate(inside ~ set, d, mean))
b <- aggregate(inside ~ seed + k + set, d, sum); print(table(b$set, missed = 8 - b$inside)); print(tapply(z, d$set, sd)); print(tapply(z, d$set, mean))
print(b[b$seed == 42 & b$k == 0, ]); d$group <- sub("_.*", "", d$species)
w <- aggregate(cbind(missed = !inside, n = 1) ~ species, d, sum); print(head(w[order(-w$missed), ], 12))
