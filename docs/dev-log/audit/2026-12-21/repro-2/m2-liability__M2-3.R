# Truncated-normal E-steps break down in the far tail (prior mean far from the observed side)
suppressMessages(pkgload::load_all(".", quiet = TRUE))
print(estep_liability_binary(1L, mu_prior = -40, sd_prior = 1))   # expect ~ +0.02 mean, positive var
print(estep_liability_binary(0L, mu_prior = 40, sd_prior = 1))
# same situation from a tiny EM sd_prior (sd=1e-4, mu=0.01): alpha = -100
print(estep_liability_binary(1L, mu_prior = -0.01, sd_prior = 1e-4))
# ordinal: class 1 (<0.5) with prior mean 40  -> true mean just below 0.5
print(estep_liability_ordinal(1L, c(0.5, 1.5), mu_prior = 40, sd_prior = 1))
# ordinal K=3 class 3 (>1.5) with prior mean -40 -> true mean just above 1.5
print(estep_liability_ordinal(3L, c(0.5, 1.5), mu_prior = -40, sd_prior = 1))
