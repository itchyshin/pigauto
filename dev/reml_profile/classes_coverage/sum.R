options(width = 220); dir <- "rowsreml/covclass"
S <- read.csv(file.path(dir, "settings.csv"), stringsAsFactors = FALSE); S <- cbind(id = seq_len(nrow(S)), S)
r <- lapply(list.files(file.path(dir, "full"), "rds$", full.names = TRUE), readRDS)
run <- do.call(rbind, lapply(r, `[[`, "run")); sl <- do.call(rbind, lapply(r, `[[`, "slopes")); sl <- sl[sl$term != "(Intercept)", ]
T <- do.call(rbind, lapply(1:16, function(i) readRDS(file.path(dir, sprintf("truth_%02d.rds", i)))))
T <- rbind(T, transform(T, id = id + 16L))
x <- merge(sl, T, by = c("id", "coding", "term"))
f <- function(z) { n <- nrow(z); cv <- mean(z$lo <= z$truth & z$truth <= z$hi)
  data.frame(tables = n, truth = z$truth[1], truth_mcse = z$truth_mcse[1], cover = 100 * cv, mcse = 100 * sqrt(cv * (1 - cv) / n),
    bias = mean(z$est) - z$truth[1], bias_pct = 100 * (mean(z$est) / z$truth[1] - 1), bias_mcse = sd(z$est) / sqrt(n),
    mean_se = mean(z$se), sd_est = sd(z$est), se_over_sd = mean(z$se) / sd(z$est), miss_low = 100 * mean(z$hi < z$truth), miss_high = 100 * mean(z$lo > z$truth), fmi = mean(z$fmi)) }
g <- split(x, x[c("id", "coding", "term", "arm")], drop = TRUE)
A <- do.call(rbind, lapply(g, function(z) cbind(S[S$id == z$id[1], ], z[1, c("coding", "term", "arm")], f(z))))
A <- A[order(A$id, A$coding, A$term, A$arm), ]; rownames(A) <- NULL
write.csv(A, file.path(dir, "coverage.csv"), row.names = FALSE)
B <- A; num <- vapply(B, is.numeric, TRUE); B[num] <- lapply(B[num], function(v) signif(v, 3))
cat("SETTINGS\n"); print(S, row.names = FALSE)
cat("\nWIDE (cover% / mcse / bias% / se_over_sd) per arm\n")
w <- A; w$cell <- sprintf("%5.1f (%.1f) %+6.1f%% %.2f", w$cover, w$mcse, w$bias_pct, w$se_over_sd)
W <- reshape(w[c("id", "n", "lam", "r", "type", "gaps", "coding", "term", "truth", "arm", "cell")], idvar = c("id", "n", "lam", "r", "type", "gaps", "coding", "term", "truth"), timevar = "arm", direction = "wide")
W$truth <- round(W$truth, 4); print(W, row.names = FALSE)
cat("\nPOOLED ACROSS SETTINGS (mean cover, min, max, mean bias%)\n")
P <- do.call(rbind, lapply(split(A, A[c("type", "coding", "term", "arm", "lam")], drop = TRUE), function(z) data.frame(z[1, c("type", "coding", "term", "arm", "lam")], cells = nrow(z), cover = round(mean(z$cover), 1), min = min(z$cover), max = max(z$cover), bias_pct = round(mean(z$bias_pct), 1), se_over_sd = round(mean(z$se_over_sd), 2))))
print(P, row.names = FALSE)
cat("\nRUNS by setting\n")
print(do.call(rbind, lapply(split(run, run$id), function(z) data.frame(id = z$id[1], tables = nrow(z), errors = sum(!is.na(z$error)), sec_mean = round(mean(z$sec, na.rm = TRUE), 2), sec_max = round(max(z$sec, na.rm = TRUE), 2), cpu_over_sec = round(sum(z$cpu, na.rm=TRUE) / sum(z$sec, na.rm=TRUE), 2), converged = sum(z$converged %in% TRUE), ok_false = sum(z$ok %in% FALSE), with_warning = sum(nzchar(z$warnings)), with_message = sum(nzchar(z$messages))))), row.names = FALSE)
cat("\nway x type:\n"); print(table(run$way, S$type[match(run$id, S$id)], useNA = "ifany")); cat("method:\n"); print(table(run$method, useNA = "ifany"))
for (v in c("warnings", "messages", "error", "sampling_names")) { cat("\n", v, ":\n"); t <- table(run[[v]][!is.na(run[[v]]) & nzchar(run[[v]])]); for (i in seq_along(t)) cat(t[i], "x", names(t)[i], "\n") }
