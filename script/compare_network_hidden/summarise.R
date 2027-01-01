# Rscript summarise.R <folder of run.R>
f <- list.files(commandArgs(TRUE)[1], full.names = TRUE)
x <- lapply(f, readRDS)
cat(length(f), "tables,", sum(vapply(x, is.null, NA)), "without a clade of 10 to 30%\n")
x <- do.call(rbind, x)
print(x[is.na(x$advice), ], row.names = FALSE)
x <- x[!is.na(x$advice), ]
wilson <- function(k, n) { p <- k / n; z <- 1.96; m <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n); sprintf("%.0f-%.0f%%", 100 * max(0, m - h), 100 * min(1, m + h)) }
one <- function(z) {
  yes <- z$advice == "use the network"; gain <- z$true <= -5; harm <- z$true > 0
  data.frame(tables = nrow(z), gain5 = sum(gain), found = sum(yes & gain), found_ci = if (any(gain)) wilson(sum(yes & gain), sum(gain)) else "",
    said_yes = sum(yes), yes_gain_under5 = sum(yes & !gain), yes_but_worse = sum(yes & harm), worst_after_yes = if (any(yes)) round(max(z$true[yes]), 1) else NA,
    true_change = round(mean(z$true), 1), test_change = round(mean(z$change), 1), weight0 = sum(z$weight == 0))
}
key <- c("gaps", "gaps_in", "test", "hides")
show <- function(by) {
  s <- split(x, do.call(paste, c(x[by], sep = " | ")))
  r <- do.call(rbind, lapply(s, one)); print(r, right = TRUE)
}
options(width = 220)
show(key); cat("\n"); show(c("shape", key))
write.csv(x, file.path(dirname(commandArgs(TRUE)[1]), "tables.csv"), row.names = FALSE)
