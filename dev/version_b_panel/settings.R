# Settings of the panel. `part` says which decision a setting belongs to.
grid <- function(...) expand.grid(..., stringsAsFactors = FALSE)
gaps <- c("scatter", "trait", "clade")
panel_settings <- rbind(
  grid(part = "numeric", table = c("num3", "num7"), n = c(100, 300), signal = c("weak", "strong", "mixed"),
       cor = c(0, 0.3, 0.6), gap = gaps, truth = "model"),
  grid(part = "numeric", table = "num14", n = c(100, 300), signal = c("weak", "strong"),
       cor = c(0, 0.6), gap = c("scatter", "trait"), truth = "model"),
  grid(part = "numeric", table = "num7", n = 300, signal = "strong", cor = 0.6,
       gap = c("scatter", "trait"), truth = c("curved", "ou")),
  grid(part = "numeric", table = "num7", n = 1000, signal = c("weak", "mixed"), cor = 0.6,
       gap = "trait", truth = "model"),
  grid(part = "numeric", table = "birds_num", n = 300, signal = "data", cor = NA, gap = gaps, truth = "data"),
  grid(part = "mixed", table = "mix7", n = c(100, 300), signal = c("weak", "strong", "mixed"),
       cor = c(0, 0.3, 0.6), gap = gaps, truth = "model"),
  grid(part = "mixed", table = "mix14", n = c(100, 300), signal = "strong", cor = c(0, 0.6),
       gap = c("scatter", "trait"), truth = "model"),
  grid(part = "mixed", table = "mix7", n = 300, signal = "strong", cor = 0.6,
       gap = c("scatter", "trait"), truth = c("curved", "ou")),
  grid(part = "mixed", table = "birds", n = 300, signal = "data", cor = NA, gap = gaps, truth = "data"))
panel_settings$id <- seq_len(nrow(panel_settings))
