suppressMessages(pkgload::load_all(".", quiet = TRUE))
set.seed(77); tr <- ape::rtree(36)
b01 <- rbinom(36, 1, 0.4)
mk <- function(b) { d <- data.frame(x = rnorm(36), b = b, row.names = tr$tip.label); d$x[2:4] <- NA; d$b[c(5, 11:16)] <- NA; d }
run <- function(lbl, b, tt) {
  d <- mk(b)
  out <- tryCatch({
    r <- impute(d, tr, trait_types = tt, verbose = FALSE, seed = 3)
    m <- r$imputed_mask[, "b"]
    pc <- as.character(r$prediction$imputed[rownames(d)[m], "b"])
    cv <- r$completed$b[m]
    sprintf("class(completed)=%s; pred=%s; completed=%s; type=%s",
            class(r$completed$b)[1], paste(pc, collapse=","), paste(cv, collapse=","),
            r$data$trait_map$b$type %||% NA)
  }, error = function(e) paste("ERROR:", conditionMessage(e)))
  cat(lbl, ":", out, "\n")
}
`%||%` <- function(a,b) if (is.null(a)) b else a
run("double 0/1 + binary override", as.numeric(b01), c(b = "binary"))
run("integer 0/1 + binary override", as.integer(b01), c(b = "binary"))
run("logical + binary override", as.logical(b01), c(b = "binary"))
run("logical, no override", as.logical(b01), NULL)
run("factor, no override", factor(b01, labels = c("no","yes")), NULL)
run("double 0/1, no override", as.numeric(b01), NULL)
run("integer 0/1, no override", as.integer(b01), NULL)
