# One data set: complete table `truth`, table with gaps `x`, tree, trait types.
# Letters: y numeric, b two classes, o ordered, k three classes, c count, z zero-inflated count.
library(ape)

table_letters <- list(num3 = rep("y", 3), num7 = rep("y", 7), num14 = rep("y", 14),
                      num20 = rep("y", 20), mix7 = c("y", "y", "b", "o", "k", "c", "z"))
table_letters$mix14 <- rep(table_letters$mix7, 2)
table_letters$mix20 <- rep(table_letters$mix7, 3)[1:20]
type_names <- c(y = "continuous", b = "binary", o = "ordinal", k = "categorical",
                c = "count", z = "zi_count")

simulate_birds <- function(numeric_only) {
  e <- new.env()
  utils::data("avonet300", "tree300", package = "pigauto", envir = e)
  d <- as.data.frame(e$avonet300)
  rownames(d) <- d$Species_Key
  d <- d[e$tree300$tip.label, setdiff(names(d), "Species_Key")]
  numeric <- vapply(d, is.numeric, logical(1))
  if (numeric_only) d <- d[numeric]
  types <- vapply(d, function(v) {
    if (is.numeric(v)) "continuous" else if (is.ordered(v)) "ordinal" else
      if (length(unique(stats::na.omit(v))) == 2) "binary" else "categorical"
  }, "")
  list(truth = d, tree = e$tree300, types = types, driver = as.numeric(scale(log(d$Mass))),
       first = "Mass", log = TRUE)
}

simulate_model <- function(s) {
  n <- s$n
  tree <- rphylo(n, 1, 0)
  tree$edge.length <- tree$edge.length / max(node.depth.edgelength(tree))
  tree$tip.label <- paste0("t", seq_len(n))
  V <- vcv(tree)
  if (s$truth == "ou") {
    a <- 4
    V <- exp(-2 * a * (1 - V)) * (1 - exp(-2 * a * V)) / (1 - exp(-2 * a))
  }
  U <- chol(V + diag(1e-8, n))
  on_tree <- function() drop(crossprod(U, rnorm(n)))
  letters_j <- table_letters[[s$table]]
  share <- switch(s$signal, weak = rep(0.2, 20), strong = rep(0.9, 20),
                  mixed = rep(c(0.95, 0.1, 0.1, 0.95, 0.95, 0.1, 0.95), 3)[1:20])
  if (s$truth == "ou") share[] <- 1
  common_tree <- on_tree()
  common_other <- rnorm(n)
  bend <- function(f) if (s$truth == "curved") (f^2 - mean(f^2)) / sd(f^2) else f
  latent <- function(j, r = s$cor) {
    f <- if (j == 1) identity else bend
    sqrt(share[j]) * (sqrt(r) * f(common_tree) + sqrt(1 - r) * on_tree()) +
      sqrt(1 - share[j]) * (sqrt(r) * f(common_other) + sqrt(1 - r) * rnorm(n))
  }
  driver <- NULL
  cols <- lapply(seq_along(letters_j), function(j) {
    v <- latent(j)
    if (j == 1) driver <<- v
    switch(letters_j[j],
      y = v,
      b = factor(ifelse(v > 0.385, "yes", "no"), levels = c("no", "yes")),
      o = cut(v, c(-Inf, -0.84, 0, 0.84, Inf), labels = letters[1:4], ordered_result = TRUE),
      k = factor(c("A", "B", "C")[max.col(cbind(v, latent(j, 0), latent(j, 0)))], levels = c("A", "B", "C")),
      c = rpois(n, exp(1.5 + 0.8 * v)),
      z = { size <- latent(j); ifelse(v > -0.3, pmax(1L, rpois(n, exp(1.5 + 0.6 * size))), 0L) })
  })
  names(cols) <- paste0(letters_j, seq_along(letters_j))
  truth <- as.data.frame(cols)
  rownames(truth) <- tree$tip.label
  list(truth = truth, tree = tree, types = setNames(unname(type_names[letters_j]), names(truth)),
       driver = driver, first = names(truth)[1], log = FALSE)
}

make_gaps <- function(o, gap) {
  n <- nrow(o$truth)
  if (gap == "scatter") {
    hide <- function() runif(n) < 0.3
  } else if (gap == "trait") {
    # 30% gaps, more often where the first trait is large; the first trait is complete
    shift <- uniroot(function(c) mean(plogis(1.5 * o$driver + c)) - 0.3, c(-15, 15))$root
    hide <- function() runif(n) < plogis(1.5 * o$driver + shift)
  } else {
    nodes <- n + seq_len(o$tree$Nnode)
    tips <- lapply(nodes, function(v) extract.clade(o$tree, v)$tip.label)
    size <- lengths(tips)
    ok <- which(size >= 0.12 * n & size <= 0.38 * n)
    if (!length(ok)) ok <- which.min(abs(size - 0.25 * n))
    clade <- o$tree$tip.label %in% tips[[ok[sample.int(length(ok), 1)]]]
    hide <- function() clade
  }
  o$x <- o$truth
  for (j in names(o$truth)) {
    if (gap == "scatter" || j != o$first) o$x[[j]][hide()] <- NA
  }
  o
}

simulate_one <- function(s, seed) {
  set.seed(seed)
  o <- if (s$truth == "data") simulate_birds(s$table == "birds_num") else simulate_model(s)
  make_gaps(o, s$gap)
}
