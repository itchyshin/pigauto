test_that("tree messages match a dense canonical Gaussian calculation", {
  raw <- ape::read.tree(text = "((a:1,b:2):2,(c:0,d:1):1,e:2);")
  topology <- .sparse_tree_topology(ape::reorder.phylo(raw, "postorder"))
  expect_identical(topology$tree$tip.label, raw$tip.label)

  nodes <- setdiff(seq_len(topology$n_node), topology$root)
  edge <- topology$tree$edge
  increments <- matrix(0, nrow(edge), length(nodes))
  increments[cbind(seq_len(nrow(edge)), match(edge[, 2L], nodes))] <- 1
  has_parent <- which(edge[, 1L] != topology$root)
  increments[cbind(has_parent, match(edge[has_parent, 1L], nodes))] <- -1
  phy_var <- 1.7
  prior_precision <- crossprod(increments / sqrt(phy_var * topology$edge_length))
  weights <- c(1.5, 0, 0.9, 0, 0.5)
  rhs <- cbind(c(-1, 0, 1.2, 0, 5), c(1, 0, 1, 0, 1))
  diagonal <- c(weights, numeric(length(nodes) - length(weights)))
  canonical <- rbind(rhs, matrix(0, length(nodes) - nrow(rhs), ncol(rhs)))
  reference <- prior_precision + diag(diagonal)
  factor <- chol(reference)
  prior_factor <- chol(prior_precision)

  result <- .sparse_tree_condition(topology, weights, rhs, phy_var)
  expect_equal(result$mean[nodes, ], solve(reference, canonical), tolerance = 1e-8)
  expect_equal(result$variance[nodes], diag(chol2inv(factor)), tolerance = 1e-8)
  expect_equal(result$log_det_ratio,
               2 * sum(log(diag(factor) / diag(prior_factor))), tolerance = 1e-8)
  expect_identical(unname(result$mean[topology$root, ]), c(0, 0))
  expect_equal(result$variance[topology$root], 0)

  means_only <- .sparse_tree_condition(topology, weights, rhs[, 1L], phy_var,
                                       variance = FALSE)
  expect_equal(means_only$mean, result$mean[, 1L])
  expect_null(means_only$variance)
  expect_equal(means_only$log_det_ratio, result$log_det_ratio)

  zero_variance <- .sparse_tree_condition(topology, weights, rhs, 0)
  expect_equal(zero_variance$mean, matrix(0, topology$n_node, 2L))
  expect_equal(zero_variance$variance, numeric(topology$n_node))
  expect_equal(zero_variance$log_det_ratio, 0)
})

test_that("tree topology and row checks detect invalid inputs", {
  topology <- .sparse_tree_topology(ape::read.tree(text = "((a:1,b:2):1,c:3);"))
  y <- c(a = 1, b = NA_real_, c = 2)
  expect_identical(.sparse_tree_input(topology, y, NULL), 2L)
  expect_identical(.sparse_tree_input(topology, y, c(3, 2)), c(3L, 2L))
  expect_error(.sparse_tree_input(topology, y[c(2L, 1L, 3L)], NULL), "tip order")
  expect_error(.sparse_tree_input(topology, y, c(2, 2)), "distinct integer")
  expect_error(.sparse_tree_input(topology, y, 1.5), "integer")
  expect_error(.sparse_tree_input(topology, y, Inf), "integer")
  disconnected <- topology$tree
  disconnected$edge <- rbind(c(4, 1), c(5, 5), c(5, 2), c(4, 3))
  expect_error(.sparse_tree_topology(disconnected), "connected")
  zero <- topology$tree
  zero$edge.length[] <- 0
  expect_error(.sparse_tree_topology(zero), "positive")
})

test_that("shortlisted and all-tip predictions agree on shared targets", {
  set.seed(20261212L)
  tree <- ape::rtree(24)
  traits <- data.frame(height = stats::rnorm(24), presence = rep(c(0, 1), 12),
                       row.names = tree$tip.label)
  absent <- tree$tip.label[c(1, 3, 8, 17)]
  traits[absent, ] <- NA
  traits <- traits[rev(seq_len(nrow(traits))), , drop = FALSE]
  types <- c(height = "continuous", presence = "binary")
  shortlist <- tree$tip.label[c(17, 2, 1, 8)]
  target <- .sparse_tree_impute(traits, tree, c(shortlist, "unknown"), types)$predictions
  all <- .sparse_tree_impute(traits, tree, trait_types = types)$predictions
  expect_identical(target$species, rep(c(shortlist, "unknown"), times = 2L))
  expect_identical(target$status[target$species == "unknown"], rep("target_not_in_tree", 2))
  expect_true(all(is.na(target$estimate[target$species == "unknown"])))
  expect_identical(target$estimate[target$species == shortlist[2]],
                   c(traits[shortlist[2], "height"], traits[shortlist[2], "presence"]))
  expect_true(all(target$status[target$species %in% absent] == "imputed"))
  for (trait in names(types)) {
    selected <- target[target$trait == trait & target$species %in% shortlist, ]
    full <- all[all$trait == trait, ]
    matched <- match(selected$species, full$species)
    expect_identical(selected$estimate, full$estimate[matched])
    expect_identical(selected$variance, full$variance[matched])
  }
})

test_that("noncanonical root numbers fail before calling ape", {
  tree <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1,e:3);")
  roots <- as.integer(length(tree$tip.label) + 1:2)
  tree$edge[tree$edge == roots[1L]] <- 0L
  tree$edge[tree$edge == roots[2L]] <- roots[1L]
  tree$edge[tree$edge == 0L] <- roots[2L]
  expect_error(.sparse_tree_topology(tree), "numbered immediately after the tips")
})

test_that("uniformly changing branch units preserves tip correlation", {
  tree <- ape::read.tree(text = "((a:1,b:2):1,(c:1,d:2):1,e:3);")
  small <- tree
  small$edge.length <- 1e-16 * small$edge.length
  expected <- stats::cov2cor(ape::vcv(tree))
  topology <- .sparse_tree_topology(small)
  expect_equal(stats::cov2cor(ape::vcv(topology$tree)), expected, tolerance = 1e-12)
  raw <- .mip_build_Qc(topology$tree)
  expect_equal(unname(as.matrix(Matrix::solve(raw$Qc))[seq_len(5), seq_len(5)]),
               unname(expected), tolerance = 1e-12)
})
