test_that("read_tree returns every tree from a multi-tree Newick file", {
  path <- tempfile(fileext = ".tre")
  on.exit(unlink(path), add = TRUE)

  writeLines(c("(a:1,b:1,c:1);", "(a:2,b:2,c:2);"), path)
  trees <- read_tree(path)

  expect_s3_class(trees, "multiPhylo")
  expect_length(trees, 2L)
  expect_true(all(vapply(trees, inherits, logical(1), "phylo")))
})

test_that("read_tree preserves tree count and species in NEXUS files", {
  tree <- ape::read.tree(text = "((Bird_a:1,Bird_b:2):1,Bird_c:3);")
  second <- tree
  second$edge.length <- 2 * tree$edge.length
  expected <- structure(list(first = tree, second = second), class = "multiPhylo")
  path <- tempfile(fileext = ".nex")
  on.exit(unlink(path), add = TRUE)
  for (translate in c(FALSE, TRUE)) {
    ape::write.nexus(expected, file = path, translate = translate)
    read <- read_tree(path)
    expect_s3_class(read, "multiPhylo")
    expect_length(read, 2L)
    expect_identical(lapply(unname(read), function(x) x$tip.label),
                     rep(list(tree$tip.label), 2L))
    expect_equal(vapply(read, function(x) sum(x$edge.length), numeric(1)),
                 vapply(expected, function(x) sum(x$edge.length), numeric(1)))
  }
  ape::write.nexus(tree, file = path, translate = FALSE)
  single <- read_tree(path)
  expect_s3_class(single, "phylo")
  expect_identical(single$tip.label, tree$tip.label)
})
