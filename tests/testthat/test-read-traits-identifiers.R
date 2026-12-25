test_that("read_traits rejects empty species IDs and retains valid IDs", {
  for (bad in list(NA_character_, "", " ", "\t")) {
    traits <- data.frame(taxon = c("a", bad), mass = c(10L, 20L))
    expect_error(read_traits(traits, species_col = "taxon"),
                 "Species identifiers cannot be missing or blank")
  }
  traits <- data.frame(taxon = c("Sp_2", "Sp_1"), mass = c(10L, 20L))
  path <- tempfile(fileext = ".csv")
  on.exit(unlink(path))
  write.csv(traits, path, row.names = FALSE)
  expect_identical(read_traits(path, species_col = "taxon"),
                   read_traits(traits, species_col = "taxon"))
  expect_identical(rownames(read_traits(path, species_col = "taxon")), traits$taxon)
})
