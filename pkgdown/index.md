# pigauto: Phylogenetic Imputation by Graph AUTO-encoder

Pigauto fills missing species trait values using a phylogenetic tree.
It can also use information from other traits and, where supported,
covariates. It handles continuous, count, categorical, ordinal and
compositional data. The default is a phylogenetic baseline. An optional
graph neural network can contribute to the prediction.

**[Get started with one missing bird body mass](articles/getting-started.html).**
The tutorial uses bundled data and shows how to check the inputs, fill a
missing value and inspect the result.

## Choose a workflow

- [Impute a table with several types of traits](articles/mixed-types.html).
- [Carry uncertainty in body mass into a regression](articles/multiple-imputation.html#bird-regression).
- [Explore Sparse Joint on large trees](articles/large-tree-imputation.html) with the separate experimental preview.
- [Compare the GNN with the baseline on amphibian data](articles/validation-results.html#comparing-the-baseline-and-gnn-on-amphibian-ctmax).
- [Troubleshoot a result](articles/common-pitfalls.html).

Pigauto is experimental. See the [validation results](articles/validation-results.html)
for what has been tested and where the evidence is limited.
