# pigauto: Phylogenetic Imputation by Graph AUTO-encoder

Pigauto fills missing species trait values using a phylogenetic tree.
It can also use information from other traits and, where supported,
covariates. It supports [mixed trait types](articles/mixed-types.html),
including continuous measurements, counts and categories. By default,
`impute()` uses the Classic phylogenetic baseline. Set `gnn = TRUE` to
include a graph neural network.

**[Get started with one missing bird body mass](articles/getting-started.html).**
The tutorial uses bundled data and shows how to check the inputs, fill a
missing value and inspect the result.

## Choose the result you need

- Use the [prediction interval in Getting Started](articles/getting-started.html#fill-the-missing-value)
  to report uncertainty for one missing measurement. Coverage depends on how
  well the calibration holdouts represent the gaps you want to fill.
- [Inspect a predictive distribution](articles/multiple-imputation.html#predict-one-missing-bird-body-mass)
  when you need draws as well as an interval.
- Explore [experimental model fitting and pooling](articles/multiple-imputation.html#fit-and-pool).
  Check the validation limits before using a pooled estimate.
- Work with a large tree using the [experimental Sparse Joint workflow](articles/large-tree-imputation.html)
  and its installation requirements.

To decide whether the optional neural network is worth training, see the
[amphibian CTmax comparison](articles/validation-results.html#comparing-the-baseline-and-gnn-on-amphibian-ctmax).
For input or output problems, start with [Common pitfalls](articles/common-pitfalls.html).

Pigauto is experimental. See the [validation results](articles/validation-results.html)
for what has been tested and where the evidence is limited.
