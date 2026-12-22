# code-2 P1 sparse core (preview branch codex/sparse-joint-preview at c61940ac)

Files read fully: R/sparse_tree_common.R, R/sparse_tree_gaussian.R, R/sparse_tree_binary.R,
R/tree_reml.R, R/sparse_joint.R, R/profile_dense.R. Skimmed: src/tree_reml.cpp (head only, for the
interface), R/sparse_mi.R and R/impute_sparse.R (callers).

## Numerical agreement checks (all clean)
- Gaussian REML at fixed lambda (0, 0.3, 0.9) on a 30-tip non-ultrametric tree with a zero-length
  branch and a polytomy, and on a tree with a unary root: predictions, prediction variances and
  total_var match a dense GLS / universal-kriging computation to 1e-15.
- Binary Laplace mode, latent variance and Laplace log-likelihood match a dense Newton fit to 1e-11.
- Row-order invariance of traits (shuffled data-frame rows) for the separate and joint engines: exact.
- Star tree gives "unidentified_variance_components", as intended.

## P1-001 (CONFIRMED, crash, edge case)
R/tree_reml.R:36-74 (`solve_joint`, boundary refinement). When the first REML fit ends at a lambda
limit, two optional inward restarts are run. `solve_joint(initial, refine = TRUE)` calls `stop()` if a
restart fails to converge (factr 1e3, pgtol 1e-8). The restart is only a search for a better
interior mode, so its failure aborts an already converged, valid first fit.
Scenario: two continuous traits, 30 tips, trait b = trait a + N(0, 0.001^2), 5 cells of a missing.
The first fit converges at the lambda cap; the restart at lambda = 0.99 fails; `.sparse_joint_fit()`
errors with "Sparse Joint REML did not converge". About 6 of 200 random near-redundant or
boundary draws failed in my sweep. The warning code at R/sparse_joint.R:110 ("Check redundant
traits") shows that returning with a boundary flag was intended.
Snippet: P1-001.R (instrumented optim shows call 1 start 0.5 succeeds, call 2 start 0.99 errors).
Regime: joint engine (.tree_reml), continuous pair, near-redundant or boundary lambda, n = 30.
Origin: recent (boundary refinement added in "Recheck Sparse Joint REML fits at either lambda limit", badaa68b).
Severity: error where a usable fit existed.

## Clean
No defect found in tip ordering, polytomy or zero-branch handling, tip/row alignment, binary
encode/decode, RNG use (none) or observed-cell preservation in the other scope files.
