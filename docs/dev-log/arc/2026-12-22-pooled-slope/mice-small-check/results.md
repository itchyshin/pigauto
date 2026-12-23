# Small check of the mice comparison (20 datasets per setting)

Run `exp.R` from the package root and `summ.R` from this folder. MCSE is the Monte Carlo standard error.

Supported by measurement, not proved. Evidence (n = 300, 20 datasets, M = 20, mice norm unless stated):

| Check | Result |
|---|---|
| lambda 0, same code (also shows the script uses mice correctly) | slope bias -0.8% (MCSE 1.6) norm, -1.8% (1.8) pmm, coverage 0.95 / 0.90. Complete data: +0.3%. Unbiased within noise. |
| lambda 0.9, mice norm | -12.8% (MCSE 3.1), lambda hat 0.42 (truth 0.9). Matches the main run (-11.3% on 302 datasets). |
| Correlation of a filled x value with its nearest measured relative, first table per dataset | lambda 0.9: truth 0.71; mice norm 0.21, pmm 0.23; 10 eigenvectors 0.47; 30 eigenvectors 0.62; relatives' mean 0.62. lambda 0: truth 0.04, mice 0.00 to 0.06. |
| Plain OLS on the same filled tables, lambda 0.9 | slope -1.8% (MCSE 4.0), i.e. about right. Complete-data OLS coverage is 0.50 (SE ratio 0.40), so OLS is not a valid way out. |

Reading: filled values lack the closeness to relatives that real data have (0.2 against 0.7). The tree-based regression reads the added scatter as less signal (lambda hat 0.4) and the slope shrinks. The shrinkage vanishes when there is no tree signal (lambda 0) and when the analysis ignores the tree (OLS). It falls as relative information is added. This fits the explanation. What it does not show: that resemblance to relatives is the only cause. The relatives' mean matched 30 eigenvectors on resemblance (0.62) but left more bias (-6.0 against -3.7), so the match is imperfect. The vignette's "we think" is the right strength; keep it.

## 4. Would another common mice set-up do much better? Only partly.

lambda 0.9, n = 300, 20 datasets (reps 5001 to 5020 of bias_300_09, the same as in the main run), lambda estimated, true slope 0.7. MCSE of bias is about 1.5 to 3 points, coverage MCSE about 0.07, so treat as a small check.

| Set-up | Slope bias (MCSE) | Coverage | lambda hat |
|---|---|---|---|
| mice norm, 10 iterations | -12.8% (3.1) | 0.65 | 0.42 |
| mice pmm, 10 iterations | -13.6% (3.1) | 0.50 | 0.43 |
| norm, 50 iterations | -13.0% (2.9) | 0.65 | 0.41 |
| norm + 10 eigenvectors | -7.0% (2.2) | 0.80 | 0.62 |
| norm + 30 eigenvectors | -3.7% (2.0) | 0.90 | 0.78 |
| norm + mean of 5 closest relatives (x and y) | -6.0% (1.5) | 0.95 | 0.72 |
| norm + 30 eigenvectors + relatives' mean, 20 iterations | -7.6% (2.6) | 0.80 | 0.76 |
| complete data (reference) | +1.8% (1.3) | 0.95 | 0.91 |
| pigauto posterior, main run (302 datasets) | -1.2% | 0.97 | 0.89 |

- More iterations: no help.
- 30 eigenvectors: clearly better than 10, about 3.7 per cent too small, near mice's own 5 per cent line, but lambda hat still 0.78 against 0.9. Coverage 0.90 on 20 datasets is not distinguishable from 0.95 or 0.80.
- Relatives' mean: similar order, wider intervals (SE ratio 1.29).
- Piling everything in did not help, and extra predictors cost something: at lambda 0 the combined set-up was 14% too small (MCSE 2.1), and 30 eigenvectors alone made filled values correlate with relatives at 0.16 when the truth is 0.04. So extra tree variables have a price when the signal is weak.
- Conclusion: the headline (mice without tree 11 to 17 per cent too small) stands. The "with tree variables" row is a floor for a tuned mice, not a ceiling. A mice user who adds about 30 eigenvectors would probably land near -4 per cent here (20 datasets; not tested at n = 1,000, with more traits, or for coverage with enough datasets).

