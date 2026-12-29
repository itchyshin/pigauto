# Draws from the fit for tables with classes (0.14.0)

**Problem.** With yes/no, ordered, unordered or zero-heavy traits, `multi_impute()` moved every draw of the covariances by exact
steps (Hamiltonian Monte Carlo). Each step solves the whole tree for the classes (expectation propagation), 1,000 to 2,000 times in
all. The fit itself was the same as that of `impute()`.

**Now.** Above 100 species the draws come from a normal distribution at the best fit, on the scale of log variances and Fisher z
correlations, with the curvature of the REML target (`.fit_normal()`). In directions about which the data say little, the width is
measured on the target itself at 1.5 SD on each side. This is a small profile likelihood, which Meyer and Houle (2013) advise where the
normal approximation is poor. Draws far out on the target are made again. 76 to 150 solves in all.

## Times (40 data sets, 11 mixed traits, 1 core of Totoro)

| Species | Exact steps | From the fit | `impute()` |
|--:|--:|--:|--:|
| 6,000 | 687 s | 62 s | |
| 20,000 | | 161 to 180 s | 122 s |
| 50,000 | 5,223 s | 426 s | 347 s |

## Pooled slopes against exact steps on the same tables

Ratio of standard errors, draws from the fit over exact steps (1 is right), with K columns per unordered trait:

| Species | 5 traits | 11 traits |
|--:|--:|--:|
| 60 | 0.949 | 0.961 |
| 150 | 0.991 | 0.983 |
| 400 | 1.016 | 0.988 |
| 1,000 | 1.022 | 1.014 |
| 2,500 | 0.990 | 0.974 |

At 60 species the standard errors were 4% to 5% too small, so tables with 100 species or fewer keep the exact steps. Mean slopes moved by
-0.054 to 0.024 standard errors.

@@MX@@

**Tried and not better:** another centre, one scale factor for all directions, average, expected, simulated and true curvature, a correction
for pairs of directions, and importance resampling (standard errors still 4% to 5% too small at 60 species).

## Rubin's rules against a known slope (`rowsreml/ru.R`)

@@RU@@
