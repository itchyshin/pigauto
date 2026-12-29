# Draws from the fit for tables with classes (0.14.0)

**Problem.** With yes/no, ordered, unordered or zero-heavy traits, `multi_impute()` moved every draw of the covariances by exact
steps (Hamiltonian Monte Carlo). Each step solves the whole tree for the classes (expectation propagation), 1,000 to 2,000 times in
all. The fit itself was the same as that of `impute()`.

**Now.** Above 100 species the draws come from a normal distribution at the best fit, on the scale of log variances and Fisher z
correlations, with the curvature of the REML target (`.fit_normal()`). In directions about which the data say little, the width is
measured on the target itself at 1.5 SD on each side. This is a small profile likelihood, which Meyer and Houle (2013) advise where the
normal approximation is poor. Draws far out on the target are made again. 76 to 150 solves in all.

## Times (40 data sets, 11 mixed traits, 1 core of Totoro; before the last speed-ups)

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

A repeat with the final code (final draws against exact steps on the same tables; `rowsreml/mx.R`):

| Species | Tables | Mean shift of the slopes (standard errors) | Typical shift (rms) | Ratio of standard errors | Exact steps | From the fit |
|--:|--:|--:|--:|--:|--:|--:|
| 150 | 40 | -0.007 | 0.09 | 0.971 | 142 s | 7 s |
| 400 | 20 | -0.014 | 0.09 | 0.987 | 344 s | 16 s |
| 1,000 | 6 | -0.015 | 0.07 | 0.993 | 833 s | 35 s |

**Tried and not better:** another centre, one scale factor for all directions, average, expected, simulated and true curvature, a correction
for pairs of directions, and importance resampling (standard errors still 4% to 5% too small at 60 species).

## Rubin's rules against a known slope (`rowsreml/ru.R`)

373 to 400 tables per setting, `m = 40`; Monte Carlo error about 1.1 points.

| Tables | Slope of (true value) | Too close to zero by | 95% interval holds: completed data sets | Without any gaps | Species without gaps only |
|:--|:--|--:|--:|--:|--:|
| Classes, gaps at random, 150 species | number (0.5) | -0.016 | 97.3% | 95.2% | 93.1% |
|  | class B (0.5) | 0.088 | 97.1% | 94.2% | 96.0% |
|  | class C (-0.4) | 0.065 | 95.5% | 93.9% | 94.2% |
|  | yes/no (0.4) | 0.065 | 95.5% | 94.4% | 95.5% |
| the same, 400 species | number (0.5) | -0.012 | 97.0% | 94.9% | 94.4% |
|  | class B (0.5) | 0.056 | 93.9% | 94.4% | 91.9% |
|  | class C (-0.4) | 0.040 | 94.9% | 94.7% | 94.2% |
|  | yes/no (0.4) | 0.031 | 94.9% | 95.2% | 92.4% |
| Classes, gaps depend on a complete trait, 150 species | number (0.5) | -0.015 | 94.9% | 95.4% | 92.8% |
|  | class B (0.5) | 0.088 | 96.2% | 94.1% | 93.6% |
|  | class C (-0.4) | 0.053 | 95.4% | 93.8% | 93.6% |
|  | yes/no (0.4) | 0.050 | 97.1% | 94.4% | 94.6% |
| the same, 400 species | number (0.5) | -0.008 | 96.2% | 95.0% | 94.0% |
|  | class B (0.5) | 0.054 | 94.7% | 94.5% | 93.7% |
|  | class C (-0.4) | 0.026 | 95.0% | 94.7% | 94.0% |
|  | yes/no (0.4) | 0.026 | 97.0% | 95.2% | 93.2% |
| Numbers only, 150 species | number (0.5) | 0.014 | 94.2% | 94.0% | 90.8% |
| the same, 400 species | number (0.5) | 0.004 | 95.0% | 95.2% | 95.2% |
| Classes, 100 species with three rows each | number (0.5) | -0.005 | 96.0% | 94.2% | 96.2% |
|  | class B (0.5) | 0.062 | 94.5% | 94.0% | 95.2% |
|  | class C (-0.4) | 0.036 | 94.8% | 95.0% | 91.8% |
|  | yes/no (0.4) | 0.021 | 95.5% | 95.8% | 94.8% |
