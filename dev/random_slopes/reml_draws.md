# Draws from the REML fit

How `impute()` and `multi_impute()` fit the joint model and draw from it, and what was measured. Written
28 December 2026. Code: `R/row_model.R`, `R/row_draws.R`, `R/joint_profile_draws.R` (`.fit_sampler()`),
`src/row_fast.cpp`; for one row per species `R/tree_reml2.R` and `src/tree_fast.cpp`.

## The model

For row r of species i, y_r = X_r B + u_i + e_r. The species values u have covariance A x P + I x S: P is the
part that follows the tree (A is the tree correlation), S the part that does not. The rows have covariance W.
With one row per species there is no W. Each trait so has its own lambda, P_kk / (P_kk + S_kk).
With K traits there are K(K + 1) covariance parameters for one row per species and 1.5 K(K + 1) for several.
The regression coefficients B are integrated out, which makes the likelihood the restricted one (REML).
Weak priors on the standard deviations and correlations are added to it.

## The fit

The search uses the likelihood, its slopes and a curvature matrix. The curvature is the average information of
Gilmour, Thompson and Cullis (1995): the mean of the observed and the expected information, in which the costly
traces cancel. In the coordinates theta of the search it is

    H = J' AI J - sum_m g_m d2 m / d theta d theta'

with J the slopes of the covariance entries m, and g_m the slope of the log-likelihood for entry m.
Tests: equal to dense matrices (1e-9) and to finite differences (1e-6), `tests/testthat/test-ai-reml.R`.

The surface can have several peaks when most species have one row. The search starts from two places, and from
up to five with few repeats.

## The draws

1. The highest point of the target (likelihood times priors), and its curvature.
2. The normal distribution closest to the target: its centre and spread are moved until the mean slope of the
   target over it is zero and its precision is the mean curvature. The means are taken over max(30, p) pairs of
   points.
3. Each draw starts at a random point of that normal distribution and takes a few Hamiltonian steps on the exact
   target: 6 turns of length 3 to 6. The steps
   leave the target unchanged, so they only remove what the normal distribution misses. The draws are
   independent of each other, and no convergence check over a chain is needed.
4. Given the covariances, the gaps are drawn from their exact normal distribution.

All random numbers are made in R before the compiled steps start, so the result does not depend on the number of
threads.

## Yes/no, ordered and unordered traits (one row per species)

Their likelihood is an approximation by expectation propagation (EP; `dev/reml_profile/classes.md`), which takes
several tree passes for each point. The steps follow a cheaper target: the pseudo-values that EP gives the classes are
held as they are at the centre of the draws, so a step is one pass in compiled code. The end of a turn is then
accepted or refused with the EP target itself. The direction depends only on the place, so a turn can be walked back,
and the draws follow the EP target exactly. In our tests 68% to 82% of the turns were accepted. They take 8 turns.
The whole of `multi_impute(m = 40)` with 1,000 species, 5 traits, one of them yes/no, went from 38 s to 8.5 s.

## Covariates

With c slopes for each trait, integrating them out costs K^2 c^2 for every point. In step 3 the slopes are
drawn along with the covariances instead: b = b0 + L z, with b0 and L L' the estimate and covariance of the slopes at
the fit. Integrated over b the target is the same. Only the intercepts are then integrated out at each point.

## What was measured

Several rows per species, 200 species, one thread, seconds. "Before" is the version without average information.

| traits | fit before | fit | fit and search before | fit and search |
|--:|--:|--:|--:|--:|
| 3 | 0.065 | 0.022 | | |
| 5 | 0.30 | 0.10 | 1.75 | 0.35 |
| 8 | 1.41 | 0.55 | 7.8 | 1.6 |
| 5 (1,000 species) | 2.18 | 0.37 | 7.8 | 1.1 |
| 12 | 4.9 | 3.7 | | |

In 240 varied tables the fit was as good as before or better in 227. The 13 worse ones nearly all had very few repeats.

Forty draws with c covariates that vary within species (2c slopes for each trait), slopes integrated out or drawn
along. Error: mean distance of the means from a long run, in standard deviations.

| traits | c | integrated out, s | drawn along, s | error, integrated out | error, drawn along |
|--:|--:|--:|--:|--:|--:|
| 3 | 1 | 0.43 | 0.33 | 0.034 | 0.026 |
| 3 | 4 | 1.18 | 0.43 | 0.027 | 0.033 |
| 3 | 8 | 2.89 | 0.47 | 0.064 | 0.041 |
| 5 | 1 | 1.62 | 1.06 | 0.029 | 0.026 |
| 5 | 4 | 4.92 | 1.24 | 0.042 | 0.050 |
| 5 | 8 | 13.18 | 1.39 | 0.036 | 0.054 |

One table for each line. These errors include the noise of 400 to 1,000 draws (about 0.03 to 0.04).

## Tried and dropped

- Fewer pairs than parameters in step 2 (p/2, or 4 to 8 points with averaged average information): the search
  ran away with 5 to 12 traits.
- Many short turns (8 of length 1 to 2): the tree share of a trait with lambda near 0 or 1 came out up to 0.7 SD off.
- Four turns of length 2 to 4 with 2 traits: up to 0.3 SD off in 24 tables of 60 species; 6 turns of 3 to 6: up to 0.1.
- Twenty covariance draws behind a standard error in small tables: 4% to 7% of noise. Now 40, or 200 where they are free.

## Limits

- The compiled likelihood takes at most 24 species-level columns: 24 traits, or 12 with species slopes.
- With groups (`row_group`) the slower code in R is used, without average information in the draws.
- The largest error in one table can still be about 0.2 to 0.3 SD, for the tree share of a trait with lambda near 0 or 1.
