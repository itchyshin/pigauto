# Profile draws for tables with yes/no, ordered and class traits

Code: `ep_settle()`, `ep_sweeps()`, `ep_at()` in `R/tree_reml2.R` (the value and its slope), and the
`sampler = "profile"` part of `.joint_pmm_tree_draws()`. Checks: `ep_exact.R`, `ep_gaps.R`,
`ep_run.R` in this folder. The sampler itself is in `design.md`.

## 1. The value

The latent values x of the measured threshold cells are normal given the measured traits, the
covariances theta = (P, Q) and flat means. Cell i says only lo_i < x_i < hi_i. The restricted
likelihood is

    L(theta) = integral p(x, measured | theta, means) prod_i 1(lo_i < x_i < hi_i) dx d(means).

EP replaces each indicator by a constant times a normal factor in x_i with precision tau_i and
pseudo-value y_i = nu_i / tau_i. The product of all normal factors with p is what one tree pass
computes: `nll`, the minus log restricted likelihood of the pseudo-values with error variances
1 / tau_i. The constants are set so that each factor gives the same integral as its indicator
against the rest of the model (the cavity, N(m_i, v_i)):

    log Z(theta) = -nll(y, 1/tau; theta)
                   + sum_i [ log P(lo_i < N(m_i, v_i) < hi_i) - log N(y_i; m_i, v_i + 1/tau_i) ].

Everything is there already: `nll`, and m_i, v_i from the conditional mean and variance of the same
pass (`cavity()`). The means are taken out inside the pass, so m_i and v_i carry their
uncertainty and the value is of the REML form. The integral over a flat mean is finite as soon
as a trait shows two classes; the fit asks for that anyway.

Slope. log Z does not change to first order when the sites move at their fixed point (Seeger 2005).
So its slope in theta is that of -nll with the sites held fixed: the scores of the pass, no more. For
the same reason a value from sites that are off by d is off by about d^2. Values are taken at
d < 0.02 (error in 675 points: median 6e-8, largest 4e-4 log units), slopes at d < 1e-7.

Cost. The sites have to settle at every theta. They start from those of the nearest theta seen
before and are speeded up (Anderson 1965): 3 to 6 passes for a value. When sites pull hard against
each other the sweeps restart with shorter steps. If that fails too the point counts as impossible;
at d < 0.02 that happened at none of the 675 points (correlations up to 0.95, shares 0.01 to 0.99).

## 2. Identification

* A threshold trait has no scale. P_kk + Q_kk = 1 for it. In the coordinates of `design.md` its log
  total variance t_k would be a free direction. The objective pins it by a ridge, and the reference
  prior |P|^(-(K+1)/2) |Q|^(-(K+1)/2) dP dQ does not change when a row and column are rescaled. So
  t_k is exactly independent of all other coordinates (checked: the log target changes by the ridge
  alone, to 7 digits). It is left out: K(K+1) - (number of threshold columns) coordinates remain.
  The prior of the rest is the same as for measured traits: same share, correlation and
  reference terms.
* The mean is free, the cut points of an ordered trait are given (fixed from the class
  frequencies, as in the fit). Their uncertainty is not in the draws.
* A class trait with C classes enters as C columns "this class against the rest", each cut at 0. A
  model of the class itself would have C - 1 free liabilities. Here there are C, and the value is
  the probability of the pattern (one column above 0, all others below). That is a proper probability
  and comparable between covariances, but the model also gives some probability to patterns that
  cannot occur (none or two classes above 0). The data therefore push the C columns towards strong
  negative correlations, near a singular matrix, and only the ridge stops them. This belongs to the
  model of the fit, not to EP. It makes the target of tables with a class trait the hardest to draw from.
* Not covered: several rows per species (free variance of the species value, fitted cut
  scale). There `engine$ep` is NULL and the draws stay normal.

## 3. Checks of the value (`ep_exact.R`)

Against direct integration (sequential importance sampling after Genz 1992, 2e5 points, means
integrated too), 6, 9 and 12 species, three tables each. Shares 0.01, 0.2, 0.5, 0.8, 0.99; correlations
from -0.95 to 0.95 (class trait: -0.49 to 0.5), equal or opposite in the two parts. Log evidence
minus exact value, mean (lowest) by share; points with a simulation error below 0.05:

| table | share 0.01 | 0.5 | 0.8 | 0.99 |
|---|---|---|---|---|
| yes/no | -0.001 (-0.002) | -0.010 (-0.024) | -0.034 (-0.079) | -0.090 (-0.217) |
| ordered, 3 classes | 0.000 (-0.001) | -0.002 (-0.005) | -0.005 (-0.019) | -0.025 (-0.080) |
| two yes/no | -0.024 (-0.301) | -0.025 (-0.272) | -0.033 (-0.278) | -0.073 (-0.253) |
| yes/no + ordered | -0.006 (-0.115) | -0.008 (-0.099) | -0.015 (-0.089) | -0.044 (-0.223) |
| yes/no + measured | 0.000 (-0.019) | -0.002 (-0.042) | -0.006 (-0.042) | -0.019 (-0.107) |
| class, 3 classes (3 columns) | -0.004 (-0.028) | -0.012 (-0.040) | -0.036 (-0.132) | -0.107 (-0.479) |

EP is a little too low where latent values are strongly tied: a tree share near 1 or a
correlation near 1. With the points of the grid weighted by exact or by EP values, the mean share
differs by 0.008 at most between the two on average per kind of table, and the two sets of weights
overlap by about 96% or more in every table. Slopes agree with central differences to 2e-5 (relative).

## 4. Checks of the draws (`ep_gaps.R`)

One gap in a yes/no trait, 12 or 25 species, 48 tables. Exact probability of the class: the
covariances of the profile draws, weighted by exp(exact - EP evidence), and at each of them the ratio of two
exact integrals. Mean absolute error; the last column is the simulation error of the exact value itself.

| table | species | profile draws | normal draws (now) | simulation error |
|---|---|---|---|---|
| yes/no | 12 | 0.005 | 0.022 | 0.005 |
| yes/no | 25 | 0.009 | 0.028 | 0.006 |
| two yes/no | 12 | 0.013 | 0.061 | 0.015 |
| two yes/no | 25 | 0.015 | 0.070 | 0.015 |
| yes/no + measured | 12 | 0.020 | 0.121 | 0.019 |
| yes/no + measured | 25 | 0.018 | 0.039 | 0.011 |

The mean tree share is off by 0.02 with the profile draws and by 0.06 to 0.10 with the normal ones.
The exact value uses the covariances of the profile draws, so a region they never reach would
not show here. For one yes/no trait a test compares them with a grid.

The gaps are drawn from the EP approximation at each drawn theta, with sites settled there
(before: the sites of the fit for all draws).

## 5. Time and the check of the weights (`ep_run.R`)

30% gaps, five tables each, 100 draws, one core of a busy server. Seconds for the draws, mean; the
check (k-hat, effective size at least 200) was passed in all 90 tables, so no chain was run.

| table | coordinates | 100 species | 300 | 1,000 | normal draws, 1,000 |
|---|---|---|---|---|---|
| yes/no | 2 | 0.8 | 1.4 | 2.6 | 0.8 |
| measured + yes/no | 5 | 2.3 | 2.4 | 5.6 | 1.0 |
| two yes/no | 4 | 3.0 | 3.0 | 7.2 | 1.1 |
| measured + ordered | 5 | 1.7 | 2.3 | 4.2 | 0.9 |
| 2 measured + yes/no + ordered | 18 | 35 | 28 | 34 | 1.4 |
| measured + class of 3 | 17 | 45 | 33 | 81 (longest 145) | 1.4 |

With four columns the first proposal is poor (k-hat about 1) and up to 11 rounds of 1,000 points
are needed. With the defaults for measured traits (500 points, 6 rounds, stop after 2 without
success) most tables of 60 species with four columns failed. Hence the larger settings when there are
threshold traits. More than four columns was not tried. The chains of the way out are slow here (minutes).

Coordinates: a later draft of the sampler draws over a matrix of shares in place of one share per
trait. With threshold traits its target has very narrow, high peaks where the share of one trait goes
to 0 (23 log units above the typical height, with almost no mass), and the climb to the
top ends there. With one share per trait, as in `design.md`, this does not happen.

## 6. A fault in the normal draws of today

They move in the coordinates of the search, in which the scale of a threshold trait is still a free
direction (its spread is set by the ridge: SD 0.5 of the log length). A straight step there changes
the log of the diagonal but not the other elements of the row in proportion, so it changes the
correlations. In a table of two measured, one yes/no and one ordered trait (300 species) the total
correlations with a threshold trait came out at 0.38 to 0.43 (fit 0.47 to 0.50; profile draws 0.47 to
0.50), with SDs of 0.12 to 0.17 in place of 0.03 to 0.04. It does not go away with 1,000 species.
Taking that direction out of V (V - d d' / 4 for each threshold trait, d the scaling of its row) gives
means of 0.46 to 0.48 and SDs of 0.03 to 0.04. The SD of the tree share of the yes/no trait stays too small (0.06
against 0.14; 0.04 against 0.09 with 1,000 species). Two tables; not changed in the code.
