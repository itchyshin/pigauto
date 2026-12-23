# Pooled slopes: results of steps 2 to 4

Plan: [2026-12-22-pooled-slope-plan.md](../2026-12-22-pooled-slope-plan.md). Code: `script/pooled_slope/` at
commit 35927dbe (steps 2 and 3) and 177bd630 (step 4). Run on the DRAC cluster Fir, 22 December 2026.

**Step 4, the full test, is at the end of this page.** In short: with lambda estimated, four of six
settings met our criteria, one failed (on bias) and one was undecided; see
[Step 4](#step-4-the-full-test).

## Step 2: why are pooled slopes slightly too small?

Most of the bias comes from how the model's parameters are estimated. When we gave pigauto the true
parameters, the bias was no longer detectable with 300 species, and about three quarters of it went away with
1,000 species and a lambda of 1. With 1,000 species and a lambda of 0.9 the bias was small already, and the
true parameters made no clear difference.

The bias is small: at most about 2% of the slope. In these data 94% to 97% of the usual 95% intervals
contained the true slope (lambda estimated).

The true slope is 0.7, both traits have 30% gaps, and lambda is estimated in the regression. The table gives
the mean difference from the slope with no values missing (Monte Carlo standard error in brackets).

| Species | Lambda | Datasets | Usual pigauto draws | True parameters given |
|--:|--:|--:|--:|--:|
| 300 | 1 | 304 | -0.0113 (0.0020) | +0.0005 (0.0015) |
| 300 | 0.9 | 302 | -0.0071 (0.0022) | +0.0011 (0.0015) |
| 1,000 | 1 | 288 | -0.0062 (0.0010) | -0.0016 (0.0008) |
| 1,000 | 0.9 | 275 | -0.0026 (0.0011) | -0.0019 (0.0008) |

At a lambda of 1, giving the true parameters moved the slope by +0.0118 (0.0013) with 300 species and by
+0.0046 (0.0008) with 1,000. The results with lambda fixed at 1 in the regression agree.

We learned three more things.

1. Uncertainty in the parameters is not the cause. With each parameter held at its average estimate, the bias
   was about the same (-0.0129 and -0.0066 at a lambda of 1). Those intervals were too narrow, though (coverage
   90% to 94%), so the usual draws are still the right choice.
2. A lambda of exactly 1 makes the bias worse, but is only part of the cause. In datasets that differed only in
   lambda, 0.9 gave a smaller bias (by 0.0040 with 300 species and 0.0034 with 1,000), but not zero with 300.
3. At a lambda of 1 with 300 species, the cause is the part of the variation that does not follow the tree. All
   variation follows the tree there, but pigauto still estimates a little outside it, and gives it a correlation
   of about 0.3 between the traits, not 0.7. (An earlier version of this note called this a guess. We have since tested it.)

The test used 150 of the same datasets, with some parameters set to their true values and the others to their
estimates. Lambda is estimated in the regression. Differences are from the slope with no values missing
(`swap_summary.csv`).

| Parameters used to fill the gaps (300 species, lambda 1) | Difference in slope (standard error) |
|---|--:|
| All true | +0.0010 (0.0020) |
| Only the part outside the tree estimated | -0.0162 (0.0023) |
| The same, with its correlation set to 0.7 | -0.0051 (0.0022) |
| Only the part along the tree estimated | +0.0050 (0.0031) |
| Both estimated | -0.0133 (0.0030) |

So the wrong correlation explains about two thirds of the shift.

We then ran the same test on all the datasets of the other three settings (`swap_summary_larger.csv`). The
table gives the change in the slope when one part is estimated, compared with all parameters true.

| Species | Lambda | Datasets | Part outside the tree estimated | Part along the tree estimated | Both |
|--:|--:|--:|--:|--:|--:|
| 1,000 | 1 | 288 | -0.0083 (0.0003) | +0.0037 (0.0008) | -0.0049 (0.0008) |
| 300 | 0.9 | 302 | -0.0052 (0.0018) | -0.0042 (0.0012) | -0.0097 (0.0015) |
| 1,000 | 0.9 | 275 | +0.0003 (0.0010) | -0.0013 (0.0008) | -0.0012 (0.0008) |

- With 1,000 species and a lambda of 1 the cause is the same, only smaller. The estimated correlation was
  again 0.3 on average, and setting it to 0.7 removed about two thirds of the shift.
- With 300 species and a lambda of 0.9 both parts add to the bias, and the average correlation (0.66) was nearly right.
- With 1,000 species and a lambda of 0.9 there is no clear shift to explain.

With true parameters the intervals were too wide (coverage 100%). This is expected: these draws use
information that the analysis does not have. Nobody can use this version with real data.

### What went wrong

- We stopped the study at 112 processor hours. We had estimated 75, and the plan says to stop at 1.5 times the
  estimate. 1,391 of 1,600 datasets had been computed.
- 222 of those were saved as empty files, probably because the disk quota on the cluster was reached. We analysed the
  other 1,169 (275 to 304 per setting, not 400). Later datasets were lost more often. The
  bias at a lambda of 1 was the same whether or not a dataset's partner was lost, so we see no sign that the losses changed the
  result. The script reported these datasets as finished; it now reads each file back and stops if it was not saved.

## Step 3: the short trial

We ran 20 new datasets in each of the six settings of the full test.

| Question | Answer |
|---|---|
| Did every dataset finish, and the sampler converge? | Yes, all 120 |
| Does our fast regression agree with `corPagel()` at the same lambda? | Yes, in all 240 tables (differences below 1e-14) |
| And when `corPagel()` estimates lambda itself? | Yes in 239 tables. In one, `corPagel()` went slightly above 1 (1.007), where ours stops, and the slopes differed by 0.008 |
| What did it cost? | 8.3 processor hours; we had estimated 5 |

The full test would need about 1,640 processor hours at these speeds, not 910: a little over 8 hours
on 200 cores.

The trial does not tell us whether pooled slopes are reliable. Twenty datasets per setting are far too few.

## Added later the same day: mice on the same datasets

mice 3.19.0 filled the 1,169 datasets of step 2 (50 tables, 10 iterations), and every table got the same
regression and pooling as pigauto's. No dataset of the full test was used. Numbers: `mice_summary.csv` and
`mice_results.csv.gz`; script: `script/pooled_slope/compare_mice.R`. With lambda estimated:

- mice without the tree (its default method, or Bayesian regression): slopes 11% to 17% too small, coverage 27%
  to 71%.
- mice with the first ten tree eigenvectors: 6% to 12% too small, coverage 41% to 89%.
- pigauto: at most 1.6% too small, coverage 94% to 97%.

The mean estimated lambda was 0.40 to 0.50 after mice without the tree, and 0.89 to 1.00 after pigauto. The
data come from pigauto's own model, with only two traits, so this is not a general ranking.

## Added later the same day: two trial fixes for the small bias

Step 2 left a small bias at the strongest phylogenetic signal. We tried two different priors for the
residual (non-phylogenetic) part of the model, in trial code that is not in the package:

- **First fix (`corr`):** the residual correlation between two traits is expected to be close to their
  correlation along the tree.
- **Second fix (`scale`):** the residual variation is expected to be small.

The first fix makes an assumption that can be wrong, so we tested both where it holds (three settings) and
where it does not (five settings). Each setting had 120 datasets of 300 species and two traits, with 100
completed tables per dataset. All 3,840 jobs finished and every sampler converged. Bias is measured against the
same imputation with the true parameters. We fixed the rules before the run: a change of less than 0.003 in the
size of the bias counts as no meaningful difference.

| Trial fix | Better | No meaningful difference | Unclear | Worse |
|---|---|---|---|---|
| First | 1 | 0 | 4 | 3 |
| Second | 0 | 8 | 0 | 0 |

- The first fix reduced the bias from -0.016 to -0.011 at lambda 1 (true slope 0.70). It made the bias larger in
  three of the five settings where its assumption is wrong, at worst from 0.009 to 0.027.
- It moved the slope upwards in all eight settings, by 0.002 to 0.018. So it helps only where the slope is
  already too small.
- The second fix made no meaningful difference anywhere.

**We adopt neither, and the package is unchanged.** Numbers: `harm_summary.csv`. A second script, written
separately, gave the same 16 verdicts from the raw files.

One preliminary rule was waived before the main run, after we had seen that it failed. It asked two versions of
the analysis to agree in the sign of a bias that should be zero. They disagreed in one setting (t = 1.3 and
-0.7). Chance alone would break this rule in about a third of such tests. The main preliminary rule, no t value above 3,
was met (largest 1.8).

## Step 4: the full test

Run on the DRAC cluster Fir on 22 December 2026, from commit 177bd630 of the plan's code
(`script/pooled_slope/`, frozen before the run). The pass rule is in
`script/pooled_slope/judge.R`, and we wrote it down before any result existed. We had run a
20-dataset trial of the same settings first (step 3).

### Short answer

With lambda estimated in the regression, pooled slopes from posterior draws met all three criteria in
four of six settings (all four with a lambda of 0.5), failed in one and were undecided in one. The
failure (lambda 0.9, 300 species) was on bias only: the slope was 1.16% too small, which is 0.146 SD of
the estimates against a limit of 0.1. Coverage and the standard error were fine. The undecided setting
(lambda 0.9, 1,000 species) had a bias of 0.30% (0.069 SD) whose range, -0.101 to -0.038, just crossed
the limit. In all six settings the same regression with no values missing met the criteria, so where the
pooled slope falls short, the filled values are the likely cause, not the regression. When lambda was
fixed at 1, the regression failed in all six settings even with no values missing. So estimating lambda
is the practical lesson.

### Design

- **Settings:** six, defined in `script/pooled_slope/run_cell.R`. October's four with lambda 0.5
  (`regime_26` and `regime_28`: gaps in the predictor only, at random, 300 and 1,000 species;
  `regime_34`: gaps in both traits, at random; `regime_38`: gaps in both traits, clustered on the tree
  (`MAR_phylo`), 300 species) and lambda 0.9 with 300 and with 1,000 species (`lambda09_300`,
  `lambda09_1000`, gaps in both traits, at random).
- **Data:** two traits with covariance Sigma x (lambda R + (1 - lambda) I), where R is the correlation
  matrix of a random tree and Sigma has a correlation of 0.7, so the true slope of y on x is 0.7. 30% of
  values hidden. 4,000 new datasets per setting (24,000 in all), none used in any earlier step.
- **Filling:** `multi_impute(draws_method = "posterior")`, 50 tables per dataset, 4 chains, 1,000 kept
  draws.
- **Analyses of every dataset:** (1) pooled over the posterior draws with `pool_mi()`; (2) the same
  regression with no values missing ("complete"); (3), only in the four settings with gaps in both
  traits, pooled over "plugin" draws. Each was fitted twice, with lambda estimated by REML between 0
  and 1 (the main result) and with lambda fixed at 1 (as in October). The regression is our fast
  version, which agreed with `corPagel()` in the trial.
- **What "plugin" means:** the same model as the posterior draws, but with its parameters held at
  their posterior means instead of being drawn (`param_uncertainty = "both"`, stored in
  `mi$posterior_improper`; validation only). It leaves out the uncertainty about the parameters.
- **Criteria (the same three as in October):** the whole 95% range of coverage inside 92.5% to
  97.5%, of the SE ratio inside 0.9 to 1.1, and of the bias inside plus or minus 0.1 SD of the
  estimates. A criterion passes if its whole range is inside the limits and fails if it is wholly outside;
  anything else is "undecided". A setting fails if any criterion fails, passes if all pass, and is
  otherwise undecided. It is also undecided if datasets are missing or more than 2% of samplers did
  not converge.
  The bias is also given as a percentage of the slope.

### Cost and integrity

- **Datasets:** 24,000 expected, 24,000 usable (800 tasks of 30). None empty, none failed, none
  unconverged (0.00% in every setting).
- **Cost:** 1,781 processor hours (the monitoring log; adding the elapsed times inside the result files
  gives 1,779), against our estimate of 1,640 (8.6% over). The stop limit was 2,460 (1.5 times the
  estimate), so we did not stop. The plan's first figure, 910, came from October's pilot timings; the
  trial in step 3 raised it to 1,640.
- **Code:** all result files came from the same frozen code (the judge stops on mixed versions).
- **Scoring:** `judge.R` is the authority (its output is `full_summary.csv`). A second scorer and a
  third, written separately, recomputed the results from the raw files. They gave the same verdict
  as `judge.R` for every other result they scored (the second did not score the "plugin" rows). For `lambda09_1000` (posterior draws, lambda estimated) their
  95% ranges for the bias differ slightly from ours, and they put the range just inside the limit
  (third scorer: -0.100 to -0.038). We named `judge.R` as the scorer before the run, so we report
  that setting as undecided, and the other two scorers do not override it. The result sits on the limit:
  the random numbers used to compute the range decide the verdict. With 40 other random seeds the lower end
  was beyond the limit in 57% of them, and a range from 20,000 resamples ended at -0.09997, just inside it.
- **Independent recheck:** we recomputed all 30 rows from the raw files with new code and got the same estimates
  and verdicts. Two datasets rebuilt from the frozen code on another computer matched the stored slopes to
  3e-8 or better. No outliers drove a result.
- **Not checked from these files:** agreement with `corPagel()` in the full run (we checked it in
  the trial only) and the October numbers.

### Main result: posterior draws, lambda estimated

| Species | Lambda | Gaps | Coverage % (95% range) | SE ratio (range) | Bias, % of slope | Bias, SD (range) | Verdict (cov / SE / bias) |
|--:|--:|:--|--:|--:|--:|--:|:--|
| 300 | 0.5 | Predictor, at random | 95.0 (94.3 to 95.7) | 0.997 (0.974 to 1.019) | -0.25 | -0.038 (-0.068 to -0.006) | **Pass** (pass / pass / pass) |
| 1,000 | 0.5 | Predictor, at random | 95.4 (94.7 to 96.0) | 1.013 (0.990 to 1.034) | -0.14 | -0.041 (-0.070 to -0.010) | **Pass** (pass / pass / pass) |
| 300 | 0.5 | Both, at random | 95.3 (94.6 to 95.9) | 1.019 (0.997 to 1.042) | -0.39 | -0.049 (-0.080 to -0.017) | **Pass** (pass / pass / pass) |
| 300 | 0.5 | Both, clustered on the tree | 94.3 (93.5 to 94.9) | 0.994 (0.973 to 1.015) | -0.50 | -0.063 (-0.092 to -0.032) | **Pass** (pass / pass / pass) |
| 300 | 0.9 | Both, at random | 95.4 (94.7 to 96.0) | 1.025 (1.003 to 1.049) | -1.16 | -0.146 (-0.178 to -0.113) | **Fail** (pass / pass / fail) |
| 1,000 | 0.9 | Both, at random | 95.4 (94.7 to 96.0) | 1.008 (0.986 to 1.031) | -0.30 | -0.069 (-0.101 to -0.038) | **Undecided** (pass / pass / undecided) |

Coverage is how often the 95% interval held the true slope. The SE ratio is the reported standard
error over the real variation of the estimates. Bias, SD, is the mean error in SDs of the estimates.

### Control: no values missing, lambda estimated

| Species | Lambda | Gaps | Coverage % (95% range) | SE ratio (range) | Bias, % of slope | Bias, SD (range) | Verdict (cov / SE / bias) |
|--:|--:|:--|--:|--:|--:|--:|:--|
| 300 | 0.5 | Predictor, at random | 94.8 (94.1 to 95.5) | 0.991 (0.970 to 1.014) | 0.07 | 0.012 (-0.019 to 0.043) | **Pass** (pass / pass / pass) |
| 1,000 | 0.5 | Predictor, at random | 95.4 (94.7 to 96.0) | 1.011 (0.990 to 1.034) | -0.01 | -0.002 (-0.033 to 0.028) | **Pass** (pass / pass / pass) |
| 300 | 0.5 | Both, at random | 95.3 (94.6 to 95.9) | 1.009 (0.988 to 1.031) | 0.01 | 0.001 (-0.031 to 0.030) | **Pass** (pass / pass / pass) |
| 300 | 0.5 | Both, clustered on the tree | 95.0 (94.3 to 95.7) | 0.989 (0.968 to 1.011) | 0.05 | 0.008 (-0.024 to 0.039) | **Pass** (pass / pass / pass) |
| 300 | 0.9 | Both, at random | 95.3 (94.6 to 95.9) | 1.013 (0.991 to 1.035) | 0.01 | 0.001 (-0.030 to 0.033) | **Pass** (pass / pass / pass) |
| 1,000 | 0.9 | Both, at random | 94.9 (94.2 to 95.5) | 0.993 (0.971 to 1.017) | -0.08 | -0.023 (-0.054 to 0.007) | **Pass** (pass / pass / pass) |

All six passed, so the regression is sound in these data when lambda is estimated.

### Lambda fixed at 1 (as in October)

No values missing:

| Species | Lambda | Gaps | Coverage % (95% range) | SE ratio (range) | Bias, % of slope | Bias, SD (range) | Verdict (cov / SE / bias) |
|--:|--:|:--|--:|--:|--:|--:|:--|
| 300 | 0.5 | Predictor, at random | 80.6 (79.3 to 81.8) | 0.617 (0.590 to 0.643) | 0.13 | 0.014 (-0.017 to 0.045) | **Fail** (fail / fail / pass) |
| 1,000 | 0.5 | Predictor, at random | 78.5 (77.2 to 79.7) | 0.590 (0.569 to 0.611) | -0.05 | -0.010 (-0.042 to 0.020) | **Fail** (fail / fail / pass) |
| 300 | 0.5 | Both, at random | 79.9 (78.6 to 81.1) | 0.616 (0.594 to 0.638) | 0.12 | 0.012 (-0.020 to 0.043) | **Fail** (fail / fail / pass) |
| 300 | 0.5 | Both, clustered on the tree | 80.4 (79.1 to 81.6) | 0.605 (0.582 to 0.631) | -0.03 | -0.003 (-0.033 to 0.028) | **Fail** (fail / fail / pass) |
| 300 | 0.9 | Both, at random | 90.0 (89.1 to 90.9) | 0.802 (0.770 to 0.832) | -0.03 | -0.004 (-0.037 to 0.027) | **Fail** (fail / fail / pass) |
| 1,000 | 0.9 | Both, at random | 88.1 (87.0 to 89.0) | 0.751 (0.719 to 0.781) | -0.05 | -0.013 (-0.043 to 0.018) | **Fail** (fail / fail / pass) |

Posterior draws pooled:

| Species | Lambda | Gaps | Coverage % (95% range) | SE ratio (range) | Bias, % of slope | Bias, SD (range) | Verdict (cov / SE / bias) |
|--:|--:|:--|--:|--:|--:|--:|:--|
| 300 | 0.5 | Predictor, at random | 89.4 (88.4 to 90.3) | 0.803 (0.783 to 0.826) | 0.16 | 0.017 (-0.013 to 0.047) | **Fail** (fail / fail / pass) |
| 1,000 | 0.5 | Predictor, at random | 87.6 (86.6 to 88.6) | 0.776 (0.750 to 0.802) | -0.11 | -0.019 (-0.050 to 0.011) | **Fail** (fail / fail / pass) |
| 300 | 0.5 | Both, at random | 93.4 (92.6 to 94.1) | 0.968 (0.944 to 0.995) | 0.36 | 0.034 (0.004 to 0.063) | **Pass** (pass / pass / pass) |
| 300 | 0.5 | Both, clustered on the tree | 93.3 (92.5 to 94.0) | 0.950 (0.921 to 0.978) | 0.10 | 0.009 (-0.021 to 0.040) | **Undecided** (undecided / pass / pass) |
| 300 | 0.9 | Both, at random | 94.9 (94.2 to 95.6) | 0.984 (0.952 to 1.014) | -1.45 | -0.148 (-0.181 to -0.118) | **Fail** (pass / pass / fail) |
| 1,000 | 0.9 | Both, at random | 94.5 (93.7 to 95.2) | 0.968 (0.936 to 0.998) | -0.30 | -0.054 (-0.086 to -0.023) | **Pass** (pass / pass / pass) |

The regression with lambda fixed at 1 failed in all six settings even with no values missing
(coverage 78.5% to 90.0%, SE ratio 0.59 to 0.80). Pooled slopes then met the criteria in 2 settings,
failed in 3 and were undecided in 1; the pass at `regime_34` and `lambda09_1000` is not evidence that
fixing lambda is safe, because the complete-data regression failed in the same settings.

### "Plugin" draws (parameters not drawn), four settings with gaps in both traits

Lambda estimated:

| Species | Lambda | Gaps | Coverage % (95% range) | SE ratio (range) | Bias, % of slope | Bias, SD (range) | Verdict (cov / SE / bias) |
|--:|--:|:--|--:|--:|--:|--:|:--|
| 300 | 0.5 | Both, at random | 92.4 (91.6 to 93.2) | 0.903 (0.883 to 0.924) | -0.53 | -0.068 (-0.101 to -0.037) | **Undecided** (undecided / undecided / undecided) |
| 300 | 0.5 | Both, clustered on the tree | 91.5 (90.6 to 92.3) | 0.891 (0.872 to 0.911) | -0.63 | -0.079 (-0.111 to -0.048) | **Fail** (fail / undecided / undecided) |
| 300 | 0.9 | Both, at random | 91.7 (90.8 to 92.5) | 0.897 (0.878 to 0.917) | -1.33 | -0.168 (-0.199 to -0.137) | **Fail** (fail / undecided / fail) |
| 1,000 | 0.9 | Both, at random | 91.6 (90.7 to 92.4) | 0.881 (0.863 to 0.902) | -0.37 | -0.084 (-0.115 to -0.055) | **Fail** (fail / undecided / undecided) |

Lambda fixed at 1:

| Species | Lambda | Gaps | Coverage % (95% range) | SE ratio (range) | Bias, % of slope | Bias, SD (range) | Verdict (cov / SE / bias) |
|--:|--:|:--|--:|--:|--:|--:|:--|
| 300 | 0.5 | Both, at random | 90.3 (89.3 to 91.2) | 0.842 (0.819 to 0.865) | 0.24 | 0.023 (-0.006 to 0.055) | **Fail** (fail / fail / pass) |
| 300 | 0.5 | Both, clustered on the tree | 89.3 (88.3 to 90.2) | 0.838 (0.814 to 0.863) | -0.05 | -0.004 (-0.035 to 0.026) | **Fail** (fail / fail / pass) |
| 300 | 0.9 | Both, at random | 88.9 (87.8 to 89.8) | 0.814 (0.788 to 0.838) | -1.58 | -0.163 (-0.193 to -0.132) | **Fail** (fail / fail / fail) |
| 1,000 | 0.9 | Both, at random | 89.4 (88.4 to 90.3) | 0.805 (0.779 to 0.830) | -0.37 | -0.068 (-0.100 to -0.038) | **Fail** (fail / fail / pass) |

With lambda estimated these intervals are too narrow (coverage 91.5% to 92.4%, SE ratio 0.88 to
0.90), the same pattern as step 2: leaving out the uncertainty about the parameters costs coverage. We
keep the default draws, which vary the parameters.

### What it does not show

- Fewer than 300 species, real data, several predictors, counts or categories, other models of
  evolution, a wrong tree, repeated measurements, and the logistic regression of
  `multi_impute_analysis()`.
- A lambda of 1. We left it out because step 2 already showed a small bias there (by 0.5% to 2.6% in
  October; by 0.9% and 1.6% of the slope in step 2). Step 2 traced most of it to how the parameters are
  estimated (see the swap experiment under step 2 above: the estimated residual correlation was
  about 0.3, not 0.7, and setting it to 0.7 removed about two thirds of the shift). The mechanism
  is not proved.
- Why the bias at a lambda of 0.9 with 300 species is larger (1.16% of the slope) than at 0.5. In step 2,
  giving pigauto the true parameters removed the bias in this setting (302 datasets), so how it estimates
  them is the likely cause. We did not run that comparison at a lambda of 0.5.
- Generality: all six settings are simulated from pigauto's own model type (Brownian-type evolution
  with a correlation of 0.7), at 30% missing.
- **The package is unchanged:** no safeguard was removed or loosened (the gate, `r_cal = 0`, the
  refusal of conformal and MC-dropout draws, the convergence check), and pooled slopes stay
  experimental. Any change to a prior or default
  would be a separate decision.

### Files

`full_summary.csv` (this scorer's output for all 30 rows) is in this folder. The raw results are one
file per dataset, kept outside git, with a combined table of 24,000 datasets.
