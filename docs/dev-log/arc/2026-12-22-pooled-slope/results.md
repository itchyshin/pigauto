# Pooled slopes: results of steps 2 and 3

Plan: [2026-12-22-pooled-slope-plan.md](../2026-12-22-pooled-slope-plan.md). Code: `script/pooled_slope/` at
commit 35927dbe. Run on the DRAC cluster Fir, 22 December 2026.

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
3. We do not know which parameter matters, because we fixed all of them together. Our guess, not tested: at a
   lambda of 1 all variation follows the tree, but pigauto still estimates a little variation outside it
   (0.010 with 300 species, 0.003 with 1,000) and gives it a correlation of about 0.3 between the traits, not
   0.7. That could pull filled values, and so the slope, towards zero. This would not explain the small bias
   with 1,000 species and a lambda of 0.9.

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
  to 70%.
- mice with the first ten tree eigenvectors: 6% to 12% too small, coverage 41% to 89%.
- pigauto: at most 1.6% too small, coverage 94% to 97%.

The mean estimated lambda was 0.40 to 0.50 after mice without the tree, and 0.89 to 1.00 after pigauto. The
data come from pigauto's own model, with only two traits, so this is not a general ranking.
