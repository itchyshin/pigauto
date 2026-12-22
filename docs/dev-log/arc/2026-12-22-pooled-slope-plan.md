# Plan: when can you trust a pooled slope?

22 December 2026. Status: steps 1 to 3 approved by Shinichi on 22 December. Step 4 was approved later the same day, at about 1,640 processor hours (stop limit 2,460). Its
rule is fixed in `script/pooled_slope/judge.R`, written before any result existed.
Steps 1 to 3 are done ([results](2026-12-22-pooled-slope/results.md)). They showed that step 4 needs about
1,640 processor hours, not the 910 given below. Two independent
reviewers checked the first draft, and this version includes their corrections.

## Goal

Find out whether a slope pooled over pigauto's posterior draws can be trusted in six stated settings,
with a test that is large enough to give a clear answer.

Three terms: *coverage* is how often the 95% interval contains the true slope (we want about 95%).
The *SE ratio* compares the reported standard error with the real spread of the estimates (below 1
means too confident). *Lambda* says how closely a trait follows the tree (0 not at all, 1 fully).

## 1. What we already know

In October, five of eight settings failed and three were undecided. In four of the eight, the
regression failed even with no values missing. Three things explain this.

**A. The test used the wrong regression in four settings.** The traits had lambda = 0.5, but the
regression, `corBrownian()`, assumes lambda = 1. We refitted the same 500 complete datasets per setting
and estimated lambda. No imputation is involved.

| Setting | Coverage, lambda fixed at 1 | Coverage, lambda estimated | SE ratio, fixed | SE ratio, estimated |
|---|--:|--:|--:|--:|
| 300 species, lambda 0.5 (regime 26) | 80.2% | 93.2% | 0.56 | 0.95 |
| 300 species, lambda 0.5 (regime 34) | 79.4% | 96.2% | 0.58 | 1.01 |
| 300 species, lambda 0.5 (regime 38) | 80.8% | 94.4% | 0.64 | 0.95 |
| 300 species, lambda 1 (regime 25) | 93.0% | 92.8% | 0.97 | 0.97 |

The "fixed" columns repeat the published numbers. We did not refit the fourth setting (regime 28, 1,000
species), but it shows the same pattern in the campaign (79.8%, SE ratio 0.62).

**B. The test was too small to say yes.** With 500 datasets, even a perfect method meets all three
criteria only about 6% of the time (`script/pooled_slope/pass_probability.R`).

**C. A small bias is real when lambda is 1.** The slope is 0.003 to 0.018 too small, where the truth is
0.7 (0.5% to 2.6%). Coverage there was still 94.0% to 95.2%. Three of these four settings failed our
bias limit and one was undecided. Earlier work traced a larger bias to an old prior, which we replaced
in October. This small bias remains, and we do not know why. Two causes already look unlikely: drawing
the values (with the true parameters known, the bias almost vanished in September) and uncertainty in
the parameters (the bias was the same with it left out).

**Encouraging, but not proof.** On 3 October, with lambda estimated and 200 datasets per setting,
pooled coverage was 92.5% to 96.0% in October's four lambda 0.5 settings, and 89.5% to 96.0% across all
eight settings with that lambda (`docs/dev-log/mi-posterior/sep_validation/sim_summary.csv`).

## 2. The steps

### Step 1. Correct the pages (no simulation)

Add findings A and B, with the numbers, to the three pages that report the failure with no values
missing: `validation-results`, `multiple-imputation` and `roadmap`. Add one linking sentence where the
result appears without a reason: the README, `overview`, `downstream-models` and the help page of
`multi_impute()`. October's results stay as they are. One draft PR.

### Step 2. Look for the cause of the small bias

400 datasets each with 300 and 1,000 species, with gaps in both traits:

| Comparison | If the bias goes away, this points to |
|---|---|
| True parameters given to the current version | how the parameters are estimated |
| Lambda 0.9 instead of 1 | the extreme case where nothing varies independently of the tree |

About 75 processor hours, or 2 hours on 40 DRAC cores. It should detect the bias disappearing. It may
miss a partial improvement with 1,000 species, where the bias is only about 0.004.

### Step 3. A short trial of the full test

20 datasets in each of the six settings, on DRAC: about 5 processor hours. It checks that the fits
converge, that our fast regression agrees with `corPagel()`, and what the full run will cost.
**I then show you the results of steps 2 and 3 and stop.**

### Step 4. The full test (only after your approval)

- **Six settings:** October's four with lambda 0.5, plus lambda 0.9 with 300 and with 1,000 species.
- **4,000 datasets per setting,** none of them used before. A good but imperfect method would then pass
  about 70% to 99% of the time, against 33% to 83% with 2,000.
- **Three analyses of each dataset:** pooled with lambda estimated (the main result), pooled with lambda
  fixed at 1, and the same regressions with no values missing.
- **The same three criteria as October,** not loosened. We also give the bias as a percentage.
- **About 910 processor hours:** 4 to 5 hours on 200 DRAC cores, plus the queue. This uses October's
  pilot timings, and step 3 will check it.

We leave out lambda = 1. Those settings already miss the bias limit, so a larger test would only confirm
it. We would add them back only if step 2 leads to a fix.

### Step 5. Report

Add the results to the pages, whatever they show.

## 3. What each result would mean

| Result in a setting | What we would say |
|---|---|
| Passes | You can use a pooled slope in data like this, if you estimate lambda |
| Fails, but passes with no values missing | The imputation is the likely problem |
| Fails with no values missing too | The regression or the test is the problem, so we cannot judge the imputation |
| Still undecided | We say so, and give the likely size of the error |

A pass would not remove any safeguard in the package. That would be a separate decision.

## 4. What this does not cover

Fewer than 300 species, real data, several predictors, counts or categories, other models of evolution,
a wrong tree, repeated measurements, and the logistic regression that failed in
`multi_impute_analysis()`.

## 5. Decisions for Shinichi

1. Start steps 1 to 3? Recommended: yes. They stop before the large run.
2. Keep the bias limit at 0.1 standard deviations? Recommended: yes, and give the percentage too.
3. If step 2 points to a prior or a default, any change comes back to you first.

## 6. When to stop and report

- A run passes 1.5 times its estimate.
- More than 2% of fits do not converge.
- The slope or standard error from the fast regression differs from `corPagel()` by more than 0.0001
  in any trial dataset.
- Something suggests another error in the published October numbers.
