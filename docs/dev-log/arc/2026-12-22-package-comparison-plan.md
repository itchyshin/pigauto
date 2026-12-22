# Plan: pigauto against mice, Rphylopars, missForest and BACE (issue 135)

Status: plan only. Nothing has been run. It needs the maintainer's approval. Settings are fixed before any result is seen.

## 1. What is known

- Issue 135 asks for a table against Rphylopars, BHPMF, missForest and mice, with accuracy and coverage. BHPMF is left out (not installed). mice is not in `DESCRIPTION`.
- The v1 simulation: at lambda 0.3 only BACE and Rphylopars `model = "lambda"` beat the mean on continuous traits; at lambda 1 pigauto with the GNN off was best; BACE led on discrete traits at low signal by 11 to 17 points and failed in 16 to 20 per cent of replicates.
- **BACE interval coverage is not known.** v1 used percentiles of 20 draws, which cover a new draw only 0.872 of the time even for a correct model (`docs/dev-log/arc/2026-09-23-simulation-v1-summary.md`). No v1 coverage comparison with BACE stands.
- A missForest-plus-eigenvectors hybrid (5 seeds) was worse than pigauto on continuous traits (z-RMSE 0.296 against 0.153) but led on counts and proportions. It used 1 to 7 eigenvectors; here k = 10, so the results are not comparable.
- **mice without the tree gave slopes 11 to 17 per cent too small** (`script/pooled_slope/compare_mice.R`, `mice_summary.csv`): 1,169 datasets, two traits, 30 per cent gaps, lambda 0.9 or 1, n = 300 or 1,000. Their 95 per cent intervals covered the truth in 27 to 71 per cent of datasets. With 10 tree eigenvectors slopes were still 6 to 12 per cent too small. Pigauto's posterior draws had bias under 2 per cent and coverage 0.94 to 0.97. Those settings suit mice badly (one other trait, strong tree signal), so **they are not repeated**. Below, mice gets more traits and lambda 0 and 0.3.
- Pigauto's documentation says conformal and MC-dropout draws must not be pooled (conformal draws biased slopes by -0.20 to -0.46). Question B uses only `multi_impute(draws_method = "posterior")` (experimental, continuous traits). Its registered validation failed five of eight regimes and left three inconclusive, so B tests it and assumes nothing.
- Not known: mice on single filled values; any rival's coverage in the settings below.

## 2. Two questions, never mixed

The lowest RMSE can belong to a bad imputation method: "measures based on similarity between the true and imputed values do not separate valid from invalid imputation methods" ([FIMD section 2.6](https://stefvanbuuren.name/fimd/sec-true.html)).

- **A. Single filled values.** Distance to truth on masked cells; interval coverage.
- **B. Pooled slope.** Measures follow [FIMD section 2.5](https://stefvanbuuren.name/fimd/sec-evaluation.html): percent bias (limit 5 per cent), coverage near 0.95, width.

B pass rules, fixed now: (1) bias under 5 per cent of the true slope; paired bias against complete data also shown (limit max(0.02, 2.5 Monte Carlo errors)); (2) coverage at least 0.90 and within 2 points of the complete-data fit; (3) SE ratio divided by the complete-data ratio within 0.90 to 1.15 (the mi-posterior rule).

A threshold is "passed" only if the estimate minus 1.96 Monte Carlo errors clears it, "failed" if the estimate plus 1.96 errors is below it, otherwise "inconclusive".

## 3. Settings

One `ape::rcoal` tree per dataset, Pagel-lambda generator (`script/campaign_gnn_off_lib.R`), 30 per cent gaps, MCAR, n = 300.

| A | Setting | Expected winner |
|---|---|---|
| S1 | lambda 1, 8 traits, rho 0.5 | pigauto, Rphylopars |
| S2 | lambda 0.3, 8 traits, rho 0.5 | mice, missForest, BACE |
| S3 | lambda 0, 20 traits, rho 0.6 | mice, missForest |
| S4 | lambda 0.3, 3 traits | pigauto, Rphylopars |
| S5 | 3 observations per species, within-species SD = between, lambda 0.7 | Rphylopars |
| S6 | 3 continuous, 3 binary, 2 three-level traits, lambda 0.3 | BACE |

In BACE cells every arm is also run at n = 100 on the same datasets, and BACE is compared only with those. MAR and clade-biased gaps run for S1 to S3 in the full study only; clade results are descriptive.

| B | Lambda | Traits | rho |
|---|---|---|---|
| B1 | 0.3 | 8 | 0.5 |
| B2 | 0 | 20 | 0.6 |
| B3 | 0.3 | 3 | 0.5 |
| B4 | 1 | 8 | 0.5 |

Continuous traits only. True slope of y on x1 is 0.5, with a phylogenetic residual, analysed by `phylolm(y ~ x1, model = "lambda")`. Gaps fall on all traits. References: complete data, listwise deletion.

## 4. Arms

- **pigauto.** A: `impute()` with GNN on and `gnn = FALSE`; conformal intervals. B: `multi_impute(draws_method = "posterior")`, M = 20, `with_imputations()`, `pool_mi()`. One commit.
- **mice 3.19.0**, "m = 20, maxit = 10, default methods" (package defaults are m = 5, maxit = 5; only the methods are default). A second arm adds 10 tree eigenvectors (fixed).
- **missForest 1.6.1**, defaults, with and without the eigenvectors. No interval in A (NA, not zero). For B, 20 seeds pooled by Rubin's rules, labelled "improper".
- **Rphylopars 0.3.10**, BM and lambda; conditional-variance intervals. B: 20 normal draws, labelled "approximate".
- **BACE** 1.0.4 (record `packageVersion()` and commit; the lane has no `BACE/` directory): `runs = 5`, `nitt = 50000`, `burnin = 10000`, `thin = 25`, `n_final = 20`.
- Reference: mean or mode.

Interval rule for arms returning M = 20 draws (mice, BACE): mean plus or minus qt(0.975, M - 1) x sqrt((1 + 1/M) x B), B the between-draw variance (covers 0.950 where percentiles cover 0.872). mice pmm intervals are descriptive only.

## 5. Competing interest, replicates, failures

The maintainer also writes BACE: settings are fixed first, BACE follows its vignette, its convergence verdict is reported, and someone who writes neither package checks its results. Small study: 60 datasets per cell (BACE 30). Full: 200 (BACE 100). Same data and mask for all arms; differences under 2 Monte Carlo errors are ties. A fit that errors, runs over 4 hours or returns missing values is a failure and stays in the denominator; accuracy is shown on completed fits and with failures scored as the reference.

## 6. Cost

Measured (v1, 4 threads): Rphylopars 0.9 s, GNN off 6 s, GNN on 185 s (n = 300) and 134 s (n = 100), BACE 810 s at n = 100. Posterior sampler about 210 s with 4 chains (other settings). **Guessed:** GNN on one thread 370 s (n = 100: 270 s); mice 30 s per fit (n = 100: 15 s); missForest 20 s (10 s; v1's hybrid took 1 s); posterior on 8 to 20 traits 800 core-seconds (400 at n = 100); phylolm 10 s per arm.

Per dataset, A at n = 300: 370 + 6 + 1 + 60 + 40 = 480 s. A at n = 100: 320 s, or 1,130 s with BACE. B at n = 300: 800 + 60 + 20 x 20 + 10 + 60 = 1,330 s (1,730 s with both missForest variants); with BACE at n = 100 about 2,100 s.

**Small first study** (which package for which data): A for S1 to S4 and S6, B for B1 and B2 (missForest without tree).

| Part | Arithmetic | Core-hours |
|---|---|---|
| A, n = 300 | 5 x 60 x 480 s | 40 |
| A with BACE, n = 100 (S1, S2, S6) | 3 x 30 x 1,130 s | 28 |
| B | 2 x 60 x 1,330 s | 44 |
| Total | | about 113 |

If every guess is twice too low: 226, still under 300. About 1.2 hours on 100 cores.

**What the small study cannot show.** With 60 datasets, the Monte Carlo error of a coverage of 95 per cent is
2.8 points (4.0 points with 30). So it can find large differences, such as a coverage of 60 per cent, but most
coverage and SE verdicts in question B will be "inconclusive", even for a perfect method. It must not be used to
say that a package passed. Question A and the bias of the slope are its main results.

**Full study**

| Part | Arithmetic | Core-hours |
|---|---|---|
| A: S1 to S6, plus MAR and clade for S1 to S3 (12 cells) | 12 x 200 x 480 s | 320 |
| B1 to B4 | 4 x 200 x 1,730 s | 384 |
| A with BACE, n = 100 (6 cells) | 6 x 100 x 1,130 s | 188 |
| B1, B2 with BACE, n = 100 | 2 x 100 x 2,100 s | 117 |
| Total | | about 1,009 (700 to 1,500) |

About 10 hours on 100 cores of DRAC Fir (job array, one process per dataset, `OPENBLAS_NUM_THREADS=1`). Totoro (at most 150 cores) could take the non-BACE part, about 704 core-hours, in about 5 hours. Far over the 3-hour line: approval needed after the pre-run.

Packages to install later: `mice`, `missForest`, `phylolm`, `castor`, `MCMCglmm`, plus those already used. Save `sessionInfo()`.

## 7. Pre-run (about 2.2 core-hours)

One dataset per A cell at n = 100 without BACE (0.5 h); BACE on S2 and S6 (0.5 h); mice and missForest at n = 300 on S3, 3 datasets (0.3 h); GNN on one thread (0.2 h); one dataset each in B1 and B2 (2 x 1,330 s = 0.7 h).

Checks: no arm fails silently; masks match; in S3 mice and missForest beat the mean. Then restate both costs and wait.

## 8. Publication, limits, decisions

If pigauto loses, everything is published in the same layout, with each rival's winning regime. No scenario is dropped and no rule changed after results. One generator is not the world; one real case (AVONET, 300 species) is added for A only.

Decisions for the maintainer: small or full study; BHPMF in or out (issue 135 lists it); who checks the BACE results.
