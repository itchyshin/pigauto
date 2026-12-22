# Audit code-2 / m2-liability (read-only review)

Base: origin/main df5547a3 (0.11.2.9000).

## Files
- Read fully: R/liability.R, R/joint_threshold_baseline.R, R/ovr_categorical.R, R/pagel_lambda.R, R/phylo_signal.R.
- Also read (context only): small parts of R/preprocess_traits.R (ordinal/binary encoding) and R/fit_baseline.R (ordinal decode call).
- Checked and found sound: binary truncated-normal mean/variance formulas, soft binary law-of-total-variance, ordinal un-z-scoring (encode `(class-1-mean)/sd`, decode inverse), `transform_tree_pagel`, REML nll in `build_pagel_nll_cache`, split masking before aggregation in `aggregate_to_species` (no held-out leakage; `splits_species` is rebuilt but unused downstream), `decode_binary_liability` clipping.

## M2-1  OVR soft path truncates other binary columns' species proportions
- File: R/ovr_categorical.R:55-66 (multi-obs branch) with R/joint_threshold_baseline.R:255-261 and R/liability.R:181.
- Defect: for `multi_obs_aggregation = "soft"`, `fit_ovr_categorical_fits()` replaces `X_scaled` by the species-level proportions but builds `data_single` without the `is_proportion_col` flags. `pd_k$proportion_cols` is set only for the synthetic one-vs-rest column. `build_liability_matrix(pd_k)` then treats every other binary column (and zi_count gate) as hard 0/1 and calls `estep_liability(..., observed = v)`, which does `as.integer(v)`. Any proportion below 1 becomes class 0.
- Failure: 30 species x 4 obs, binary `b`, categorical `cat`, continuous `x`. Species with p = 0.5 or 0.75 for `b` give liability -0.8 (as y = 0) instead of 0 and +0.4. Whole column is -0.8 except exact 1s.
- Repro: `repro-2/m2-liability/M2-1.R`. Output: `max abs diff: 1.196827`, `liab_ovr = -0.8` for p = 0.5, 0.75, 0.
- Regime: repeated observations (species_col), `multi_obs_aggregation = "soft"` (opt-in), at least one categorical trait plus at least one other binary or zi_count trait. Binary liability columns inside every K per-class fit are wrong, which feeds the cross-trait covariance used for the categorical probabilities (the binary trait's own prediction in the main joint fit is not affected).
- Origin: long-standing, 2026-04-16 (230edbe1 B1.5 / cdbf1da8 B1.4).
- Severity: wrong results (silent).

## M2-2  Phylo-signal gate measures only the first latent column of categorical and multi_proportion traits
- File: R/phylo_signal.R:93 (`lc <- tm$latent_cols[1L]`), reached from :81-86, :146-154.
- Defect: a categorical trait expands to K one-hot latent columns, but lambda is computed on column 1 only (class 1 versus rest). For multi_proportion only the first CLR column. The file header says discrete traits use the E-step-decoded liability; the code (and the in-code comment) use a raw proxy.
- Failure: 80 tips, class A is noise, B and C split along a deep clade. Reported lambda = 7e-5 for the trait; lambda on class B column = 0.49, class C = 0.67. A strongly structured trait is flagged as weak signal, so the gate would route it to the grand mean.
- Repro: `repro-2/m2-liability/M2-2.R`.
- Regime: categorical (K >= 3 mainly; K = 2 is symmetric) and multi_proportion; only when `phylo_signal_gate = TRUE` (default FALSE); single and repeated observations alike.
- Origin: long-standing since the helper was added (ee899164); later commits (4138227e multi-obs fix, 8bc94aaa K fix) did not change it.
- Severity: wrong results (opt-in path).

## M2-3  Binary E-step returns NaN when the prior is far from the observed side
- File: R/liability.R:83-98.
- Defect: `dnorm(alpha) / pnorm(alpha, lower.tail = ...)` is 0/0 once |alpha| exceeds about 38; mean and var become NaN. Then `max(var, 0)` stays NaN. The cell is silently treated as missing downstream (NaN is NA).
- Failure: `estep_liability_binary(1L, mu_prior = -40, sd_prior = 1)` and `(1L, -0.01, 1e-4)` return NaN/NaN; true mean is about +0.025 (resp. 1e-4 scale).
- Repro: `repro-2/m2-liability/M2-3.R` (first three prints).
- Regime: reached only with non-default priors: `em_iterations > 0` (diagonal sd_prior floor 1e-8 variance) or `em_offdiag = TRUE` (per-cell conditional prior). I did not run an EM fit that hits it, so reachability is PLAUSIBLE; function-level behaviour is CONFIRMED.
- Origin: long-standing (d550250b, Phase 1).
- Severity: edge case.

## M2-4  Ordinal E-step overflows for classes more than about 8 SD from the prior (default prior, >= 10 levels)
- File: R/liability.R:64-73 (`Z <- pnorm(b) - pnorm(a)`, floor 1e-300).
- Defect: the upper-tail mass is computed as a difference of two values near 1, which cancels to 0 for a > about 8.3. After the 1e-300 floor, `m = phi_a / Z` is about 1e283. For smaller a the variance and mean are also inaccurate (class 9 of 12: var 0, true about 0.016). The thresholds are on the integer-class scale (0.5, 1.5, ...) while the default prior is N(0, 1), so classes 10 and above hit this on the default path. Lower classes with prior mean above the interval hit it symmetrically (shown in M2-3: ordinal with mu 40 returns the prior mean 40).
- Failure: ordered factor with 12 levels plus a continuous trait: liability for classes 10, 11, 12 is 8e283, 1e280, 5e275; `fit_joint_threshold_baseline()` then `fit_baseline()` stop with `Error in eigen(M, symmetric = TRUE): infinite or missing values in 'x'`.
- Repro: `repro-2/m2-liability/M2-4.R`.
- Regime: single observation (multi-obs mean of z-scores also reaches it), default arguments (`em_iterations = 0`), ordinal with >= 10 levels (>= 9 shows inaccuracy) together with another joint-eligible column so the threshold-joint route is chosen. Fewer levels are fine.
- Origin: long-standing, 2026-04-15 (9350b48d, Phase 1.3).
- Severity: crash on default path.

## Not reported (lower confidence or design)
- `decode_ovr_categorical`: a class whose fit failed receives all leftover mass (can become the argmax when the other K-1 probabilities are small). Documented as redistribution; judged design.
- `.pagel_lambda_from_cache` default search range is [0.005, 0.995], so lambda = 1 is never returned exactly (known, bias noted in comments).
- `aggregate_to_species` assigns held-out cells to val/test in species space by position, not by original split; unused downstream.
