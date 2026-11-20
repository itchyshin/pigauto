# Reply prepared for Ed on issue #315 — NOT SENT

Publication is blocked by GitHub write permissions. Send only after the reviewed
fix is published, replacing the availability paragraph with the actual PR/commit
and installation instruction. Do not describe this as a new multilevel sampler.

---

Hi Ed,

Your zero SEs revealed a reporting problem. With repeated observations, pigauto's
baseline aggregates records into species summaries. A species with observed
values can therefore have zero baseline uncertainty at that summary, but this
is not zero uncertainty about a missing individual record. The record-level
prediction also needs within-species variation and uncertainty in the estimated
species effect. Copying the summary SE back to records was misleading.

The prepared fix reports numeric observation-level SEs and baseline `coverage_95`
as unavailable (`NA`), with an explanation, instead of presenting those values
as usable record-level uncertainty. Point predictions are unchanged. We have
also changed `multi_impute()` so its default stops when the posterior sampler
does not support the data, instead of automatically producing conformal
completions. Explicit conformal/MC-dropout draws remain prediction diagnostics
and cannot be passed through the inferential pooling workflow.

The conformal coverage you reported concerns held-out trait predictions. It is
not coverage of regression coefficients, and it does not establish that draws
obtained by converting conformal widths to Gaussian SDs are proper multiple
imputations. Your differences across research groups also matter: average
coverage can conceal poorly covered groups.

For coefficient SEs and CIs, the required workflow is to generate imputations
from a model compatible with the analysis, fit that analysis separately to each
completed dataset, and combine each coefficient estimate and its model-based
variance. Rubin's total variance is W + (1 + 1/M) B: average within-analysis
variance plus the adjusted between-imputation variance. The pooled SE is its
square root; CIs use the appropriate pooled degrees of freedom. `pool_mi()`
already implements this for supported fixed-effect analyses. It cannot recover
uncertainty omitted by the imputation model, and it does not pool arbitrary
variance components or correlations.

For your repeated records and six traits, pigauto currently has no posterior MI
route that jointly accounts for the phylogeny, observation-level covariates and
within-species variation. Turning on the GNN, increasing M, or adding random
noise does not supply that model. The existing posterior route is restricted to
continuous traits with one row per species and no user covariates; even there,
current validation does not establish generally calibrated downstream CIs. The
analysis-aware lmer helper is a narrow nonphylogenetic, one-missing-predictor
route and is not a substitute for your model.

The practical next step is to specify the actual downstream model: which trait
is the response, which are predictors, the sex/year/research-group terms, and
the required species and phylogenetic effects. If only responses are missing,
a correctly specified observed-data likelihood may be sufficient under an
ignorable missingness assumption. If predictors are missing, use a compatible
joint or multilevel imputation model that draws parameters and missing values,
including within-species residual variation. A fully joint Bayesian analysis
can instead give coefficient posterior SDs and credible intervals directly.
Either route needs convergence checks and validation appropriate to your design.

If you want intervals for the missing trait values themselves, those are
posterior predictive intervals, a different target from coefficient CIs. Their
spread across draws is a predictive SD, not an SE to divide by sqrt(M).

Please send the intended analysis formula and clarify whether the requested
intervals are for missing trait values or model coefficients, so we can match
the model to that target. The reporting repair does not yet resolve the missing
multilevel inferential route, so this issue should remain open.
