#' Impute missing traits using a fitted pigauto model
#'
#' @description
#' Returns imputed trait values on the original scale for data used to fit the
#' model. Supports continuous, binary, categorical, ordinal, count, proportion,
#' zero-inflated count, and multi-proportion traits.
#'
#' **Multiple draws are diagnostic only.** With \code{n_imputations > 1},
#' returned draws are not supported for downstream inference. For
#' multi-proportion traits, the pooled composition is the mean of the decoded
#' draws; it is non-negative and sums to 1.
#'
#' @param threads The most threads the call asks for, or `NULL` (default).
#'   See [impute()] for what it limits and how the default is chosen.
#' @details
#' With \code{n_imputations > 1}, predictions include stochastic diagnostic
#' draws, not joint phylogenetic BM posterior draws. On each run, independent
#' Gaussian perturbations are added per latent cell to the selected baseline
#' component, scaled by that component's standard deviation (the second
#' parameter in \code{N(mu, sd)} is an SD, not a variance). A route that
#' supplies zero uncertainty placeholders adds no Gaussian perturbation for
#' those cells; a zero placeholder does not indicate certainty. When the GNN
#' is enabled, dropout also varies across runs. Because predictions use the
#' phylogenetic graph, predictions across species need not be independent.
#' The calibrated latent prediction combines the selected baseline, GNN
#' prediction and optional mean baseline using their calibrated weights;
#' an applicable direct covariate contribution is then added. In stochastic
#' runs the selected baseline term uses its perturbed value.
#' A zero GNN weight removes only the neural contribution. The output equals
#' the baseline draw only when the baseline weight is one and every other
#' contribution is absent. Point predictions and these stochastic diagnostic
#' draws are distinct outputs.
#' Point estimates follow the type-specific "Pooling decoded draws" table
#' below. The M complete datasets are returned in
#' \code{imputed_datasets} for prediction diagnostics. These datasets are not
#' supported for downstream inference. For that use the default draws of \code{multi_impute()}.
#'
#' **\code{gnn = FALSE} fits (traditional-stats mode):** when the fit was
#' produced with \code{gnn = FALSE}, no GNN was ever trained, so this
#' function makes no \code{torch::} calls at all. Prediction is the
#' calibrated baseline blend \code{r_cal_bm * baseline + r_cal_mean *
#' mean_baseline_per_col} (\code{r_cal_gnn} is always zero) computed on
#' plain R matrices. Two baselines are available: in production mode (the
#' default, \code{evaluation = FALSE}) predictions use \code{baseline_full}
#' (fitted with \code{splits = NULL}), so every observed cell can inform every
#' other cell; in evaluation mode (\code{evaluation = TRUE}) predictions use the held-out
#' \code{baseline} instead, so scored cells never see their own value.
#' \code{n_imputations > 1} adds independent Gaussian perturbations per
#' latent cell, scaled by the selected baseline standard deviation. Cells
#' with zero selected baseline SD receive no Gaussian perturbation. These
#' are stochastic prediction diagnostics, not joint phylogenetic BM posterior
#' draws. The \code{gnn = FALSE} path has no GNN-dropout contribution.
#'
#' **Decoding per type:**
#' \describe{
#'   \item{continuous}{reverse z-score, then \code{exp()} if log-transformed
#'     (the value then estimates the median on the original scale; the mean is
#'     larger)}
#'   \item{binary}{\code{sigmoid(latent)} to probability, round to 0/1}
#'   \item{count}{reverse z-score of log1p, \code{expm1()}, round, clip >= 0}
#'   \item{ordinal}{reverse z-score, round to nearest valid integer level. In
#'     the joint model for all traits (the default) the latent value is the expected
#'     class number, and the filled class is the median one, which can differ
#'     from the rounded value}
#'   \item{categorical}{\code{softmax()} over K latent columns, argmax}
#' }
#'
#' **Intervals:** by default each gap has its own limits, \code{interval_lower} and
#' \code{interval_upper}: the predicted value plus or minus 1.96 standard errors, made on
#' the scale of the model and then back-transformed. See "Intervals from the standard error" in
#' \code{\link{fit_pigauto}} for the cases with one width for each trait, and "Intervals with the neural
#' network" there for \code{gnn = TRUE}. For ordered
#' classes this is an approximation from the mean and spread of the class number, not from
#' the class probabilities. Limits of counts are moved outwards to whole numbers. A numeric
#' trait with fewer than 5 measured values then gets no standard error and no limits, and
#' \code{se_note} says so. (With \code{interval_method = "conformal"} it keeps its standard error.) The limits describe the prediction of the model, so a fill changed by
#' \code{match_observed} or \code{clamp_outliers} can lie outside them.
#'
#' **Conformal intervals** (\code{interval_method = "conformal"}) are the older
#' rule. pigauto still uses them for some traits and settings. Asking for them where each
#' gap can have its own interval is \strong{deprecated} and will be removed in the next version. They
#' use whatever \code{conformal_method} the fit was trained with
#' (\code{\link{fit_pigauto}}). For \code{"mondrian"}, the half-width is not
#' constant across rows: each target cell's phylogenetic locality (mean
#' cophenetic distance to its 5 nearest training-observed species for that
#' trait) picks the near- or far-stratum score stored on the fit.
#' These are stratum-specific intervals; the far-stratum score is not
#' necessarily larger than the near-stratum score. See
#' \code{\link{fit_pigauto}}'s \code{conformal_method} argument for details.
#'
#' \strong{Proportion traits.} Measured values of 0 and 1 are stored as 0.001
#' and 0.999. A lower limit at or below 0.001 is therefore reported as 0, and an
#' upper limit at or above 0.999 as 1, so that the limits cover the measured
#' values as they cover the stored ones. An interval lying wholly below 0.001
#' (or above 0.999) is widened to that value. Predicted values do not change.
#'
#' \strong{Intervals of \code{zi_count} traits are for the count when it is not zero.}
#' \code{interval_lower[, nm]} and \code{interval_upper[, nm]} are the predicted size of the
#' count plus or minus 1.96 standard errors, on the scale of the model and then
#' back-transformed. With the older conformal intervals, the conformal score of the
#' size takes the place of 1.96 standard errors.
#' They are \strong{not} an interval for the mean count. The value in
#' \code{imputed} is 0 where zero is the more likely outcome
#' (\code{P(nonzero)} below 0.5). Elsewhere, in a single run, it is
#' \code{P(nonzero)} times the back-transformed centre of the count given that
#' it is not zero (never below 1), rounded, and at least 1. \code{expected_counts} has this product for every
#' row, without rounding: it is closer to a mean than \code{imputed} is, which is 0 in many rows.
#' That centre is a kind of median and not the mean of the non-zero counts. The product
#' is then too small as a mean count, by much when the counts are very skewed, so
#' sums of it are too small as well. Multiplying the interval limits by \code{P(nonzero)} does
#' not give a calibrated interval either. The probability is in
#' \code{pred$probabilities[[nm]]}; report it beside the conditional interval.
#'
#' @param object object of class \code{"pigauto_fit"}.
#' @param newdata Must be \code{NULL}: predictions use the fitted data.
#'   Any non-NULL value is rejected; new-species prediction is not implemented.
#' @param return_se logical. Return type-dependent uncertainty summaries?
#'   Default \code{TRUE}; see the \code{se} return description below.
#' @param n_imputations \[Deprecated\] Values above 1 are deprecated and will be removed in the next version; use [multi_impute()].
#'   integer. Number of stochastic prediction-diagnostic
#'   draws (default \code{1L}). With multiple draws, independent Gaussian
#'   perturbations are added per latent cell using the selected baseline SD
#'   (for a numeric trait that the default network helps to fill, the error at held-out values);
#'   cells with zero selected baseline SD receive no perturbation. GNN dropout
#'   also varies across runs when the GNN is enabled. These are not joint
#'   phylogenetic BM posterior draws or validated analysis-aware imputations.
#' @param baseline_override optional `list(mu, se)` with the same shape as
#'   `object$baseline`. When supplied, predictions use this baseline instead
#'   of the one saved in the fit. Used internally by [multi_impute_trees()]
#'   to reuse a trained GNN across posterior trees. Species and latent
#'   columns are matched by name when the matrices have names (each matrix by
#'   its own), else by position. It must come from the same table. With it, intervals are conformal (one width per trait), or absent if the fit has no
#'   conformal scores. Most users can ignore this. Default `NULL` (use the fit's own baseline).
#' @param pool_method \[Deprecated\] Deprecated, to be removed in the next version; use [multi_impute()].
#'   character. One of \code{"median"} (default),
#'   \code{"mean"}, or \code{"mode"}. Controls pooling when
#'   \code{n_imputations > 1}; see "Pooling decoded draws" below.
#'   Some types use the same rule for every setting.
#' @param clamp_outliers logical. When \code{TRUE}, cap back-transformed
#'   predictions for log-transformed continuous, count, and zi_count
#'   magnitude traits at \code{tm$obs_max * clamp_factor}, where
#'   \code{tm$obs_max} is the observed maximum on the original scale,
#'   recorded during preprocessing. This optional cap limits extrapolation
#'   after \code{exp()} or \code{expm1()}; it is not an uncertainty bound.
#'   Default \code{FALSE} leaves these predictions uncapped.
#' @param clamp_factor numeric scalar (>= 1). User-selected multiplier
#'   of the observed maximum for the upper cap when clamping is enabled.
#'   Default \code{5}. Ignored when \code{clamp_outliers = FALSE}.
#' @param match_observed \[Deprecated\] Deprecated, to be removed in the next version; leave it out.
#'   character, one of \code{c("none", "pmm")}.
#'   When \code{"pmm"}, uses predictive
#'   Mean Matching (Little 1988; see References) on the at-risk types
#'   (log-transformed continuous, count, zi_count magnitude,
#'   proportion).  For each missing cell, finds the \code{pmm_K}
#'   observed cells whose own predictions are closest to the missing
#'   cell's prediction, samples one, and returns its observed
#'   value.  Imputed values are guaranteed to lie in the observed
#'   data range, so no extrapolation is possible.
#'   With several draws, the pooled value is the draw nearest to the
#'   median (or mean) of the draws, and the smaller of two equally near
#'   draws, so it is an observed value too.
#'
#'   \strong{When to use:} PMM is a niche feature in pigauto.  The
#'   package already provides 95% intervals (see "Intervals" above)
#'   and stochastic prediction-diagnostic draws. PMM is
#'   only worth enabling for: (a) methodological comparison against
#'   mice / equivalent packages, or (b) workflows that specifically
#'   require imputed values to come from the observed data pool.
#'   For tail safety on single-imputation point estimates, prefer
#'   \code{clamp_outliers = TRUE}. PMM failed the downstream fixed-effect
#'   redesign pilot and is unsupported for inference.
#'
#'   Donor matching can reduce extrapolation but also replaces accurate
#'   predictions with donor values, so it is not a general RMSE improvement.
#'
#'   Discrete-class types (binary / categorical / ordinal /
#'   multi_proportion) and un-log continuous: no-op.  Default
#'   \code{"none"} leaves predictions unmatched.
#' @param pmm_K \[Deprecated\] Deprecated, to be removed in the next version; leave it out.
#'   integer scalar (>= 1).  Donor pool size for PMM.
#'   Default \code{5L} (mice convention).  Ignored when
#'   \code{match_observed = "none"}.
#' @param evaluation Logical. Use \code{TRUE} to predict validation and test
#'   cells using the fit's held-out baseline and masked input context. Requires
#'   stored splits and \code{newdata = NULL}. Default \code{FALSE} uses all
#'   observed data for production imputation. Use \code{evaluation = TRUE}
#'   before passing predictions to \code{\link{evaluate_imputation}}.
#' @param ... Internal compatibility arguments. Unrecognised arguments are an
#'   error, including misspelled argument names.
#' @return A list of class \code{"pigauto_pred"} with:
#'   \describe{
#'     \item{imputed}{data.frame of model predictions for every fitted row
#'       (observed and missing cells), on the original scale with proper R
#'       types (numeric, integer, factor, ordered).
#'       Rows here, and in \code{se}, \code{probabilities} and the conformal
#'       limits, follow the order of the tree, not of your input table. (With several
#'       rows per species, tree species without a row come last.) Match
#'       them by row name (or by name, for a probability vector) if the species
#'       are the row names of your table. With \code{species_col}, use
#'       \code{input_row_order} from the
#'       \code{pigauto_data} object, which gives the input row of each
#'       prediction. Observed values are not
#'       retained in this component (except with \code{match_observed = "pmm"}, for the matched traits). Counts are integers; a count column with a
#'       prediction above \code{.Machine$integer.max} is stored as double.
#'       Use \code{impute()} and its
#'       \code{$completed} component for a data.frame that preserves observed
#'       values and fills missing cells when predictions are available.}
#'     \item{imputed_latent}{Numeric matrix (n x p_latent) of predictions in
#'       latent scale.}
#'     \item{se}{Numeric matrix (n x n_original_traits) of per-cell
#'       uncertainty. See the "What \code{$se} means per trait type" section
#'       below. Single-run and multi-draw constructions differ. These
#'       are diagnostic summaries, not calibrated total predictive SDs or
#'       valid inputs to downstream pooling. \code{NULL} if
#'       \code{return_se = FALSE}.}
#'     \item{se_latent}{Numeric matrix on the latent scale, with one column
#'       per latent trait column. Returned when \code{return_se = TRUE} for
#'       current trait-map fits; otherwise \code{NULL}. Binary and categorical
#'       entries are \code{NA}; for \code{zi_count}, only the magnitude
#'       column has a summary.}
#'     \item{se_note}{Explanation of standard errors that are unavailable: for
#'       single rows of repeated-observation fits, and for traits whose measured
#'       values do not vary or, when the intervals come from the standard error,
#'       fewer than 5 are measured. With several rows per species also for rows that need the effect of a covariate
#'       which does not vary among the measured rows, and for compositions. Otherwise \code{NULL}.}
#'     \item{probabilities}{Named list. Binary traits: numeric probability
#'       vector; categorical traits: n x K class-probability matrix;
#'       zi_count traits: probability of nonzero. A single-run
#'       multi_proportion prediction includes its n x K simplex matrix; with
#'       \code{n_imputations > 1} this is the mean of the decoded draws.}
#'     \item{expected_counts}{Named list with one numeric vector per zi_count
#'       trait: the probability of nonzero times the size of the count, not
#'       rounded. With \code{n_imputations > 1}, the mean over the draws.}
#'     \item{interval_lower, interval_upper}{Matrices of the lower and upper
#'       95 percent limits; \code{interval_method} says which rule made them. Values
#'       are on the original trait scale except for ordinal traits, whose
#'       bounds are rounded zero-based indices between 0 and K - 1. Index + 1
#'       gives the position in the ordered factor levels. Limits of counts are
#'       never below 0. Entries can be
#'       \code{NA} for
#'       unsupported traits or when neither a standard error nor a conformal score is
#'       available; both are \code{NULL} when no trait has limits.}
#'     \item{conformal_lower, conformal_upper}{Old copies that go in the next version: the same two matrices under their
#'       names of version 0.13.0, whatever rule made the limits.}
#'     \item{beyond_range}{With \code{gnn = TRUE}, a matrix with one column per
#'       trait that marks gaps outside the measured range. 0: the other values
#'       of the row lie within those of the rows where the trait was measured.
#'       Above 0: they lie outside, by this many standard deviations, one by
#'       one or in combination. \code{NA}: the trait is measured. The data
#'       cannot show the relation outside the range, so such fills may be far
#'       off. Conformal intervals (\code{"conformal"} and \code{"conformal_se"}) there are
#'       wider by the factor 1 + 1.5 times
#'       this distance. \code{NULL} without the network and for
#'       \code{network = "legacy"}.}
#'     \item{conformal_scores}{Named numeric vector of the scores stored in
#'       the fitted model, or \code{NULL} when the fit has no scores.}
#'     \item{interval_method}{Named character vector, one entry per trait:
#'       \code{"se"} (each gap has its own interval), \code{"conformal_se"} (the same, for
#'       a trait that the neural network helps to fill: the standard error of the gap times a
#'       conformal factor of the trait) or \code{"conformal"} (one width
#'       for the trait) for the rule behind the limits of the gaps, \code{"mixed"} when
#'       some gaps got the one and some the other, \code{NA} for a
#'       trait whose gaps have no interval. \code{NULL} when there are no bounds.}
#'     \item{imputed_datasets}{List of M stochastic prediction data.frames when
#'       \code{n_imputations > 1}; \code{NULL} otherwise. Not supported for
#'       downstream inference.}
#'     \item{trait_map}{Trait map from the fitted model.}
#'     \item{imputed_mask}{Only in the \code{prediction} of an \code{\link{impute}} result: \code{TRUE} for a value that was
#'       missing, with the rows of \code{imputed}. The plots use it.}
#'     \item{species_names}{Character vector.}
#'     \item{trait_names}{Character vector.}
#'     \item{n_imputations}{Integer, number of imputations performed.}
#'     \item{ordinal_baseline_routes}{Named baseline paths for ordinal traits
#'       used in this prediction call.}
#'     \item{evaluation_safe_idx}{Latent indices excluded from fitting and
#'       prediction input, used to check held-out scoring.}
#'     \item{few_training}{Names of traits with fewer than two values left for
#'       training, which are not scored.}
#'     \item{calibrated_gates}{The gate weights used for this prediction.}
#'     \item{multi_obs, obs_species, obs_to_species}{Whether there are several rows per
#'       species, and the species of each row.}
#'   }
#' @section Pooling decoded draws:
#' These rules apply to \code{n_imputations > 1}, on the decoded scale.
#'
#' \ifelse{html}{\out{
#' <table>
#' <thead><tr><th scope="col">Type</th><th scope="col">median</th><th scope="col">mean</th><th scope="col">mode</th></tr></thead>
#' <tbody>
#' <tr><td>continuous, unlogged</td><td>mean</td><td>mean</td><td>mean</td></tr>
#' <tr><td>continuous, logged</td><td>median</td><td>median</td><td>median</td></tr>
#' <tr><td>count / proportion / zi_count</td><td>median</td><td>mean</td><td>median</td></tr>
#' <tr><td>ordinal</td><td>rounded mean class index</td><td>rounded mean class index</td><td>modal class</td></tr>
#' <tr><td>binary</td><td>mean probability, then threshold 0.5</td><td>same</td><td>same</td></tr>
#' <tr><td>categorical</td><td>mean class-probability vector, then argmax</td><td>same</td><td>same</td></tr>
#' <tr><td>multi_proportion</td><td>mean composition</td><td>same</td><td>same</td></tr>
#' </tbody>
#' </table>
#' }}{
#' \tabular{llll}{
#'   Type \tab median \tab mean \tab mode \cr
#'   continuous, unlogged \tab mean \tab mean \tab mean \cr
#'   continuous, logged \tab median \tab median \tab median \cr
#'   count / proportion / zi_count \tab median \tab mean \tab median \cr
#'   ordinal \tab rounded mean class index \tab rounded mean class index \tab modal class \cr
#'   binary \tab mean probability, then threshold 0.5 \tab same \tab same \cr
#'   categorical \tab mean class-probability vector, then argmax \tab same \tab same \cr
#'   multi_proportion \tab mean composition \tab same \tab same
#' }
#' }
#' Counts and zi_count values are rounded and clipped to nonnegative integers;
#' the zi_count nonzero probability is always averaged separately, and the
#' value is 0 where this average is below 0.5. A
#' multi_proportion composition is pooled as the mean of the decoded
#' compositions of the draws, whatever \code{pool_method} is, so the pooled
#' rows stay non-negative and sum to 1. This is the arithmetic mean on the
#' simplex, not the mean in CLR space; the individual decoded compositions are
#' also returned in \code{imputed_datasets}.
#'
#' @references
#' Little RJA (1988). "Missing-Data Adjustments in Large Surveys."
#' \emph{Journal of Business & Economic Statistics} 6(3): 287-296.
#' \doi{10.1080/07350015.1988.10509663}. This is a source for predictive
#' mean matching, not validation of pigauto's implementation.
#'
#' van Buuren S, Groothuis-Oudshoorn K (2011). "mice: Multivariate
#' Imputation by Chained Equations in R." \emph{Journal of Statistical
#' Software} 45(3), 1-67. \doi{10.18637/jss.v045.i03}. The
#' \href{https://amices.org/mice/reference/mice.impute.pmm.html}{official mice PMM documentation}
#' describes that software's method; it does not validate pigauto's PMM.
#'
#' @section What \code{$se} means per trait type:
#' For fits with a \code{trait_map}, \code{pred$se} is an
#' \code{n x n_original_traits} matrix of type-dependent diagnostic summaries.
#' Its construction also depends on \code{n_imputations}. It is not a
#' uniformly Gaussian standard error, a calibrated total predictive SD, or
#' an input to Rubin pooling.
#'
#' When species have repeated observations, the joint model for all traits (the
#' default) gives standard errors for single rows, when
#' \code{gnn = FALSE} or when the network gives the trait no weight
#' (see \code{\link{impute}}). It models the spread of rows
#' within species, so continuous, count, proportion, ordinal and zero-inflated count
#' traits have SEs for single rows, unless too few species have several rows or the
#' trait is the same in all rows of a species. Compositions stay \code{NA}.
#' In other fits with repeated observations, numeric \code{se}
#' entries and all \code{se_latent} entries are \code{NA}, for both single
#' and multiple diagnostic draws. Species-summary SEs omit within-species
#' variation and uncertainty in estimated species means. They cannot be used
#' as record-level predictive SDs, including for wholly unobserved species.
#' Binary/categorical probability-based uncertainty scores are retained.
#' \code{se_note} explains this limitation. Interval limits can still be given,
#' subject to their assumptions.
#'
#' \ifelse{html}{\out{
#' <table>
#' <thead><tr><th scope="col">Type</th><th scope="col">Single run</th><th scope="col">More than one draw</th></tr></thead>
#' <tbody>
#' <tr><td>continuous / count / ordinal / proportion</td><td>Selected-baseline latent uncertainty scaled to the original scale, using delta-method back-transformation where applicable.</td><td>As for a single run, at the mean latent prediction. The SD of the baseline is taken from the model, not from the draws; only extra spread from the network is.</td></tr>
#' <tr><td>binary</td><td><code>min(p, 1-p)</code></td><td>The same score using the probability averaged across draws.</td></tr>
#' <tr><td>categorical</td><td><code>1 - max(p_k)</code></td><td>The same score using the class-probability vector averaged across draws.</td></tr>
#' <tr><td>zi_count</td><td>A delta-method summary for <code>expected_counts</code>, the product of <code>P(nonzero)</code> and the back-transformed centre of the non-zero counts (not their mean), combining the spread of a yes/no outcome with the uncertainty of the size. A rough score of how uncertain the cell is: neither the SE of that product nor the SD of a new count.</td><td>Between-draw SD of that product, without an additional baseline-variance term.</td></tr>
#' <tr><td>multi_proportion</td><td><code>NA</code></td><td><code>NA</code></td></tr>
#' </tbody>
#' </table>
#' }}{
#' \describe{
#'   \item{continuous/count/ordinal/proportion}{Single run: selected-baseline
#'     latent uncertainty scaled/back-transformed to the original scale.
#'     Multiple draws: as for a single run, at the mean latent prediction.
#'     The SD of the baseline is taken from the model, not from the draws;
#'     only extra spread from the network is.}
#'   \item{binary}{\code{min(p, 1-p)}, using the mean probability across
#'     draws when \code{n_imputations > 1}.}
#'   \item{categorical}{\code{1 - max(p_k)}, using the mean class-probability
#'     vector across draws when \code{n_imputations > 1}.}
#'   \item{zi_count}{Single run: a delta-method summary that combines the spread
#'     of a yes/no outcome with the uncertainty of the size. A rough score of how
#'     uncertain the cell is: neither the SE of \code{expected_counts} nor the SD
#'     of a new count. Multiple draws: between-draw SD of
#'     \code{expected_counts}, with no additional baseline-variance term.}
#'   \item{multi_proportion}{\code{NA} for either setting.}
#' }
#' }
#'
#' With more than one draw, each source of uncertainty is counted once:
#' \code{se_latent} combines the baseline SD, as for a single run, with any extra
#' spread that the network gives the draws. The blend weight of the baseline
#' does not lower it, because a value pulled towards an average is not better
#' known. Without a GNN it is therefore the same for any number of draws,
#' and the SD of the draws themselves can differ much from it.
#' As for a single run, clamping and PMM do not change
#' these SEs.
#'
#' For a BM Gaussian baseline, the single-run continuous-family source is a
#' model-dependent BM/joint conditional SD. It is not total final
#' blended-prediction uncertainty: it describes uncertainty under the
#' selected baseline, not prediction error in the final baseline--GNN blend.
#' Other route summaries do not inherit that interpretation automatically.
#' Discrete scores measure distance from a
#' certain class prediction, not a Gaussian SE. For compositions, inspect
#' the separate CLR latent summary in \code{se_latent}. The multi-draw
#' construction can contain baseline-draw variation with \code{gnn = FALSE};
#' it should not generally be described as an MC-dropout SE.
#'
#' Older saved fits without a \code{trait_map} use a separate continuous-only
#' legacy prediction path and are not described by this table. For supported
#' downstream multiple-imputation routes, consult
#' the default draws of \code{\link{multi_impute}}, then use
#' \code{\link{with_imputations}} and \code{\link{pool_mi}} under their
#' documented eligibility conditions.
#' @examples
#' \donttest{
#' data(avonet300, tree300)
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(30L)])
#' traits <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                      c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(traits) <- tree$tip.label
#' data <- preprocess_traits(traits, tree)
#' splits <- make_missing_splits(data$X_scaled, trait_map = data$trait_map)
#' fit <- fit_pigauto(data, tree, splits = splits,
#'                    verbose = FALSE)
#' pred <- predict(fit, return_se = TRUE)
#' pred$imputed
#' pred$se
#' pred$probabilities
#' }
#' @export
predict.pigauto_fit <- function(object, newdata = NULL, return_se = TRUE,
                                n_imputations = 1L, baseline_override = NULL,
                                pool_method = c("median", "mean", "mode"),
                                clamp_outliers = FALSE,
                                clamp_factor = 5,
                                match_observed = c("none", "pmm"),
                                pmm_K = 5L, evaluation = FALSE,
                                ..., threads = NULL) {
  force(object)
  .local_threads(threads)
  dots <- list(...)
  unused <- setdiff(names(dots), c(".mask_observed_idx", ".runs_only"))
  if (length(unused) || (length(dots) &&
      (is.null(names(dots)) || any(!nzchar(names(dots)))))) {
    stop("Unused argument(s) in predict(): ",
         paste(c(unused, if (is.null(names(dots)) ||
                              any(!nzchar(names(dots)))) "<unnamed>"), collapse = ", "),
         call. = FALSE)
  }
  pool_method <- match.arg(pool_method)
  match_observed <- match.arg(match_observed)
  .pigauto_assert_predictable_state(object)
  if (!is.logical(clamp_outliers) || length(clamp_outliers) != 1L || is.na(clamp_outliers)) {
    stop("'clamp_outliers' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(clamp_factor) || length(clamp_factor) != 1L ||
      !is.finite(clamp_factor) || clamp_factor < 1) {
    stop("'clamp_factor' must be a single finite numeric >= 1.",
         call. = FALSE)
  }
  pmm_K <- .check_positive_integer(pmm_K, "pmm_K")
  mask_observed_idx <- dots[[".mask_observed_idx"]]
  if (!is.logical(evaluation) || length(evaluation) != 1L || is.na(evaluation)) {
    stop("'evaluation' must be TRUE or FALSE.", call. = FALSE)
  }
  if (evaluation) {
    if (!is.null(newdata) || !is.null(baseline_override)) {
      stop("'evaluation = TRUE' requires newdata = NULL and no baseline_override.",
           call. = FALSE)
    }
    held <- c(object$splits$val_idx, object$splits$test_idx)
    if (!length(held)) {
      stop("'evaluation = TRUE' requires stored validation or test splits.",
           call. = FALSE)
    }
    mask_observed_idx <- unique(c(held, mask_observed_idx))
  }
  n_imp <- .check_positive_integer(n_imputations, "n_imputations")
  .warn_old_settings(n_imputations = n_imp, pool_method = pool_method,
                     match_observed = match_observed, pmm_K = pmm_K)
  cfg       <- object$model_config
  # gnn = FALSE fits (gnn-off contract, S2): the GNN was never constructed or
  # trained, so this function must make ZERO torch:: calls in that path --
  # no get_device(), no ResidualPhyloDAE(), no load_state_dict(), no
  # torch_tensor().  Everything below runs on plain R matrices instead.
  # `isFALSE()` (not `!isTRUE()`) so old saves without a `gnn` field
  # (implicitly GNN-on) fall through to the unchanged torch path.
  gnn_off   <- isFALSE(cfg$gnn)
  if (!gnn_off) {
    cfg$refine_steps <- .check_positive_integer(cfg$refine_steps, "refine_steps")
  }
  device    <- if (!gnn_off) get_device() else NULL
  trait_map <- .fit_trait_map(object)
  has_trait_map <- !is.null(trait_map)

  mps_cov_linear <- NULL
  if (!gnn_off) {
    # Reconstruct model (backward compat with old saves that lack new params)
    per_col                <- isTRUE(cfg$per_column_rs)
    n_gnn_layers           <- cfg$n_gnn_layers %||% 1L
    gate_cap               <- cfg$gate_cap %||% 0.5
    use_attention          <- cfg$use_attention %||% FALSE
    n_user_cov             <- cfg$n_user_cov %||% 0L
    use_transformer_blocks <- cfg$use_transformer_blocks %||% FALSE  # old saves: legacy
    n_heads                <- cfg$n_heads %||% 4L
    ffn_mult               <- cfg$ffn_mult %||% 4L
    use_trait_attention    <- isTRUE(cfg$use_trait_attention)        # old saves: FALSE
    n_trait_heads          <- cfg$n_trait_heads   %||% 2L
    trait_embed_dim        <- cfg$trait_embed_dim %||% 32L
    dropout_cfg            <- cfg$dropout %||% 0.10
    model <- if (identical(cfg$network, "columns")) ColumnNetEnsemble(
      n_nets       = as.integer(cfg$n_nets),
      column_order    = cfg$column_order,
      covariate_order = cfg$covariate_order,
      input_dim    = as.integer(cfg$input_dim),
      hidden_dim   = as.integer(cfg$hidden_dim),
      n_user_cov   = as.integer(n_user_cov),
      n_gnn_layers = as.integer(n_gnn_layers),
      n_heads      = as.integer(n_heads),
      ffn_mult     = as.integer(ffn_mult),
      dropout      = dropout_cfg,
      gate_cap     = gate_cap
    ) else ResidualPhyloDAE(
      input_dim              = as.integer(cfg$input_dim),
      hidden_dim             = as.integer(cfg$hidden_dim),
      coord_dim              = as.integer(cfg$k_eigen),
      cov_dim                = as.integer(cfg$cov_dim),
      per_column_rs          = per_col,
      n_gnn_layers           = as.integer(n_gnn_layers),
      gate_cap               = gate_cap,
      use_attention          = use_attention,
      n_user_cov             = as.integer(n_user_cov),
      dropout                = dropout_cfg,
      use_transformer_blocks = use_transformer_blocks,
      n_heads                = as.integer(n_heads),
      ffn_mult               = as.integer(ffn_mult),
      use_trait_attention    = use_trait_attention,
      n_trait_heads          = as.integer(n_trait_heads),
      trait_embed_dim        = as.integer(trait_embed_dim)
    )
    # Restore the CPU state before moving the rebuilt module to an accelerator.
    # Loading CPU tensors directly into an MPS module can silently miss scalar
    # bias values on some libtorch/macOS combinations (the weight still loads),
    # which drops fixed-effect intercepts from prediction.
    tryCatch(
      model$load_state_dict(object$model_state),
      error = function(e) {
        stop("This pigauto_fit cannot be used after saveRDS()/readRDS(). ",
             "Use save_pigauto() and load_pigauto() instead.",
             call. = FALSE)
      }
    )
    model$to(device = device)
    # Some ARM/MPS libtorch builds expose the correct length-one bias after state
    # loading but omit it from nn_linear()'s forward result.  Preserve the saved
    # direct-covariate parameters so prediction can reconstruct this small fixed-
    # effect term on CPU and bypass the affected MPS kernel entirely.
    cov_weight <- object$model_state[["cov_linear.weight"]]
    cov_bias <- object$model_state[["cov_linear.bias"]]
    if (identical(device$type, "mps") && !is.null(cov_weight) &&
        !is.null(cov_bias) && !is.null(model$cov_linear)) {
      mps_cov_linear <- list(
        weight = as.matrix(as.array(cov_weight$detach()$cpu())),
        bias = as.numeric(as.array(cov_bias$detach()$cpu()))
      )
    }
    gpu_mem_checkpoint("predict: after model rebuild + load_state_dict")
  }

  # Calibrated gates override learned gates.
  # Defensive length check (Fix C.4 / Opus 2026-04-28): when a downstream
  # caller manually overrides `object$calibrated_gates` (and the matching
  # r_cal_bm / r_cal_gnn / r_cal_mean) with a vector whose length does not
  # match the model's latent dim, the (1, k) override tensors broadcast
  # against the (n, p_latent) baseline to a degenerate shape and the
  # propagated `pred` becomes (n, 0) on the next refine step, which then
  # corrupts enc1's input width. Fail loudly with a useful message instead.
  expected_p <- as.integer(cfg$input_dim)
  calibrated_gates <- object$calibrated_gates  # NULL if not available
  if (!is.null(calibrated_gates) && length(calibrated_gates) == 0L) {
    # Treat 0-length override (e.g. rep(0, length(NULL))) as "no calibration".
    calibrated_gates <- NULL
  }
  if (!is.null(calibrated_gates) && length(calibrated_gates) != expected_p) {
    stop("calibrated_gates has length ", length(calibrated_gates),
         " but the model has ", expected_p, " latent column(s). ",
         "Pass a length-", expected_p,
         " numeric vector (one gate per latent column) to override.",
         call. = FALSE)
  }
  for (slot in c("r_cal_bm", "r_cal_gnn", "r_cal_mean", "mean_baseline_per_col")) {
    val <- object[[slot]]
    if (!is.null(val) && length(val) != 0L && length(val) != expected_p) {
      stop("`", slot, "` has length ", length(val),
           " but the model has ", expected_p, " latent column(s). ",
           "All per-column gate / mean overrides must be length ", expected_p, ".",
           call. = FALSE)
    }
  }
  use_calibrated   <- !is.null(calibrated_gates)
  calibration_slot <- function(slot, default) {
    val <- object[[slot]]
    if (is.null(val) || length(val) == 0L) default else val
  }
  numeric_calibration_slot <- function(x, slot) {
    out <- suppressWarnings(as.numeric(x))
    if (length(out) != expected_p || any(!is.finite(out))) {
      stop("`", slot, "` must be a finite numeric vector of length ",
           expected_p, ".", call. = FALSE)
    }
    out
  }

  # Optional baseline override — used by multi_impute_trees(share_gnn = TRUE)
  # to reuse a trained GNN across posterior trees, with only the BM baseline
  # recomputed per tree. Under gnn = FALSE (and no baseline_override),
  # production mode (no `.mask_observed_idx`, i.e. predicting on the fit's
  # own training data) uses `baseline_full` -- fit with splits = NULL, so
  # every observed cell can inform every other cell's baseline. Evaluation
  # mode (`.mask_observed_idx` supplied, e.g. by internal val/test scoring)
  # uses the held-out `baseline` so held-out cells are scored honestly.
  # GNN-on fits with network = "legacy" always use `object$baseline`.
  # GNN-on fits with network = "columns" follow the same rule: their network
  # adds to the baseline and does not read it, so the refitted one can replace it.
  has_full <- gnn_off || identical(cfg$network, "columns")
  effective_baseline <- if (!is.null(baseline_override)) {
    .match_baseline(baseline_override, object$species_names,
                    object$latent_names, "baseline_override",
                    cells_per_column = object$n_obs %||% length(object$species_names),
                    several_rows = isTRUE(object$multi_obs),
                    rows = if (!is.null(object$X_scaled)) .row_key(object$X_scaled, object$covariates, object$latent_names))
  } else if (has_full) {
    if (is.null(mask_observed_idx)) object$baseline_full else object$baseline
  } else {
    object$baseline
  }
  baseline_label <- if (!is.null(baseline_override)) {
    "baseline_override"
  } else if (has_full) {
    if (is.null(mask_observed_idx)) "object$baseline_full" else "object$baseline"
  } else {
    "object$baseline"
  }
  if (!is.matrix(effective_baseline$mu) || !is.matrix(effective_baseline$se)) {
    stop("`", baseline_label, "` must contain `mu` and `se` matrices.",
         call. = FALSE)
  }

  # Prepare data
  multi_obs <- isTRUE(object$multi_obs)
  if (is.null(newdata)) {
    MU_species <- effective_baseline$mu    # n_species x p
    coords     <- object$graph$coords   # n_species x k
    adj        <- object$graph$adj      # n_species x n_species
    D_sq       <- object$graph$D_sq     # n_species x n_species, or NULL for old saves
    obs_to_sp  <- object$obs_to_species # NULL or integer vector
  } else {
    stop("newdata support not yet implemented.")
  }

  # For multi-obs, expand baseline to observation level
  if (multi_obs) {
    n_obs     <- object$n_obs
    n_species <- object$n_species
    MU <- MU_species[obs_to_sp, , drop = FALSE]
    rownames(MU) <- NULL
    if (!is.null(effective_baseline$row_shift) &&
        identical(dim(effective_baseline$row_shift), dim(MU))) {
      MU <- MU + effective_baseline$row_shift
    }
  } else {
    n_obs     <- nrow(MU_species)
    n_species <- n_obs
    MU        <- MU_species
    obs_to_sp <- NULL
  }

  n <- n_obs   # rows in output
  p <- ncol(MU)

  # Baseline SD of every row. With several rows per species this is the SD of
  # the species value, except for the columns where the joint model for all
  # traits gives the SD of a single row (`row_se`; not where a network adds to it).
  row_sd <- function(se, row_part) {
    if (!multi_obs) return(se)
    se <- se[obs_to_sp, , drop = FALSE]
    r <- if (any(as_baseline)) effective_baseline[[row_part]]
    if (is.null(r)) return(se)
    has <- colSums(!is.na(r)) > 0 & as_baseline
    se[, has] <- r[, has]
    se
  }
  # Columns whose prediction is that of the baseline: all without a network, and
  # with the column network those where it has no weight (`same_as_baseline`).
  same_as_baseline <- !gnn_off & identical(cfg$network, "columns") &
    identical(object$interval_method, "se") & is.null(baseline_override) &
    use_calibrated & abs(rep_len(calibration_slot("r_cal_bm", 0), p) - 1) < 1e-8 &
    abs(rep_len(calibration_slot("r_cal_mean", 1), p)) < 1e-8
  as_baseline <- gnn_off | same_as_baseline
  row_bse <- row_sd(effective_baseline$se, "row_se")
  if (multi_obs) {
    row_se <- if (any(as_baseline)) effective_baseline$row_se
    has_row_se <- if (is.null(row_se)) rep(FALSE, ncol(row_bse)) else
      colSums(!is.na(row_se)) > 0 & as_baseline
  }
  if (is.null(p) || is.na(p) || p != expected_p) {
    stop("`", baseline_label, "$mu` has ", p,
         " latent column(s), but the model expects ", expected_p, ".",
         call. = FALSE)
  }
  if (!identical(dim(effective_baseline$se), dim(MU_species))) {
    stop("`", baseline_label, "$se` must be a matrix with the same dimensions as `",
         baseline_label, "$mu`.", call. = FALSE)
  }

  # Prediction-time input mirrors fit-time assembly: observed latent cells
  # remain available as DAE context, while originally-missing cells start at
  # the phylogenetic baseline. Older fit objects did not store X_scaled, so
  # they fall back to the baseline-only seed for backward compatibility.
  X_seed <- MU
  observed_mask <- NULL
  observed_values <- NULL
  if (!is.null(object$X_scaled)) {
    if (!is.matrix(object$X_scaled) ||
        !identical(dim(object$X_scaled), dim(MU))) {
      stop("Stored `X_scaled` must be a matrix with the same dimensions as `",
           baseline_label, "$mu` after any multi-observation expansion.",
           call. = FALSE)
    }
    observed_values <- object$X_scaled
    observed_mask <- !is.na(observed_values)
    if (!is.null(mask_observed_idx)) {
      mask_observed_idx <- as.integer(mask_observed_idx)
      if (anyNA(mask_observed_idx) ||
          any(mask_observed_idx < 1L | mask_observed_idx > length(X_seed))) {
        stop("`.mask_observed_idx` must contain valid linear indices into the ",
             "prediction latent matrix.", call. = FALSE)
      }
      observed_mask[unique(mask_observed_idx)] <- FALSE
    }
    X_seed[observed_mask] <- observed_values[observed_mask]
  }

  has_covariates <- !is.null(object$covariates)
  t_covariates   <- NULL
  t_mps_cov_fixed_effects <- NULL
  if (!gnn_off) {
    t_X_fill <- torch::torch_tensor(X_seed, dtype = torch::torch_float(),
                                    device = device)
    t_MU     <- torch::torch_tensor(MU, dtype = torch::torch_float(),
                                    device = device)
    # Parts of the graph that the network does not read are not in the fit.
    # (fits of earlier versions have all of them)
    uses_graph <- .net_uses_graph(cfg$network, cfg$n_gnn_layers)
    as_float <- function(x) {
      if (uses_graph && !is.null(x)) torch::torch_tensor(x, dtype = torch::torch_float(), device = device)
    }
    t_coords <- as_float(coords)
    t_adj    <- as_float(adj)
    # Squared cophenetic distances for B2 rate-aware attention.
    # NULL for old pigauto_fit objects saved before B2.1 — backward compat.
    # (fits saved by 0.13.0 or earlier have no unit and used the distances as they are)
    t_D_sq <- as_float(if (uses_graph && !is.null(D_sq)) D_sq / (object$graph$attention_unit %||% 1)^2)

    # Observation-to-species mapping tensor
    if (multi_obs) {
      t_obs_to_sp <- torch::torch_tensor(
        as.integer(obs_to_sp), dtype = torch::torch_long(), device = device
      )
    } else {
      t_obs_to_sp <- NULL
    }
    t_observed_mask <- NULL
    t_observed_values <- NULL
    if (!is.null(observed_mask)) {
      t_observed_mask <- torch::torch_tensor(observed_mask,
                                             dtype = torch::torch_bool(),
                                             device = device)
      t_observed_values <- torch::torch_tensor(observed_values,
                                               dtype = torch::torch_float(),
                                               device = device)
    }

    # ---- GNN covariates (environmental conditioners) ------------------------
    # These inputs condition GNN-specific prediction terms. With gnn = FALSE,
    # this GNN input block is absent; any covariate-aware per-column BM effect
    # is already represented in the baseline means supplied to prediction.
    n_cov_cols <- 0L
    if (has_covariates) {
      covariates <- as.matrix(object$covariates)
      if (nrow(covariates) != n) {
        stop("Stored covariates have ", nrow(covariates),
             " row(s), but prediction needs ", n, " row(s).",
             call. = FALSE)
      }
      n_cov_cols <- ncol(covariates)
      t_covariates <- torch::torch_tensor(
        covariates, dtype = torch::torch_float(), device = device
      )
    }
    if (!is.null(mps_cov_linear) && has_covariates) {
      mps_fixed_effects <- covariates %*% t(mps_cov_linear$weight)
      mps_fixed_effects <- sweep(
        mps_fixed_effects, 2L, mps_cov_linear$bias, FUN = "+"
      )
      t_mps_cov_fixed_effects <- torch::torch_tensor(
        mps_fixed_effects, dtype = torch::torch_float(), device = device
      )
    }
    actual_cov_dim <- p + 1L + n_cov_cols
    expected_cov_dim <- as.integer(cfg$cov_dim)
    if (length(expected_cov_dim) == 1L && !is.na(expected_cov_dim) &&
        actual_cov_dim != expected_cov_dim) {
      stop("Prediction covariate tensor would have ", actual_cov_dim,
           " column(s), but the model was fitted with cov_dim = ",
           expected_cov_dim, ". Check the fit object's stored covariates.",
           call. = FALSE)
    }

    gpu_mem_checkpoint("predict: after input tensor creation (adj, D_sq, coords, MU)")
  }

  # ---- Inference (single or MC dropout) ------------------------------------
  latent_runs <- vector("list", n_imp)
  noise_runs  <- vector("list", n_imp)

  if (!gnn_off) {
    # Re-seed the torch generator for stochastic prediction. fit_pigauto()
    # seeds training, but prediction rebuilds the module and then consumes
    # dropout and Normal draws from the process-global torch generator. Without
    # an explicit prediction seed, two otherwise identical impute(..., seed = s)
    # calls can differ according to unrelated torch work performed in between.
    # The stored fit seed makes the public seed contract reproducible while
    # different user seeds still generate different imputations.
    if (n_imp > 1L) {
      if (!is.null(cfg$seed)) {
        prediction_seed <- .offset_seed(cfg$seed, 100000L)
        torch::torch_manual_seed(prediction_seed)
      }
    }
  }

  # Pre-create calibrated gate vectors (once, outside the loop).
  # Three-way blend: pred = r_bm * BM_draw + r_gnn * GNN_delta + r_mean * MEAN
  # Backward-compat fallback: legacy v0.9.1 fits only have calibrated_gates /
  # r_cal (scalar per col). When r_cal_bm / r_cal_mean are missing, reconstruct
  # the 2-way blend as r_bm = 1 - r_cal, r_gnn = r_cal, r_mean = 0, mean = 0.
  if (use_calibrated) {
    r_bm_vec   <- calibration_slot("r_cal_bm", 1 - calibrated_gates)
    r_gnn_vec  <- calibration_slot("r_cal_gnn", calibrated_gates)
    r_mean_vec <- calibration_slot("r_cal_mean", rep(0, length(calibrated_gates)))
    mean_vec   <- calibration_slot("mean_baseline_per_col",
                                   rep(0, length(calibrated_gates)))
    r_bm_vec   <- numeric_calibration_slot(r_bm_vec, "r_cal_bm")
    r_gnn_vec  <- numeric_calibration_slot(r_gnn_vec, "r_cal_gnn")
    r_mean_vec <- numeric_calibration_slot(r_mean_vec, "r_cal_mean")
    mean_vec   <- numeric_calibration_slot(mean_vec, "mean_baseline_per_col")
    if (!gnn_off) {
      t_w_bm          <- torch::torch_tensor(r_bm_vec,   dtype = torch::torch_float(),
                                             device = device)$unsqueeze(1L)
      t_w_gnn         <- torch::torch_tensor(r_gnn_vec,  dtype = torch::torch_float(),
                                             device = device)$unsqueeze(1L)
      t_w_mean        <- torch::torch_tensor(r_mean_vec, dtype = torch::torch_float(),
                                             device = device)$unsqueeze(1L)
      t_mean_baseline <- torch::torch_tensor(mean_vec,   dtype = torch::torch_float(),
                                             device = device)$unsqueeze(1L)
      t_cal_gates     <- t_w_gnn  # legacy alias: downstream code that references
                                   # t_cal_gates directly still gets the GNN gate
    }
  } else if (gnn_off) {
    stop("`gnn = FALSE` fits require calibrated gates (r_cal_bm etc.), but ",
         "this fit has none. This indicates a malformed fit object.",
         call. = FALSE)
  }

  # The cells that this baseline was fitted to, and the numeric columns that do
  # not vary in them: the data say nothing about their spread.
  used <- .used_values(object, effective_baseline,
                       all = if (is.null(baseline_override)) has_full && is.null(mask_observed_idx) else
                         is.null(attr(effective_baseline, "trained_cells")))   # (all measured cells at most)
  if (!identical(dim(used), dim(row_bse))) used <- NULL
  no_spread <- .flat_cols(trait_map, used)
  few_values <- integer(0)

  # Gaps whose predictors lie outside the values the networks learned from.
  beyond <- if (identical(cfg$network, "columns") && has_trait_map &&
                !is.null(observed_mask)) {
    seen <- observed_values
    seen[!observed_mask] <- NA
    .beyond_range(seen, object$covariates, trait_map)
  }

  # Baseline SD (latent / z-score scale) for stochastic prediction diagnostics.
  # Independent Gaussian perturbations are added per latent cell, not drawn
  # jointly from the phylogenetic BM posterior. Cells with zero selected
  # baseline SD receive no Gaussian perturbation. In the GNN path, one
  # perturbed baseline matrix is held fixed across refinement steps; GNN
  # dropout adds further variation when enabled.
  if (n_imp > 1L) {
    # (version B: the SE of the model, not the widened one of the intervals)
    bse_mat <- row_sd(effective_baseline$se_model %||% effective_baseline$se,
                      "row_se_model")             # n x p_latent
    # A cell without an SE is drawn with the SD of a row that needs no slope;
    # its SE is NA below.
    if (multi_obs && anyNA(bse_mat)) {
      plain <- effective_baseline$se[obs_to_sp, , drop = FALSE]
      bse_mat[is.na(bse_mat)] <- plain[is.na(bse_mat)]
    }
    bse_mat[, no_spread] <- 0           # (the draws repeat the fill; the SE is NA below)
    # Where the column networks have weight, the draws get the held-out error of
    # the blend instead of the baseline SD.
    err_mat <- matrix(0, n, p)
    open_cols <- which(is.finite(cfg$network_error %||% NA_real_))
    if (length(open_cols)) {
      bse_mat[, open_cols] <- 0
      err_mat[, open_cols] <- rep(cfg$network_error[open_cols], each = n)
      if (!is.null(observed_mask)) err_mat[observed_mask] <- 0
      if (!is.null(beyond)) for (k in seq_along(trait_map)) {
        lc <- trait_map[[k]]$latent_cols
        err_mat[, lc] <- err_mat[, lc] * .widen_beyond(beyond[, k])
      }
      t_err <- torch::torch_tensor(err_mat, dtype = torch::torch_float(),
                                   device = device)
    }
    if (!gnn_off) {
      t_BM_SE <- torch::torch_tensor(
        bse_mat, dtype = torch::torch_float(), device = device
      )
    }
  }

  if (length(object$networks)) {
    runs <- .gnn_average_runs(object, n_imp, baseline_override = baseline_override,
                              .mask_observed_idx = mask_observed_idx)
    latent_runs <- runs$latent
    noise_runs  <- runs$noise
    rs_val      <- runs$rs
    if (n_imp > 1L) {
      # A column that is open in one of the networks has its spread from the draws alone.
      open_cols <- unique(unlist(lapply(object$networks, function(nw) {
        which(is.finite(nw$model_config$network_error %||% NA_real_))
      })))
      noise_runs <- lapply(noise_runs, function(x) { x[, open_cols] <- 0; x })
    }
  } else if (gnn_off) {
    # ---- Plain-R blend (no GNN): pred = r_bm * MU_m + r_mean * mean_baseline
    # (r_gnn = 0, since there is no GNN delta under gnn = FALSE). There is no
    # refine loop either -- with no GNN correction to refine, one pass per
    # imputation is the whole computation.
    #
    # RNG isolation: seed with cfg$seed + 100000L, the same prediction-seed
    # contract as the torch re-seed above, then restore the caller's RNG
    # state so a seeded predict() has no side effects on unrelated code.
    # With seed = NULL the draws come from the caller's stream and advance
    # it, so repeated unseeded calls give different draws.
    if (!is.null(cfg$seed)) {
      old_seed <- if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
      } else {
        NULL
      }
      on.exit({
        if (!is.null(old_seed)) {
          assign(".Random.seed", old_seed, envir = .GlobalEnv)
        } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
          rm(".Random.seed", envir = .GlobalEnv)
        }
      }, add = TRUE)
    }
    if (n_imp > 1L && !is.null(cfg$seed)) {
      set.seed(.offset_seed(cfg$seed, 100000L))
    }

    # Arm parity with the GNN-on path: `latent_runs[[m]]` stores the raw
    # blend at EVERY cell, observed included -- the GNN-on path never
    # restores observed cells into `last_pred` either (only into `X_iter`,
    # the next refine step's model input), so the two arms must differ only
    # in the GNN term, not in whether observed cells are patched back in.
    # This is safe for BM-eligible columns because `MU` (`baseline_mu`) is
    # already exactly the observed value at observed cells with `se = 0`
    # (bse_mat = 0 there), so `MU_m == MU` at those cells regardless of
    # `n_imp` -- the only thing that changes at an observed cell is the
    # mean-floor pull `r_mean * mean_baseline_per_col`, matching what the
    # GNN-on blend already does at observed cells.
    mean_term <- r_mean_vec * mean_vec   # per-column constant, broadcast over rows
    for (m in seq_len(n_imp)) {
      if (n_imp == 1L) {
        MU_m <- MU
      } else {
        # Add independent Gaussian perturbations per latent cell, scaled by
        # baseline SD. Zero SD means no Gaussian perturbation for that cell.
        noise <- matrix(stats::rnorm(n * p), nrow = n, ncol = p)
        noise_runs[[m]] <- noise * bse_mat
        MU_m  <- MU + noise_runs[[m]]
      }
      pred <- sweep(MU_m, 2, r_bm_vec, "*")
      pred <- sweep(pred, 2, mean_term, "+")
      latent_runs[[m]] <- pred
    }
    rs_val <- rep(0, p)
  } else {
    # Default: deterministic baseline for n_imp == 1 path (same as t_MU).
    # Overwritten each iteration when n_imp > 1.
    t_BM_draw <- t_MU
    test_idx <- object$splits$test_idx
    scored <- if (is.null(cfg$test_adjust)) integer(0) else {
      which(test_idx %in% mask_observed_idx)
    }

    for (m in seq_len(n_imp)) {
      last_pred <- NULL
      if (n_imp == 1L) {
        model$eval()
        X_iter <- t_X_fill$clone()
        # t_BM_draw stays as t_MU  → blend is identical to original single-pass
      } else {
        model$train()   # activates dropout on GNN hidden layers
        # Add independent Gaussian perturbations per latent cell, scaled by
        # baseline SD. Zero SD means no Gaussian perturbation for that cell.
        noise     <- .torch_random(torch::torch_randn, c(n, p), device)
        t_BM_draw <- t_MU + noise * t_BM_SE   # fixed BM draw for this m
        noise_runs[[m]] <- as.matrix((noise * t_BM_SE)$cpu())
        X_iter    <- t_BM_draw$clone()          # GNN input starts from BM draw
        if (!is.null(t_observed_mask)) {
          X_iter <- torch::torch_where(t_observed_mask, t_observed_values, X_iter)
        }
      }
      torch::with_no_grad({
        mask_ind0 <- torch::torch_zeros(c(n, 1L), device = device)
        steps <- if (inherits(model, "ColumnNetEnsemble")) 1L else cfg$refine_steps
        for (step in seq_len(steps)) {
          covs0 <- make_covs_tensor(t_MU, mask_ind0, t_covariates)
          out   <- model(X_iter, t_coords, covs0, t_adj, t_obs_to_sp,
                         D_sq = t_D_sq, visible = t_observed_mask)
          if (length(scored)) {
            out$delta <- .use_test_adjust(out$delta, MU, test_idx[scored],
                                          cfg$test_adjust[scored])
          }
          # Use this run's perturbed baseline value in the blend. The baseline
          # perturbation can contribute variation even when the GNN weight is 0.
          if (use_calibrated) {
            pred <- t_w_bm * t_BM_draw + weighted_gnn_delta(t_w_gnn, out$delta) +
                    t_w_mean * t_mean_baseline
          } else {
            pred <- (1 - out$rs) * t_BM_draw + weighted_gnn_delta(out$rs, out$delta)
          }
          if (!is.null(t_mps_cov_fixed_effects)) {
            pred <- pred + t_mps_cov_fixed_effects
          } else if (!is.null(out$fixed_effects)) {
            pred <- pred + out$fixed_effects
          }
          if (!isTRUE(as.logical(torch::torch_isfinite(pred)$all()$item()))) {
            stop_nonfinite_output(
              device,
              "GNN refinement produced non-finite output; refit with a lower learning rate (`lr`).")
          }
          if (n_imp > 1L && length(open_cols)) {
            pred <- pred + t_err * .torch_random(torch::torch_randn, c(n, p), device)
          }
          last_pred <- pred
          # Drop the previous X_iter before binding the new one so that the
          # old forward-pass intermediates (attention matrices, FFN outputs,
          # and all their stored views) become unreachable and available for
          # the caching allocator to reclaim on cuda_empty_cache().  At
          # n=5000 with refine_steps=8 and n_imputations=5, skipping this
          # step causes ~22 GB of attention-per-step to pile up across
          # refinements -- see job 4745401 (n=5000, DEBUG_GPU_MEM=1) for
          # the reproducer.
          X_iter <- if (!is.null(t_observed_mask)) {
            torch::torch_where(t_observed_mask, t_observed_values, pred)
          } else {
            pred
          }
          # Preserve `out` for the last-iteration reference at line ~283
          # (rs_val <- out$rs$cpu()$squeeze()).  Drop covs0 and pred
          # which are safe to release -- X_iter holds the latest pred's
          # value and the next iteration rebinds both.
          rm(covs0, pred)
        }
        rm(mask_ind0)
      })
      # Release the accumulated intra-draw intermediates before the next
      # MI draw starts. cuda_empty_cache() actually reclaims the allocator
      # blocks -- without it, torch holds the 22 GB chunk forever.
      if (torch::cuda_is_available()) {
        try(torch::cuda_empty_cache(), silent = TRUE)
      }
      if (is.null(last_pred)) last_pred <- X_iter
      latent_runs[[m]] <- as.matrix(last_pred$cpu())
      gpu_mem_checkpoint(sprintf("predict: after MI draw %d / %d", m, n_imp))
    }

    # Residual scale (per-column vector or legacy scalar)
    rs_val <- as.numeric(out$rs$cpu()$squeeze())
  }

  # (the network works in single precision; an average has this from each network)
  if (n_imp == 1L && any(same_as_baseline) && !length(object$networks)) {
    latent_runs[[1L]][, same_as_baseline] <- MU[, same_as_baseline]
  }

  if (isTRUE(dots[[".runs_only"]])) {
    return(list(latent = latent_runs, noise = noise_runs, rs = rs_val))
  }

  # Latent SD of each prediction: the baseline SD for one run, and from the
  # draws themselves for several (they already carry the baseline noise).
  latent_sd <- row_bse
  if (length(object$networks) && n_imp == 1L) {
    latent_sd <- sqrt(latent_sd^2 + runs$var)     # and that of the average of the networks
  }
  if (n_imp > 1L) {
    if (length(open_cols)) latent_sd[, open_cols] <- 0
    latent_sd <- .draw_latent_se(latent_runs, noise_runs, latent_sd,
                                 if (use_calibrated) r_bm_vec else 1 - rs_val)
  }

  # ---- Legacy path: no trait_map (old pigauto_fit objects) -----------------
  if (!has_trait_map) {
    return(decode_continuous_legacy(latent_runs, object, rs_val,
                                   return_se, n_imp, list(se = latent_sd)))
  }

  # ---- Mixed-type decoding -------------------------------------------------
  row_labels <- if (multi_obs) object$obs_species else object$species_names
  if (length(object$probability_calibration)) {
    latent_runs <- lapply(latent_runs, .pigauto_scale_latent,
                          trait_map = trait_map,
                          slopes = object$probability_calibration)
  }
  # Issue 379, version B: an ordered class has its expected value as latent
  # prediction; the class itself is decoded from the class of the baseline.
  # (classes in repeated rows have it row by row, R/row_classes.R)
  class_shift <- effective_baseline$row_class_shift %||% effective_baseline$class_shift
  if (!is.null(class_shift)) {
    if (multi_obs && is.null(effective_baseline$row_class_shift)) class_shift <- class_shift[obs_to_sp, , drop = FALSE]
    class_shift <- sweep(class_shift, 2L,
                         if (use_calibrated) r_bm_vec else 1 - rs_val, `*`)
  }
  # Hidden cells must not set the cap of their own predictions.
  decode_map <- if (clamp_outliers && length(mask_observed_idx) && !is.null(object$X_scaled)) {
    .visible_max(trait_map, object$X_scaled, mask_observed_idx)
  } else trait_map
  decode_results <- lapply(latent_runs, function(lat) {
    if (!is.null(class_shift)) lat <- lat + class_shift
    decode_from_latent(lat, decode_map, row_labels,
                        clamp_outliers = clamp_outliers,
                        clamp_factor   = clamp_factor)
  })

  # ---- Phase G' (2026-05-01): Predictive Mean Matching --------------------
  # When match_observed = "pmm", replace the back-transformed prediction at
  # each missing cell with an observed value from the K nearest donors.
  # Imputed values are guaranteed to lie in the observed-data range; no
  # extrapolation is possible (Little 1988; Buuren mice).  Discrete-class
  # types (binary / categorical / ordinal / multi_proportion) are no-op.
  # Untransformed continuous: no-op (no expm1 tail risk).
  if (identical(match_observed, "pmm")) {
    if (is.null(object$X_scaled)) {
      stop("match_observed = 'pmm' requires a fit object with X_scaled. ",
           "This fit was produced by an older pigauto version; refit with ",
           "v0.9.1.9012+ to enable PMM.", call. = FALSE)
    }
    X_orig <- recover_X_orig(object$X_scaled, trait_map)
    if (!is.null(mask_observed_idx)) {
      row_i <- ((mask_observed_idx - 1L) %% n) + 1L
      col_j <- ceiling(mask_observed_idx / n)
      for (tm in trait_map) {
        trait_rows <- row_i[col_j %in% tm$latent_cols]
        if (length(trait_rows) > 0L && tm$name %in% names(X_orig)) {
          X_orig[unique(trait_rows), tm$name] <- NA
        }
      }
    }
    decode_results <- apply_pmm_to_decoded(
      decode_results, trait_map, X_orig,
      K = pmm_K,
      # multi_impute_trees() sets the offset, so that no two trees choose
      # donors with the same random numbers.
      base_seed = .offset_seed(object$model_config$seed,
                               getOption("pigauto.pmm_seed_offset", 0L))
    )
  }

  if (n_imp == 1L) {
    imputed     <- .fill_likely_zeros(decode_results[[1]], trait_map, identical(match_observed, "pmm"))
    probs       <- decode_results[[1]]$probabilities
    expected    <- decode_results[[1]]$expected_counts
    latent_pred <- latent_runs[[1]]
  } else {
    pool <- pool_imputations(decode_results, latent_runs, trait_map,
                              pool_method = pool_method,
                              matched = identical(match_observed, "pmm"))
    imputed     <- .fill_likely_zeros(pool, trait_map, identical(match_observed, "pmm"))
    probs       <- pool$probabilities
    expected    <- pool$expected_counts
    latent_pred <- pool$latent_mean
  }

  rownames(latent_pred) <- row_labels
  lat_names <- latent_names_from_map(trait_map)
  if (length(lat_names) == ncol(latent_pred)) {
    colnames(latent_pred) <- lat_names
  }

  # ---- SE ------------------------------------------------------------------
  se_mat <- NULL
  se_latent_mat <- NULL
  se_note <- NULL
  if (return_se) {
    # Row names for output
    row_names <- if (multi_obs) object$obs_species else object$species_names

    if (n_imp > 1L) {
      se_mat <- compute_mc_se(decode_results, trait_map,
                              latent_sd, latent_pred,
                              row_names)
    } else {
      se_mat <- compute_single_se(latent_runs[[1]], probs, trait_map,
                                  latent_sd, row_names)
    }

    se_latent_mat <- compute_latent_se(latent_runs, trait_map,
                                       latent_sd, row_names)
    if (multi_obs && anyDuplicated(obs_to_sp) > 0L) {
      # Species-summary SE omits within-species variation and uncertainty in
      # estimated species means. It is not an observation-level predictive SD,
      # even for species with no observed values. More diagnostic draws do not
      # supply the missing variance components (#315). Only the joint model for
      # all traits has them, for the traits in `has_row_se`.
      no_se <- Filter(function(tm) !tm$type %in% c("binary", "categorical") &&
                        !all(has_row_se[if (tm$type == "zi_count") tm$latent_cols[2L] else
                          tm$latent_cols]), trait_map)
      for (tm in no_se) {
        se_mat[, tm$name] <- NA_real_
        se_latent_mat[, tm$latent_cols] <- NA_real_
      }
      # (the joint model ran: advice to switch it on would be wrong)
      row_model <- gnn_off && !is.null((object$baseline_full %||% object$baseline)$joint_latent)
      if (length(no_se)) {
        se_note <- paste0(
          "Observation-level SEs are unavailable for repeated species rows",
          if (any(has_row_se)) paste0(" (", paste(vapply(no_se, `[[`, "", "name"),
                                                  collapse = ", "), ")"),
          "; numeric SEs ",
          "and baseline coverage_95 are NA. Binary/categorical uncertainty ",
          "scores remain available. The interval bounds are for predictions, ",
          "not downstream coefficient confidence intervals.",
          if (any(has_row_se) || row_model) paste0(
            " A numeric trait has no SE when it is the same in all rows of a ",
            "species, or when too few species have several measured rows of it for the number of traits and ",
            "covariates; see ?impute."),
          if (!any(has_row_se) && !row_model) paste0(
            " The joint model for all traits gives numeric traits an SE for each ",
            "row: use gnn = FALSE and trait_model = \"joint\"; see ?impute.")
        )
      }
    }
  }

  # Cells whose SE cannot be known.
  if (has_trait_map) {
    # Two to four measured values: they vary, but an SE from so few is far too
    # small too often (in tests a 95% interval held 61% to 85%). All numeric
    # traits of a fit with intervals from the SE, also one that the joint model
    # left to the older model (two values); other fits predict as they did.
    # (Nor fits saved before `interval_requested` existed.)
    few_values <- .few_cols(object, trait_map, used, no_spread)
    one <- character(); few <- character(); part <- character()
    for (tm in trait_map) {
      if (!tm$type %in% c("continuous", "count", "ordinal", "proportion", "zi_count")) next
      j <- tm$latent_cols[length(tm$latent_cols)]
      # One value, or equal values: the data say nothing about the spread, and
      # what the model gives is the unit it was fitted in.
      if (j %in% no_spread) {
        gone <- (!is.na(row_bse[, j]) & row_bse[, j] > 0) | (if (is.null(used)) FALSE else is.na(used[, j]))
        if (any(gone)) one <- c(one, tm$name)
      } else if (j %in% few_values) {
        gone <- is.na(used[, j])
        if (any(gone)) few <- c(few, if (tm$type == "zi_count") paste(tm$name, "(counts above 0)") else tm$name)
      } else {
        gone <- is.na(row_bse[, j])
        if (any(gone) && !all(gone)) part <- c(part, tm$name)
      }
      if (!is.null(se_mat)) {
        se_mat[gone, tm$name] <- NA_real_
        se_latent_mat[gone, j] <- NA_real_
      }
      row_bse[gone, j] <- NA_real_
    }
    mixes <- if (return_se && multi_obs) {
      vapply(Filter(function(tm) tm$type == "multi_proportion" && all(has_row_se[tm$latent_cols]), trait_map), `[[`, "", "name")
    }
    if (!return_se && (!is.null(baseline_override) || !length(.se_interval_traits(object, trait_map, effective_baseline)))) {
      one <- part <- character()          # (`few` also takes an interval away)
    }
    se_note <- c(se_note, if (length(one)) paste0(
      "No SE for ", paste(one, collapse = ", "), ": the measured values do not ",
      "vary (or there is only one), so their spread is unknown."),
      if (length(few)) paste0(
        "No SE for ", paste(few, collapse = ", "), ": fewer than 5 values were ",
        "measured, too few to know how uncertain a filled value is."),
      if (length(part)) paste0(
        "Some rows of ", paste(part, collapse = ", "), " have no SE: they need the ",
        "effect of a covariate that does not vary among the measured rows of a species.",
        if (identical(object$interval_requested, "auto") && multi_obs) {
          " Their intervals have the same width for all such rows of a trait."
        }),
      if (length(mixes)) paste0(
        "No SE for ", paste(mixes, collapse = ", "), ": the parts of a composition vary together. multi_impute() gives ",
        "a standard error and an interval for each missing part."))
    if (length(se_note)) se_note <- paste(se_note, collapse = " ")
  }

  # ---- Conformal prediction intervals -----------------------------------
  conformal_lower <- NULL
  conformal_upper <- NULL
  conformal_scores_out <- object$conformal_scores
  se_traits <- if (is.null(baseline_override)) {
    .se_interval_traits(object, trait_map, effective_baseline)
  } else {
    character()
  }
  # Traits that the network helps to fill: see .conformal_per_se().
  scaled_traits <- if (is.null(baseline_override) && !multi_obs &&
                       identical(object$interval_method, "se") && !is.null(object$conformal_per_se)) {
    q <- object$conformal_per_se
    setdiff(colnames(q)[is.finite(q[1L, ])], se_traits)
  }
  interval_method <- NULL

  if ((!is.null(conformal_scores_out) || length(se_traits)) && has_trait_map) {
    n_traits <- length(trait_map)
    conformal_lower <- matrix(NA_real_, nrow = n, ncol = n_traits)
    conformal_upper <- matrix(NA_real_, nrow = n, ncol = n_traits)
    colnames(conformal_lower) <- vapply(trait_map, "[[", character(1), "name")
    colnames(conformal_upper) <- vapply(trait_map, "[[", character(1), "name")
    rownames(conformal_lower) <- row_labels
    rownames(conformal_upper) <- row_labels
    interval_method <- stats::setNames(rep(NA_character_, n_traits),
                                       colnames(conformal_lower))

    # Mondrian (B2, 2026-08-16): each target cell's conformal score
    # depends on its phylogenetic locality relative to the SAME
    # training-time observed set used at calibration (fit_pigauto.R's
    # M_obs_mat = observed AND not held out for val/test). Reconstructed
    # here from object$X_scaled + object$splits rather than stored
    # directly on the fit, matching how PMM (match_observed = "pmm")
    # already recovers observed cells from X_scaled above. Single-obs
    # only -- fit_pigauto() errors at fit time for multi_obs, so
    # `multi_obs` here should already be FALSE whenever this fires; the
    # check is defensive.
    #
    # Per-cell stratum logic extracted to mondrian_cell_scores() so
    # multi_impute()'s conformal draws can reuse it identically (see that
    # function's roxygen for the refactor rationale).
    cell_scores <- if (!multi_obs) {
      mondrian_cell_scores(object, D_sq, trait_map, n)
    } else {
      NULL
    }

    if (is.null(baseline_override) && is.null(mask_observed_idx) && multi_obs &&
        identical(object$interval_method, "se") &&
        is.null(object$interval_requested)) {
      has_se <- function(b, tm) is.matrix(b$row_se) && !all(is.na(b$row_se[, tm$latent_cols[1L]]))
      lost <- vapply(Filter(function(tm) tm$type == "continuous" && has_se(object$baseline_full, tm) &&
                              !has_se(object$baseline, tm), trait_map), `[[`, "", "name")
      if (length(lost)) {
        none <- lost[is.na(unname(conformal_scores_out %||% NA)[match(lost, names(conformal_scores_out))])]
        warning("No interval of value plus or minus 1.96 SE for ", paste(lost, collapse = ", "),
                ": without the values set aside for checks, too few repeated rows are left to estimate how rows ",
                "vary within a species. ",
                if (length(setdiff(lost, none))) paste0("Conformal intervals instead: ", paste(setdiff(lost, none), collapse = ", "), ". "),
                if (length(none)) paste0("No interval at all: ", paste(none, collapse = ", "), "."), call. = FALSE)
      }
    }

    # Rows whose value of a trait is a fill (a gap, or hidden for a check).
    filled_in <- function(tm) if (is.null(observed_mask)) TRUE else !observed_mask[, tm$latent_cols[1L]]

    for (tm in trait_map) {
      nm <- tm$name
      lc <- tm$latent_cols

      if (!(tm$type %in%
            c("continuous", "count", "ordinal", "proportion", "zi_count"))) next
      use_se <- nm %in% se_traits
      if (!use_se && (is.null(conformal_scores_out) ||
                      is.na(conformal_scores_out[nm]))) next

      # zi_count is scored on the magnitude (log1p-z) column, not the
      # Bernoulli gate -- must match fit_helpers.R's compute_conformal_scores()
      # `score_col`, both for reading conformal_scores_out[nm] above.
      score_col <- if (identical(tm$type, "zi_count")) lc[2L] else lc[1L]

      # Equal measured values say nothing about the spread: no interval (see
      # `se_note`). A conformal width of 0 stays only where it was asked for.
      if (score_col %in% c(no_spread, few_values) && isTRUE(object$interval_requested %in% c("auto", "se"))) next

      # q_vec: per-row conformal half-width. Constant (global score) for
      # "split" / "bootstrap"; per-row near/far stratum score for
      # "mondrian" (rows whose locality can't be computed, e.g. no
      # observed species for this trait, keep the global fallback value).
      # interval_method = "se" uses the baseline SE of each cell instead. It
      # reads the baseline SE itself: se_latent also holds between-draw spread.
      q_vec <- if (use_se) {
        # (with several rows per species: the SE of the row itself or none, never
        # the SE of the species value)
        1.96 * (if (multi_obs) effective_baseline$row_se[, score_col] %||% rep(NA_real_, n) else
          row_bse[, score_col])
      } else if (nm %in% scaled_traits) {
        # The SE of the gap times the conformal factor of the trait. A measured
        # value has no SE, and keeps the width of the trait.
        k <- object$conformal_per_se[, nm]
        s <- row_bse[, score_col]
        ifelse(!is.na(s) & s > 0, k[["q"]] * pmax(s, k[["least"]]), conformal_scores_out[nm])
      } else if (!is.null(cell_scores) && !is.na(cell_scores$scores[1L, nm])) {
        cell_scores$scores[, nm]
      } else {
        rep(conformal_scores_out[nm], n)
      }
      # Several rows per species, and a network that helps to fill the trait: the width
      # comes from single rows left out, most of them of species with other measured
      # rows. A species without any is known less well, so its rows get at least the
      # width of the joint model.
      if (!use_se && multi_obs && identical(object$interval_method, "se") && !is.null(used) &&
          is.matrix(effective_baseline$row_se)) {
        sp <- object$obs_to_species
        unseen <- !(sp %in% sp[!is.na(used[, score_col])])
        q_vec[unseen] <- pmax(q_vec[unseen], 1.96 * effective_baseline$row_se[unseen, score_col], na.rm = TRUE)
      }
      # Gaps outside the measured range: wider conformal limits.
      if (!is.null(beyond) && !use_se) q_vec <- q_vec * .widen_beyond(beyond[, nm])
      # A row of a repeated species whose SE cannot be known keeps the width of
      # the trait, unless the user asked for SE intervals only (see `se_note`).
      own <- use_se & !is.na(q_vec)
      if (use_se && multi_obs && identical(object$interval_requested, "auto") &&
          !is.na(conformal_scores_out[nm] %||% NA)) {
        q_vec[is.na(q_vec)] <- conformal_scores_out[nm]
      }
      # The rule, named after what these rows got: the hidden cells of the trait
      # when there are any (a check), else its gaps, else all rows.
      hid <- mask_observed_idx[((mask_observed_idx - 1L) %/% n + 1L) %in% lc]
      gap <- if (length(hid)) seq_len(n) %in% ((hid - 1L) %% n + 1L) else
        if (!is.null(object$X_scaled)) is.na(object$X_scaled[, lc[1L]]) else rep(TRUE, n)
      if (!any(gap)) gap[] <- TRUE
      has <- gap & !is.na(q_vec)
      interval_method[nm] <- if (!any(has)) NA_character_ else if (all(own[has])) "se" else
        if (any(own[has])) "mixed" else if (nm %in% scaled_traits) "conformal_se" else "conformal"

      if (tm$type == "continuous") {
        # Convert conformal score from latent to original scale
        pred_latent <- latent_pred[, lc[1]]
        pred_low  <- (pred_latent - q_vec) * tm$sd + tm$mean
        pred_high <- (pred_latent + q_vec) * tm$sd + tm$mean
        if (isTRUE(tm$log_transform)) {
          conformal_lower[, nm] <- exp(pred_low)
          conformal_upper[, nm] <- exp(pred_high)
        } else {
          conformal_lower[, nm] <- pred_low
          conformal_upper[, nm] <- pred_high
        }

      } else if (tm$type == "count") {
        # (a bound that is a whole number up to rounding is one: 4 is in [1, 4])
        pred_latent <- latent_pred[, lc[1]]
        conformal_lower[, nm] <- pmax(count_from_latent(pred_latent - q_vec, tm), 0)
        conformal_upper[, nm] <- pmax(count_from_latent(pred_latent + q_vec, tm), 0)
        if (use_se || nm %in% scaled_traits) {
          wide <- .whole_limits(conformal_lower[, nm], conformal_upper[, nm], q_vec, filled_in(tm))
          conformal_lower[, nm] <- wide$lower
          conformal_upper[, nm] <- wide$upper
        }

      } else if (tm$type == "ordinal") {
        pred_latent <- latent_pred[, lc[1]]
        pred_low  <- (pred_latent - q_vec) * tm$sd + tm$mean
        pred_high <- (pred_latent + q_vec) * tm$sd + tm$mean
        K <- length(tm$levels)
        conformal_lower[, nm] <- pmin(pmax(round(pred_low), 0), K - 1L)
        conformal_upper[, nm] <- pmin(pmax(round(pred_high), 0), K - 1L)
        if (!is.null(class_shift)) {
          # The median class can differ from the class nearest the
          # expected value; the interval holds it in any case.
          filled <- as.integer(imputed[[nm]]) - 1L
          conformal_lower[, nm] <- pmin(conformal_lower[, nm], filled)
          conformal_upper[, nm] <- pmax(conformal_upper[, nm], filled)
        }

      } else if (tm$type == "proportion") {
        pred_latent <- latent_pred[, lc[1]]
        pred_low  <- (pred_latent - q_vec) * tm$sd + tm$mean
        pred_high <- (pred_latent + q_vec) * tm$sd + tm$mean
        low  <- stats::plogis(pred_low)
        high <- stats::plogis(pred_high)
        # Measured 0 and 1 are stored as 0.001 and 0.999, so an interval that
        # reaches a stored limit cannot exclude the endpoint.
        at0 <- which(low <= 0.001 + 1e-8)
        at1 <- which(high >= 0.999 - 1e-8)
        low[at0]  <- 0
        high[at0] <- pmax(high[at0], 0.001 + 1e-8)
        high[at1] <- 1
        low[at1]  <- pmin(low[at1], 0.999 - 1e-8)
        conformal_lower[, nm] <- low
        conformal_upper[, nm] <- high

      } else if (tm$type == "zi_count") {
        # Conditional-on-nonzero interval: back-transform the magnitude
        # latent (log1p-z of counts | nonzero) +/- the conformal half-width,
        # which was calibrated on this same magnitude column
        # (fit_helpers.R's compute_conformal_scores(), score_col = lc[2]).
        # This is NOT an interval for E[X] = P(nonzero) * E[count|nonzero] --
        # see the "Conformal intervals" details above and pred$probabilities
        # for the gate probability P(nonzero).
        pred_latent <- latent_pred[, score_col]
        conformal_lower[, nm] <- .zi_size(pred_latent - q_vec, tm)
        conformal_upper[, nm] <- .zi_size(pred_latent + q_vec, tm)
        if (use_se || nm %in% scaled_traits) {
          # (sizes with decimals can be below 1, but never 0)
          wide <- .whole_limits(conformal_lower[, nm], conformal_upper[, nm], q_vec, filled_in(tm))
          conformal_lower[, nm] <- pmax(wide$lower, min(1, tm$obs_min, na.rm = TRUE))
          conformal_upper[, nm] <- wide$upper
        }
      }
    }
  }

  # ---- Stochastic completed data sets for prediction diagnostics ------------
  imputed_datasets <- if (n_imp > 1L) {
    lapply(decode_results, .fill_likely_zeros, trait_map = trait_map,
           matched = identical(match_observed, "pmm"))
  }

  ordinal_traits <- Filter(function(tm) identical(tm$type, "ordinal"), trait_map)
  ordinal_names <- vapply(ordinal_traits, "[[", character(1), "name")
  ordinal_routes <- stats::setNames(
    as.character((effective_baseline$path %||% character())[ordinal_names]), ordinal_names
  )

  out <- structure(
    list(
      imputed          = imputed,
      imputed_latent   = latent_pred,
      se               = se_mat,
      se_latent        = se_latent_mat,
      se_note          = se_note,
      few_training     = .few_training(object$X_scaled, trait_map,
                                       c(object$splits$val_idx, object$splits$test_idx)),
      ordinal_baseline_routes = ordinal_routes,
      probabilities    = probs,
      expected_counts  = expected,
      imputed_datasets = imputed_datasets,
      interval_lower   = conformal_lower,
      interval_upper   = conformal_upper,
      # (the older names of the same limits)
      conformal_lower  = conformal_lower,
      conformal_upper  = conformal_upper,
      conformal_scores = conformal_scores_out,
      interval_method  = interval_method,
      beyond_range     = beyond,
      calibrated_gates = calibrated_gates,
      trait_map        = trait_map,
      species_names    = object$species_names,
      obs_species      = if (multi_obs) object$obs_species else NULL,
      obs_to_species   = obs_to_sp,
      multi_obs        = multi_obs,
      trait_names      = object$trait_names,
      n_imputations    = n_imp,
      evaluation_safe_idx = if (is.null(baseline_override)) {
        as.integer(union(which(is.na(object$X_scaled)),
          intersect(mask_observed_idx,
                    c(object$splits$val_idx, object$splits$test_idx))))
      } else integer(0)
    ),
    class = "pigauto_pred"
  )
  # Version B: the latent value of an ordered class is its expected class.
  if (!is.null(class_shift)) out$expected_class <- TRUE
  out
}


# ---- Internal: numeric traits whose uncertainty the data cannot show ------------

# The latent matrix with only the values that `baseline` was fitted to: by its own
# record or, without one, all measured values (`all`) or those outside the splits.
.used_values <- function(object, baseline, all) {
  used <- object$X_scaled
  if (is.null(used)) return(NULL)
  trained <- attr(baseline, "trained_cells")
  if (!is.null(trained)) used[setdiff(seq_along(used), trained)] <- NA else
    if (!all) used[c(object$splits$val_idx, object$splits$test_idx)] <- NA
  used
}

# The latent column that holds the values of a numeric trait, else NULL.
.value_col <- function(tm) {
  if (tm$type %in% c("continuous", "count", "ordinal", "proportion", "zi_count")) {
    as.integer(tm$latent_cols[length(tm$latent_cols)])
  }
}

# Columns with one value or equal values.
.flat_cols <- function(trait_map, used) {
  as.integer(unlist(lapply(trait_map, function(tm) {
    j <- .value_col(tm)
    if (is.null(j)) return(NULL)
    if (isFALSE(tm$spread_known) || (!is.null(used) && .is_flat(used[!is.na(used[, j]), j]))) j
  })))
}

# Columns with two to four values that vary, in fits with intervals from the SE.
.few_cols <- function(object, trait_map, used, flat) {
  if (is.null(used) || is.null(object$interval_requested) ||
      !identical(object$interval_method, "se")) return(integer(0))
  as.integer(unlist(lapply(trait_map, function(tm) {
    j <- .value_col(tm)
    if (!is.null(j) && !j %in% flat && sum(!is.na(used[, j])) < 5L) j
  })))
}

# Numeric traits that predict(object) gives no interval for one of these reasons.
.no_interval_traits <- function(object) {
  if (!isTRUE(object$interval_requested %in% c("auto", "se"))) return(character())
  off <- isFALSE(object$model_config$gnn)
  used <- .used_values(object, if (off) object$baseline_full else object$baseline, all = off)
  flat <- .flat_cols(object$trait_map, used)
  cols <- c(flat, .few_cols(object, object$trait_map, used, flat))
  none <- vapply(object$trait_map, function(tm) any(.value_col(tm) %in% cols), logical(1L))
  as.character(vapply(object$trait_map[none], `[[`, "", "name"))
}


# ---- Internal: traits whose interval is value +/- 1.96 SE -----------------------
#
# Traits of a fit made with interval_method = "se" (the rule that "auto" takes
# where it can), and only where the prediction is the baseline itself: with any
# weight on the grand mean the baseline SE no longer describes the prediction.
# In the older model only continuous traits, and none with covariates. In the
# joint model for all traits also counts, proportions, ordered classes and the
# size of a zero-heavy count, tested with one row per species.

# `baseline` is the fit that makes the prediction: by default the one that fills
# the table, not the one with values set aside for checks.
.se_interval_traits <- function(object, trait_map,
                                baseline = object$baseline_full %||% object$baseline) {
  if (!identical(object$interval_method, "se")) return(character())
  # With several rows per species: only where this fit has the SD of a row. (Fits
  # saved before `interval_requested` existed keep their rule: both fits need it.)
  row_ok <- function(b, j) is.null(b) || (is.matrix(b$row_se) && !all(is.na(b$row_se[, j])))
  in_joint <- function(b, nm) {
    is.null(b) || identical(unname(b$path[nm]), "two_part")
  }
  keep <- vapply(trait_map, function(tm) {
    j <- if (identical(tm$type, "zi_count")) tm$latent_cols[2L] else tm$latent_cols[1L]
    joint <- !is.null(object$baseline) && in_joint(baseline, tm$name)
    (if (identical(tm$type, "continuous")) joint || is.null(object$covariates) else
      joint && tm$type %in% c("count", "proportion", "ordinal", "zi_count")) &&
      isTRUE(all.equal(unname(object$r_cal_bm[j]), 1)) &&
      isTRUE(all.equal(unname(object$r_cal_mean[j]), 0)) &&
      (!isTRUE(object$multi_obs) ||
         (row_ok(baseline, j) &&
            (row_ok(object$baseline, j) || !is.null(object$interval_requested))))
  }, logical(1L))
  vapply(trait_map[keep], "[[", character(1L), "name")
}


# Limits of a count from its SE, moved outwards to whole numbers: between two
# whole numbers there is no possible count, and the fill would be outside. A
# measured cell (half-width `q` 0) keeps its value; a fill (`filled`) can have an
# SE of 0 too, next to a measured species at distance 0.
.whole_limits <- function(lower, upper, q, filled = FALSE) {
  open <- which(q > 0 | filled)
  lower[open] <- floor(lower[open])
  upper[open] <- ceiling(upper[open])
  list(lower = lower, upper = upper)
}


# ---- Internal: legacy all-continuous decoding ---------------------------------

decode_continuous_legacy <- function(latent_runs, object, rs_val,
                                    return_se, n_imp,
                                    effective_baseline = object$baseline) {
  if (n_imp == 1L) {
    pred_scaled <- latent_runs[[1]]
  } else {
    pred_scaled <- Reduce("+", latent_runs) / n_imp
  }

  rownames(pred_scaled) <- object$species_names
  colnames(pred_scaled) <- object$trait_names

  sds    <- object$norm$sds
  means  <- object$norm$means
  is_log <- isTRUE(object$norm$log_transform)

  # Back-transform predictions
  imputed <- sweep(pred_scaled, 2, sds, "*")
  imputed <- sweep(imputed, 2, means, "+")
  if (is_log) imputed <- exp(imputed)

  se_out <- NULL
  if (return_se) {
    bm_se   <- effective_baseline$se
    se_orig <- sweep(bm_se, 2, sds, "*")
    if (is_log) {
      pred_log <- sweep(pred_scaled, 2, sds, "*")
      pred_log <- sweep(pred_log, 2, means, "+")
      se_orig  <- exp(pred_log) * se_orig  # delta method
    }
    rownames(se_orig) <- object$species_names
    colnames(se_orig) <- object$trait_names
    se_out <- se_orig
  }

  list(imputed = imputed, se = se_out)
}


# ---- Internal: storage type of counts -------------------------------------------
#
# Counts are stored as integers. If one of them is above R's integer range,
# they stay whole numbers of type double.

.count_storage <- function(x) {
  if (any(is.infinite(x))) {
    warning("A predicted count is too large for R to store. It is returned as NA.",
            call. = FALSE)
    x[is.infinite(x)] <- NA
  }
  fits <- is.na(x) | (abs(x) <= .Machine$integer.max & x == trunc(x))
  if (all(fits)) as.integer(x) else as.numeric(x)
}


# ---- Internal: decode latent matrix to original-scale data.frame ---------------

# Fills of a log-transformed trait. One too small for a double comes out as 0, which
# could be read as an absence.
.exp_fill <- function(v, name) {
  out <- exp(v)
  if (any(out == 0 & is.finite(v), na.rm = TRUE)) {
    warning("A prediction of '", name, "' is above 0 but too small for the computer's numbers ",
            "(below 5e-324), so it is given as 0. Use a smaller unit for this trait.", call. = FALSE)
  }
  out
}

# The trait map with the largest measured value of each capped trait taken from
# the cells that are not hidden.
.visible_max <- function(trait_map, X, hidden) {
  X[hidden] <- NA
  lapply(trait_map, function(tm) {
    if (is.null(tm$obs_max) || !is.finite(tm$obs_max)) return(tm)
    z <- X[, tm$latent_cols[length(tm$latent_cols)]] * tm$sd + tm$mean
    top <- if (all(is.na(z))) NA_real_ else max(z, na.rm = TRUE)
    # (never above the maximum of all cells, which rounding could do)
    tm$obs_max <- min(tm$obs_max, if (tm$type == "continuous") exp(top) else round(expm1(top)))
    tm
  })
}

decode_from_latent <- function(latent_mat, trait_map, species_names,
                                clamp_outliers = FALSE, clamp_factor = 5) {
  # Phase G (2026-05-01): optional value clamp on log-transformed
  # continuous, count, and zi_count magnitude after the expm1 / exp
  # back-transform.  When clamp_outliers = TRUE and tm$obs_max is
  # available (set at preprocess time), predictions are capped at
  # obs_max * clamp_factor.  Helps with the AVONET Mass tail-extrapolation
  # mode (see useful/MEMO_2026-05-01_avonet_mass_diag.md): a +3-4 SD
  # latent overshoot becomes a 50x-100x value error after expm1.  Default
  # FALSE preserves v0.9.1 behaviour exactly.
  .clamp_high <- function(vals, tm) {
    if (!clamp_outliers) return(vals)
    if (is.null(tm$obs_max) || !is.finite(tm$obs_max)) return(vals)
    upper <- as.numeric(tm$obs_max) * clamp_factor
    pmin(vals, upper)
  }
  n <- nrow(latent_mat)
  # Use make.unique for multi-obs (species_names may have duplicates)
  imputed <- data.frame(row.names = make.unique(species_names, sep = "."))
  probs <- list()
  expected <- list()

  for (tm in trait_map) {
    nm <- tm$name
    lc <- tm$latent_cols

    if (tm$type == "continuous") {
      vals <- latent_mat[, lc] * tm$sd + tm$mean
      if (tm$log_transform) {
        vals <- .exp_fill(vals, nm)
        vals <- .clamp_high(vals, tm)
      }
      imputed[[nm]] <- vals

    } else if (tm$type == "count") {
      vals <- latent_mat[, lc] * tm$sd + tm$mean
      vals <- expm1(vals)
      vals <- pmax(round(vals), 0)
      vals <- floor(.clamp_high(vals, tm))
      imputed[[nm]] <- .count_storage(vals)

    } else if (tm$type == "ordinal") {
      vals <- latent_mat[, lc] * tm$sd + tm$mean
      K <- length(tm$levels)
      int_vals <- as.integer(pmin(pmax(round_class(vals, tm), 0), K - 1L))
      imputed[[nm]] <- factor(tm$levels[int_vals + 1L],
                              levels = tm$levels, ordered = TRUE)

    } else if (tm$type == "binary") {
      prob <- expit(latent_mat[, lc])
      # Name explicitly: the network path returns a latent matrix without
      # dimnames, so the names cannot be left to arrive from `latent_mat`.
      names(prob) <- species_names
      probs[[nm]] <- prob
      pred_class <- ifelse(prob >= 0.5, tm$levels[2], tm$levels[1])
      imputed[[nm]] <- factor(pred_class, levels = tm$levels)

    } else if (tm$type == "categorical") {
      logits <- latent_mat[, lc, drop = FALSE]
      prob_mat <- softmax_rows(logits)
      colnames(prob_mat) <- tm$levels
      rownames(prob_mat) <- species_names
      probs[[nm]] <- prob_mat
      pred_idx <- .top_class(prob_mat, tm$levels)
      imputed[[nm]] <- factor(tm$levels[pred_idx], levels = tm$levels)

    } else if (tm$type == "proportion") {
      # Inverse logit: latent -> logit scale -> (0,1)
      vals_logit <- latent_mat[, lc] * tm$sd + tm$mean
      vals <- stats::plogis(vals_logit)
      if (!is.null(tm$constant)) vals[!is.na(vals)] <- tm$constant
      imputed[[nm]] <- vals

    } else if (tm$type == "zi_count") {
      # P(non-zero) * back-transformed centre of the non-zero counts (not their mean)
      p_nz <- expit(latent_mat[, lc[1]])
      count_hat <- .zi_size(latent_mat[, lc[2]], tm)
      count_hat <- .clamp_high(count_hat, tm)
      ev <- p_nz * count_hat
      imputed[[nm]] <- .count_storage(pmax(round(ev), 0))
      names(p_nz) <- species_names
      probs[[nm]] <- p_nz  # probability of non-zero
      expected[[nm]] <- stats::setNames(ev, species_names)

    } else if (tm$type == "multi_proportion") {
      # K latent CLR columns -> undo z-score -> sum-to-zero projection
      # -> softmax -> proportions on the simplex.
      clr_mat <- latent_mat[, lc, drop = FALSE]
      for (k in seq_len(tm$n_latent)) {
        clr_mat[, k] <- clr_mat[, k] * tm$sd[k] + tm$mean[k]
      }
      clr_mat <- clr_mat - rowMeans(clr_mat)            # enforce sum=0
      prop_mat <- softmax_rows(clr_mat)
      colnames(prop_mat) <- tm$levels
      rownames(prop_mat) <- rownames(imputed)
      probs[[nm]] <- prop_mat
      # Return each component as its own column for convenience; also add the
      # whole matrix under the group name as an attribute-less list entry.
      for (k in seq_along(tm$levels)) {
        imputed[[tm$levels[k]]] <- prop_mat[, k]
      }
    }
  }

  list(imputed = imputed, probabilities = probs, expected_counts = expected)
}


# ---- Internal: one column per draw, also for a single row ------------------------

.draw_matrix <- function(decode_results, value) {
  do.call(cbind, lapply(decode_results, value))
}


# ---- Internal: aggregate stochastic prediction draws ----------------------------

pool_imputations <- function(decode_results, latent_runs, trait_map,
                              pool_method = c("median", "mean", "mode"),
                              matched = FALSE) {
  # `matched`: the draws hold donor values (match_observed = "pmm"), so the
  # pooled value has to be one of them; see nearest_draw() below.
  #
  # `pool_method`:
  #   "median" — per-cell median across M decoded draws for count /
  #     proportion / zi_count magnitude.  Robust to dropout-noisy draws
  #     amplified by non-linear decoders (expm1 / plogis).
  #   "mean"   — per-cell arithmetic mean (pre-v0.9.2 behaviour).  Kept
  #     as opt-in for strict backward compat.
  #   "mode"   — Phase H (2026-05-01): per-cell mode (majority vote)
  #     for ordinal traits.  Closes the AVONET Migration N_IMP=20
  #     regression (-10.9 pp) by avoiding integer-mean-round bias
  #     toward middle classes.  For continuous-family types ("mode"
  #     falls back to "median" since mode does not apply to continuous
  #     decoders).  Binary / categorical / multi_proportion are
  #     unchanged (already probability-averaged + argmax).
  # Continuous / binary / categorical are UNAFFECTED by "median" vs
  # "mean" -- their decoders are linear or probability-averaged, so
  # mean pooling is fine.
  pool_method <- match.arg(pool_method)
  M <- length(decode_results)
  latent_mean <- Reduce("+", latent_runs) / M
  sp_names <- rownames(decode_results[[1]]$imputed)
  imputed <- data.frame(row.names = sp_names)
  probs <- list()
  expected <- list()

  # Helper: per-cell median of a trait's decoded values across M draws.
  # Median pooling across decoded values. Robust to dropout-noisy draws
  # whose decode path (expm1, plogis) amplifies high-tail values --
  # critical for log-transformed continuous, count, zi_count, and
  # proportion traits at large n where a few outlier draws dominate the
  # mean pool. See the FishBase n=10,654 bench for the reproducer.
  decoded_draws <- function(nm) {
    .draw_matrix(decode_results, function(dr) as.numeric(dr$imputed[[nm]]))
  }
  row_median_decoded <- function(nm) {
    apply(decoded_draws(nm), 1L, stats::median, na.rm = TRUE)
  }

  # The draw nearest to the pooled value; the smaller one of two equally near.
  nearest_draw <- function(nm, pooled) {
    mat <- decoded_draws(nm)
    vapply(seq_along(pooled), function(i) {
      v <- sort(mat[i, ])
      if (is.na(pooled[i]) || !length(v)) return(NA_real_)
      d <- abs(v - pooled[i])
      v[which(d <= min(d) * (1 + 1e-8))[1L]]
    }, numeric(1))
  }

  for (tm in trait_map) {
    nm <- tm$name

    if (tm$type == "continuous") {
      if (isTRUE(tm$log_transform)) {
        # Log-transformed continuous: median pool to avoid expm1
        # amplification of dropout-noisy draws.
        vals <- row_median_decoded(nm)
        imputed[[nm]] <- if (matched) nearest_draw(nm, vals) else vals
      } else {
        # Untransformed continuous: mean pool (backward-compat default).
        vals <- rowMeans(decoded_draws(nm))
        imputed[[nm]] <- vals
      }

    } else if (tm$type == "multi_proportion") {
      # Mean of the decoded simplex draws, as for categorical probabilities
      # (any pool_method).  A mean of non-negative rows that each sum to 1 is
      # non-negative and sums to 1.
      prop_mats <- lapply(decode_results, function(dr) dr$probabilities[[nm]])
      avg_prop <- Reduce("+", prop_mats) / M
      colnames(avg_prop) <- tm$levels
      rownames(avg_prop) <- sp_names
      probs[[nm]] <- avg_prop
      for (k in seq_along(tm$levels)) {
        imputed[[tm$levels[k]]] <- avg_prop[, k]
      }

    } else if (tm$type == "count") {
      # Count traits are decoded via expm1() on the log1p+z latent.  A
      # single dropout-noisy large draw can produce a latent ~ +5 SD,
      # which expm1 turns into thousands — mean-pooling with M=20
      # contaminates the whole cell.  Median-pool to stay robust
      # (Issue #40).
      vals <- if (pool_method %in% c("median", "mode")) row_median_decoded(nm) else
        rowMeans(decoded_draws(nm))
      imputed[[nm]] <- .count_storage(
        if (matched) nearest_draw(nm, vals) else pmax(round(vals), 0))

    } else if (tm$type == "ordinal") {
      K <- length(tm$levels)
      if (identical(pool_method, "mode")) {
        # Phase H: per-cell mode (majority vote) across M draws.
        # Preserves the K-class discrete structure better than
        # integer-mean+round when dropout spreads predictions across
        # adjacent classes.  See useful/MEMO_2026-05-01_phase_f_smoke_results.md
        # for the diagnostic that motivated this path.
        int_mat <- .draw_matrix(decode_results, function(dr) {
          as.integer(dr$imputed[[nm]]) - 1L
        })
        int_vals <- apply(int_mat, 1L, function(row) {
          row <- row[!is.na(row)]
          if (length(row) == 0L) return(NA_integer_)
          tab <- tabulate(row + 1L, nbins = K)
          # ties go to the class nearest the trait mean, in any level order
          top <- which(tab == max(tab)) - 1L
          top[which.min(abs(top - (tm$mean %||% ((K - 1) / 2))))]
        })
      } else {
        # Default: per-cell mean of integer class indices, rounded.
        # Backward-compatible with v0.9.1 behaviour.
        int_vals <- rowMeans(.draw_matrix(decode_results, function(dr) {
          as.integer(dr$imputed[[nm]]) - 1L
        }))
        int_vals <- as.integer(pmin(pmax(round_class(int_vals, tm), 0), K - 1L))
      }
      imputed[[nm]] <- factor(tm$levels[int_vals + 1L],
                              levels = tm$levels, ordered = TRUE)

    } else if (tm$type == "binary") {
      avg_prob <- rowMeans(.draw_matrix(decode_results, function(dr) {
        dr$probabilities[[nm]]
      }))
      probs[[nm]] <- avg_prob
      pred_class <- ifelse(avg_prob >= 0.5, tm$levels[2], tm$levels[1])
      imputed[[nm]] <- factor(pred_class, levels = tm$levels)

    } else if (tm$type == "categorical") {
      prob_mats <- lapply(decode_results, function(dr) dr$probabilities[[nm]])
      avg_prob <- Reduce("+", prob_mats) / M
      colnames(avg_prob) <- tm$levels
      probs[[nm]] <- avg_prob
      pred_idx <- .top_class(avg_prob, tm$levels)
      imputed[[nm]] <- factor(tm$levels[pred_idx], levels = tm$levels)

    } else if (tm$type == "proportion") {
      # Proportion traits are decoded via plogis() on the logit+z latent.
      # Extreme dropout draws push decoded values toward 0 or 1; mean
      # pooling contaminates the cell.  Median-pool for robustness
      # (Issue #40).
      vals <- if (pool_method %in% c("median", "mode")) row_median_decoded(nm) else
        rowMeans(decoded_draws(nm))
      imputed[[nm]] <- if (matched) nearest_draw(nm, vals) else vals

    } else if (tm$type == "zi_count") {
      # Magnitude col is expm1-decoded -- same hazard as "count".  Default
      # to median-pool; honour pool_method = "mean" when explicitly opted
      # in (pre-v0.9.2 byte-compat).  P(non-zero) is the mean of per-draw
      # decoder probabilities (always probability-pool, independent of
      # pool_method).
      vals <- if (pool_method %in% c("median", "mode")) row_median_decoded(nm) else
        rowMeans(decoded_draws(nm))
      imputed[[nm]] <- .count_storage(
        if (matched) nearest_draw(nm, vals) else pmax(round(vals), 0))
      avg_pnz <- rowMeans(.draw_matrix(decode_results, function(dr) {
        dr$probabilities[[nm]]
      }))
      probs[[nm]] <- avg_pnz
      expected[[nm]] <- rowMeans(.draw_matrix(decode_results, function(dr) {
        dr$expected_counts[[nm]]
      }))
    }
  }

  list(imputed = imputed, probabilities = probs, latent_mean = latent_mean,
       expected_counts = expected)
}


# ---- Internal: zeros of a zero-inflated count ------------------------------------
#
# P(non-zero) times the size of the count rounds to 1 or more as soon as
# P(non-zero) is above 0.5 / size. A clade in which every measured count is
# zero was then filled with small counts when the other counts were large. The
# filled value is 0 where zero is the more likely outcome, and at least 1
# elsewhere; the product stays in `expected_counts`.

.fill_likely_zeros <- function(decoded, trait_map, matched = FALSE) {
  imputed <- decoded$imputed
  for (tm in trait_map) {
    if (identical(tm$type, "zi_count") && !isTRUE(tm$rule_013)) {
      p <- decoded$probabilities[[tm$name]]
      imputed[[tm$name]][which(p < 0.5)] <- 0L
      # (a donor of match_observed = "pmm" stays a measured value)
      if (!matched) imputed[[tm$name]][which(p >= 0.5 & imputed[[tm$name]] == 0)] <- 1L
    }
  }
  imputed
}

# The trait map of a fit. A fit made by 0.13.0 or earlier (it has no `interval_requested`) keeps the
# rule of that time for a zero-heavy count: the rounded product of P(not zero) and the size.
.fit_trait_map <- function(fit) {
  if (is.null(fit$interval_requested)) for (k in seq_along(fit$trait_map)) {
    if (identical(fit$trait_map[[k]]$type, "zi_count")) fit$trait_map[[k]]$rule_013 <- TRUE
  }
  fit$trait_map
}


# ---- Internal: multiple-draw SE computation -------------------------------------

compute_mc_se <- function(decode_results, trait_map, draw_se,
                          latent_mean, species_names) {
  # `draw_se` is the latent SD of the draws (.draw_latent_se), so numeric
  # traits are back-transformed exactly as for a single run.
  M <- length(decode_results)
  n <- nrow(decode_results[[1]]$imputed)
  n_traits <- length(trait_map)

  se_mat <- matrix(NA_real_, nrow = n, ncol = n_traits)
  colnames(se_mat) <- vapply(trait_map, "[[", character(1), "name")
  rownames(se_mat) <- species_names

  numeric_map <- Filter(function(tm) {
    tm$type %in% c("continuous", "count", "ordinal", "proportion")
  }, trait_map)
  one <- compute_single_se(latent_mean, list(), numeric_map, draw_se,
                           species_names)
  se_mat[, colnames(one)] <- one

  for (tm in trait_map) {
    nm <- tm$name

    if (tm$type == "binary") {
      # Uncertainty = min(p, 1-p) of the mean probability across MC runs.
      # Between-imputation SD of probabilities is also available but
      # min(p, 1-p) is more interpretable (probability of being wrong).
      prob_vals <- .draw_matrix(decode_results, function(dr) dr$probabilities[[nm]])
      avg_prob  <- rowMeans(prob_vals)
      se_mat[, nm] <- pmin(avg_prob, 1 - avg_prob)

    } else if (tm$type == "categorical") {
      # Uncertainty = 1 - max class probability of the mean prob across runs.
      prob_mats <- lapply(decode_results, function(dr) dr$probabilities[[nm]])
      avg_prob  <- Reduce("+", prob_mats) / M
      se_mat[, nm] <- 1 - apply(avg_prob, 1, max)

    } else if (tm$type == "zi_count") {
      # Between-imputation SD of expected values (before rounding)
      vals <- .draw_matrix(decode_results, function(dr) dr$expected_counts[[nm]])
      se_mat[, nm] <- apply(vals, 1, .column_sd)
    }
  }
  se_mat
}


# ---- Internal: single-run SE computation ----------------------------------------

compute_single_se <- function(latent_mat, probs, trait_map, baseline_se,
                              species_names) {
  # Propagate baseline (BM) SE to original scale.
  # The baseline SE captures phylogenetic imputation uncertainty.
  # This uncertainty is always present, regardless of GNN correction magnitude.
  n <- nrow(latent_mat)
  n_traits <- length(trait_map)

  se_mat <- matrix(NA_real_, nrow = n, ncol = n_traits)
  colnames(se_mat) <- vapply(trait_map, "[[", character(1), "name")
  rownames(se_mat) <- species_names

  for (tm in trait_map) {
    nm <- tm$name
    lc <- tm$latent_cols

    if (tm$type == "continuous") {
      # Baseline SE in latent (z-score) scale -> original scale
      se_latent <- baseline_se[, lc]
      se_orig <- se_latent * tm$sd
      if (isTRUE(tm$log_transform)) {
        pred_log <- latent_mat[, lc] * tm$sd + tm$mean
        se_orig <- exp(pred_log) * se_orig  # delta method
      }
      se_mat[, nm] <- se_orig

    } else if (tm$type == "count") {
      se_latent <- baseline_se[, lc]
      se_log1p <- se_latent * tm$sd
      pred_log1p <- latent_mat[, lc] * tm$sd + tm$mean
      se_mat[, nm] <- exp(pred_log1p) * se_log1p  # delta method

    } else if (tm$type == "ordinal") {
      se_latent <- baseline_se[, lc]
      se_mat[, nm] <- se_latent * tm$sd

    } else if (tm$type == "binary") {
      # Uncertainty = probability of the non-modal (less likely) class.
      # Ranges 0 (certain) to 0.5 (maximally uncertain).
      # sqrt(p*(1-p)) is the Bernoulli SD of a *single draw*, not the SE of
      # the estimated probability, so we report min(p, 1-p) instead.
      prob <- probs[[nm]]
      se_mat[, nm] <- pmin(prob, 1 - prob)

    } else if (tm$type == "categorical") {
      # Uncertainty = 1 - max class probability (margin from certainty).
      # Ranges 0 (certain) to (K-1)/K (maximally uncertain).
      # Entropy would also work but has different units; 1-max(p) is
      # interpretable as the probability of being wrong.
      prob_mat <- probs[[nm]]
      se_mat[, nm] <- 1 - apply(prob_mat, 1, max)

    } else if (tm$type == "proportion") {
      # Baseline SE on logit scale -> (0,1) via delta method
      se_latent <- baseline_se[, lc]
      se_logit <- se_latent * tm$sd
      pred_logit <- latent_mat[, lc] * tm$sd + tm$mean
      pred_p <- stats::plogis(pred_logit)
      se_mat[, nm] <- se_logit * pred_p * (1 - pred_p)

    } else if (tm$type == "zi_count") {
      # Approximate SE via Bernoulli SD of the gate * count magnitude
      p_nz <- expit(latent_mat[, lc[1]])
      # Gate uncertainty
      se_gate <- sqrt(p_nz * (1 - p_nz))
      # Magnitude SE from baseline
      se_mag_latent <- baseline_se[, lc[2]]
      pred_log1p <- latent_mat[, lc[2]] * tm$sd + tm$mean
      count_hat <- .zi_size(latent_mat[, lc[2]], tm)
      se_mag_orig <- exp(pred_log1p) * se_mag_latent * tm$sd
      # Combined SE: delta method for product p_nz * count_hat
      se_mat[, nm] <- .hypot(count_hat * se_gate, p_nz * se_mag_orig)
    }
  }
  se_mat
}


# ---- Internal: latent-scale SE for coverage computation --------------------------
#
# Returns an n x p_latent matrix of SE in latent (z-score) scale.
# `latent_se` is the baseline SD for one run and .draw_latent_se() for several.
# For binary/categorical: NA (coverage is not computed for discrete types).

compute_latent_se <- function(latent_runs, trait_map, latent_se,
                              species_names) {
  n <- nrow(latent_runs[[1]])
  p_latent <- ncol(latent_runs[[1]])

  se_lat <- matrix(NA_real_, nrow = n, ncol = p_latent)
  dimnames(se_lat) <- list(species_names, colnames(latent_runs[[1]]))

  for (tm in trait_map) {
    lc <- tm$latent_cols

    if (tm$type %in% c("continuous", "count", "ordinal", "proportion",
                       "multi_proportion")) {
      for (j in lc) se_lat[, j] <- latent_se[, j]
    } else if (tm$type == "zi_count") {
      # Only magnitude column (col 2) gets latent SE
      se_lat[, lc[2]] <- latent_se[, lc[2]]
    }
    # binary/categorical: leave as NA (coverage not applicable)
  }
  se_lat
}


# ---- Internal: latent SD from several draws --------------------------------------
#
# A draw is w * (mu + baseline noise) + network. The spread of the network is
# what is left without the noise. To it comes the full variance of the
# baseline, as for one run: a value pulled from the baseline towards an average
# is not better known than the baseline, so the weight w does not lower it.
# Without a network this is the baseline SD exactly, for any M.

.draw_latent_se <- function(latent_runs, noise_runs, baseline_se, w) {
  run_var <- function(runs) {
    centre <- Reduce("+", runs) / length(runs)
    Reduce("+", lapply(runs, function(x) (x - centre)^2)) / (length(runs) - 1L)
  }
  w <- rep_len(w, ncol(baseline_se))
  v <- pmax(run_var(latent_runs) - sweep(run_var(noise_runs), 2L, w^2, "*"), 0) + baseline_se^2
  sqrt(pmax(v, 0))
}


# ---- Internal: reconstruct latent column names from trait_map --------------------

latent_names_from_map <- function(trait_map) {
  nms <- character(0)
  for (tm in trait_map) {
    if (tm$type %in% c("categorical", "multi_proportion")) {
      nms <- c(nms, paste0(tm$name, "=", tm$levels))
    } else if (tm$type == "zi_count") {
      nms <- c(nms, paste0(tm$name, "_gate"), paste0(tm$name, "_mag"))
    } else {
      nms <- c(nms, tm$name)
    }
  }
  .unique_latent(nms, trait_map)
}


# ---- Print methods ---------------------------------------------------------------

#' @rdname fit_pigauto
#' @param x A fitted pigauto model.
#' @param ... Ignored. Included for compatibility with the base \code{print()}
#'   generic.
#' @section Printing:
#' Prints configuration, losses, gates and signal summaries. A printed signal label does not verify that a mean fallback was enabled. The `...` argument is currently unused.
#' @return The print method returns `x` invisibly.
#' @export
print.pigauto_fit <- function(x, ...) {
  cat("pigauto_fit\n")
  if (isFALSE(x$model_config$gnn)) cat("  GNN     : off (baseline only)\n")
  if (length(x$networks)) cat("  GNN     : average of", length(x$networks), "networks\n")
  cat("  Species :", length(x$species_names), "\n")
  cat("  Traits  :", length(x$trait_names),
      "--", paste(x$trait_names, collapse = ", "), "\n")

  if (!is.null(x$trait_map)) {
    types <- vapply(x$trait_map, "[[", character(1), "type")
    type_tab <- table(types)
    cat("  Types   :",
        paste(names(type_tab), type_tab, sep = "=", collapse = ", "), "\n")
  }

  if (!isFALSE(x$model_config$gnn)) {
    cat("  Architecture: hidden_dim =", x$model_config$hidden_dim,
        "| k_eigen =", x$model_config$k_eigen, "\n")
  }

  if (is.finite(x$val_rmse)) {
    cat("  Best val loss :", round(x$val_rmse, 4), "\n")
  }
  if (!is.na(x$test_rmse)) {
    cat("  Test loss     :", round(x$test_rmse, 4), "\n")
  }
  if (!is.null(x$calibrated_gates)) {
    cat("  Gate calibration:", if (.gates_calibrated(x)) "yes" else "none (no validation cells)", "\n")
  }
  if (!is.null(x$conformal_scores)) {
    cs <- x$conformal_scores[!is.na(x$conformal_scores)]
    cs <- cs[names(cs) %in% .conformal_score_traits(x)]     # only those that the intervals use
    if (length(cs)) cat("  Conformal scores:", length(cs), "traits\n")
  }
  if (!is.null(x$phylo_gate_triggered) &&
      any(!is.na(x$phylo_signal_per_trait))) {
    `%||%` <- function(a, b) if (is.null(a)) b else a
    thr <- x$phylo_signal_threshold %||% 0.2
    method <- x$phylo_signal_method %||% "lambda"
    sig <- x$phylo_signal_per_trait
    gated <- x$phylo_gate_triggered
    cat(sprintf("\nPhylogenetic signal (%s, threshold %.2f):\n", method, thr))
    if (any(gated, na.rm = TRUE)) {
      gated_names <- names(gated)[gated & !is.na(gated)]
      greek <- if (method == "lambda") "lambda" else "K"
      cat(if (isTRUE(x$safety_floor)) "  gated (BM skipped, using grand mean):"
          else "  gated (using the tree baseline):",
           paste(sprintf("%s (%s=%.2f)", gated_names, greek, sig[gated_names]),
                 collapse = ", "), "\n")
    } else if (any(sig < thr, na.rm = TRUE)) {
      cat("  not used: it needs validation cells (splits).\n")
    } else {
      greek <- if (method == "lambda") "lambda" else "K"
      cat(sprintf("  all %d traits have %s >= %.2f; safety floor is the fallback.\n",
                   sum(!is.na(sig)), greek, thr))
    }
  }
  invisible(x)
}


#' @rdname predict.pigauto_fit
#' @param x A pigauto prediction object.
#' @section Printing:
#' Prints dimensions, trait types, draw count and available probability/bounds components. Component presence does not establish interval coverage. The `...` argument is currently unused.
#' @return The print method returns `x` invisibly.
#' @export
print.pigauto_pred <- function(x, ...) {
  cat("pigauto_pred\n")
  cat("  Species :", length(x$species_names), "\n")
  cat("  Traits  :", length(x$trait_names), "\n")
  cat("  Imputations:", x$n_imputations, "\n")

  if (!is.null(x$trait_map)) {
    types <- vapply(x$trait_map, "[[", character(1), "type")
    type_tab <- table(types)
    cat("  Types   :",
        paste(names(type_tab), type_tab, sep = "=", collapse = ", "), "\n")
  }

  if (!is.null(x$probabilities) && length(x$probabilities) > 0) {
    cat("  Probability traits:",
        paste(names(x$probabilities), collapse = ", "), "\n")
  }
  if (!is.null(x$interval_lower %||% x$conformal_lower)) {
    se_traits <- names(x$interval_method)[x$interval_method %in% c("se", "mixed")]
    if (length(se_traits) > 0L) {
      cat("  95% intervals from value +/- 1.96 SE (log scale for logged traits):",
          paste(se_traits, collapse = ", "), "\n")
    }
    if (length(se_traits) == 0L || any(x$interval_method %in% c("conformal", "conformal_se", "mixed"))) {
      cat("  Conformal 95% intervals: yes\n")
    }
  }
  invisible(x)
}

.pigauto_assert_predictable_state <- function(object) {
  state <- object$model_state
  if (is.null(state) || !length(state)) return(invisible(NULL))
  item <- state[[1L]]
  rds_msg <- paste(
    "This pigauto_fit cannot be used after saveRDS()/readRDS().",
    "Use save_pigauto() and load_pigauto() instead."
  )
  if (is.raw(item)) {
    stop("This pigauto_fit still has a serialised model_state. ",
         "Load it with load_pigauto() after save_pigauto().",
         call. = FALSE)
  }
  if (!inherits(item, "torch_tensor")) {
    stop(rds_msg, call. = FALSE)
  }
  ok <- tryCatch({
    item$device
    TRUE
  }, error = function(e) FALSE)
  if (!ok) stop(rds_msg, call. = FALSE)
  invisible(NULL)
}


# ---- Internal: per-cell Mondrian conformal half-width (latent scale) ------
#' Per-cell Mondrian conformal half-widths (internal)
#'
#' Extracted from `predict.pigauto_fit()`'s conformal-interval loop (B2,
#' 2026-08-16) so [multi_impute()]'s conformal draws can reuse the identical
#' per-row near/far stratum logic instead of the single global conformal
#' score. `predict.pigauto_fit()` calls this and its numeric output is
#' unchanged by the refactor.
#'
#' Only trait types scored by `compute_conformal_scores()` (continuous,
#' count, ordinal, proportion, zi_count magnitude) get a populated column;
#' other columns, and any trait with no conformal score at all, are left
#' `NA`. When `object$conformal_method` is not `"mondrian"`, or the fit
#' does not carry the pieces Mondrian needs (`conformal_mondrian`,
#' `X_scaled`, and a non-NULL `D_sq`), every populated column is just the
#' constant global score repeated `n` times -- i.e. this degrades to the
#' "split" / "bootstrap" behaviour exactly.
#'
#' @param object a `pigauto_fit`.
#' @param D_sq `n_species x n_species` squared cophenetic distance matrix
#'   (`object$graph$D_sq`), or `NULL`.
#' @param trait_map trait map (list of descriptors) for the predicted data.
#' @param n number of prediction rows. Mondrian is single-obs-only, so this
#'   is `n_species`.
#' @return `NULL` if `object$conformal_scores` is `NULL`; otherwise a list
#'   with `scores` (`n x n_traits` matrix, latent scale, `NA` columns for
#'   traits with no conformal score; column names are trait names) and
#'   `score_cols` (named integer vector, trait name -> the latent column
#'   each trait's score was computed on; zi_count uses the magnitude
#'   column, not the gate).
#' @keywords internal
#' @noRd
mondrian_cell_scores <- function(object, D_sq, trait_map, n) {
  cs <- object$conformal_scores
  if (is.null(cs)) return(NULL)

  trait_names <- vapply(trait_map, "[[", character(1), "name")
  n_traits <- length(trait_names)
  scores <- matrix(NA_real_, nrow = n, ncol = n_traits,
                    dimnames = list(NULL, trait_names))
  score_cols <- stats::setNames(integer(n_traits), trait_names)

  use_mondrian <- identical(object$conformal_method, "mondrian") &&
    !is.null(object$conformal_mondrian) &&
    !is.null(D_sq) && !is.null(object$X_scaled)

  obs_mask_train <- NULL
  if (use_mondrian) {
    obs_mask_train <- !is.na(object$X_scaled)
    hold <- c(object$splits$val_idx, object$splits$test_idx)
    if (length(hold)) obs_mask_train[hold] <- FALSE
  }

  for (tm in trait_map) {
    nm <- tm$name
    lc <- tm$latent_cols
    if (!(tm$type %in%
          c("continuous", "count", "ordinal", "proportion", "zi_count"))) next
    if (is.na(cs[nm])) next

    # zi_count is scored on the magnitude (log1p-z) column, not the
    # Bernoulli gate -- must match fit_helpers.R's compute_conformal_scores()
    # `score_col`.
    score_col <- if (identical(tm$type, "zi_count")) lc[2L] else lc[1L]
    score_cols[nm] <- score_col

    q_vec <- rep(cs[nm], n)
    if (use_mondrian) {
      mo <- object$conformal_mondrian[[nm]]
      if (!is.null(mo) && !isTRUE(mo$fallback)) {
        obs_idx <- which(obs_mask_train[, score_col])
        if (length(obs_idx) > 0L) {
          locality <- mondrian_locality(D_sq, obs_idx, seq_len(n), k = 5L)
          loc_ok <- is.finite(locality)
          far  <- loc_ok & (locality > mo$threshold)
          near <- loc_ok & !far
          q_vec[far]  <- mo$far_score
          q_vec[near] <- mo$near_score
        }
      }
    }
    scores[, nm] <- q_vec
  }

  list(scores = scores, score_cols = score_cols)
}
