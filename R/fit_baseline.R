#' Fit the phylogenetic baseline
#'
#' Dispatches to pigauto's phylogenetic baseline machinery and returns imputed
#' latent-scale means and standard errors for every species.
#'
#' @param threads The most threads the call asks for, or `NULL` (default).
#'   See [impute()] for what it limits and how the default is chosen.
#' @details
#' When \code{splits} is supplied the val and test cells are masked to
#' \code{NA} before fitting, so the baseline is evaluated under the same
#' conditions as \code{\link{fit_pigauto}}.
#'
#' By default (\code{trait_model = "auto"}) one joint model of all traits gives the
#' baseline; see the section "One joint model for all traits".
#'
#' The rest of this help, where it speaks of routes, solvers and per-column fits,
#' is about the older model, which is deprecated, and about the traits that the
#' joint model cannot take. There, continuous-family columns use Brownian-motion conditional MVN baselines on
#' the phylogenetic correlation matrix, either independently or through the
#' joint MVN path when the data meet its route requirements. The default
#' in-house joint solver does not require Rphylopars; that package is an
#' optional alternative solver. Binary,
#' ordinal, categorical, and zero-inflated gate columns use the appropriate
#' label-propagation or threshold/liability baseline candidates, with
#' per-column fallbacks when a joint path is not available.
#'
#' \strong{Covariates and baseline routes}: the joint model for all traits, the default, uses
#' \code{data$covariates} for all its traits (see \code{\link{impute}}). The rest of this paragraph is about
#' the older model (\code{trait_model = "older"}). There, \code{data$covariates} are
#' used by the per-column BM path (a separate Brownian-motion fit for each
#' eligible numeric trait). Joint MVN paths fit eligible numeric traits
#' together; threshold-joint paths add discrete liabilities to a joint fit.
#' Joint MVN and threshold-joint fits both omit the covariate design and emit
#' a warning. One-versus-rest categorical fits omit covariates but do not
#' trigger the separate baseline warning themselves. In a mixed fit, another
#' selected joint route can still trigger it. Each category gets its own
#' class-versus-rest fit.
#' In a mixed fit, per-column numeric BM fallbacks can still use covariates
#' for the columns they handle. The warning applies to the selected joint
#' baseline only. GNN covariate use is separate and occurs only when a GNN
#' correction is enabled in \code{fit_pigauto()}. These inputs do not
#' guarantee improved predictions.
#'
#' \strong{Per-type lambda dispatch}: \code{lambda_mode} controls the
#' continuous-family columns (continuous, count, proportion, and zi_count
#' magnitude). Under \code{"estimate"}, the selected joint or per-column
#' numeric route estimates each eligible column's lambda; \code{"cv"} and
#' \code{"bayes"} use the per-column route and are unsupported by the
#' covariate-aware per-column fallback, which uses lambda 1 and warns
#' when no explicit \code{lambda_fixed} was supplied.
#' Ordinal, binary, and zi_count gate liabilities are handled by the
#' discrete-liability rules instead of this numeric-column setting.
#' \code{discrete_lambda} controls their route-specific behavior: estimated
#' values may be used in threshold-joint fits, while exact joint predictions
#' share the fit's \code{lambda_block}. Label-propagation and categorical
#' one-vs-rest routes have additional reporting limits. Covariance estimates
#' alone do not imply that returned predictions used cross-trait conditioning;
#' see \code{predict_method} below.
#'
#' @param data object of class \code{"pigauto_data"}.
#' @param tree object of class \code{"phylo"}.
#' @param splits list (output of \code{\link{make_missing_splits}}) or
#'   \code{NULL}. Its cells are hidden before the fit.
#' @param model character. Evolutionary model: \code{"BM"} (default) or
#'   \code{"OU"}. Only Brownian motion is implemented. \code{"OU"} is
#'   accepted, but the baseline is still fitted with BM and a message says
#'   so. Any other value is an error.
#' @param graph optional list returned by \code{\link{build_phylo_graph}}.
#'   When supplied, \code{graph$D} (cophenetic distances) is reused for
#'   label propagation and \code{graph$R_phy} (phylogenetic correlation
#'   matrix) for fits with covariates. When \code{NULL} (default), each is
#'   computed here when a trait needs it. All other fits work along the tree
#'   and read neither.
#' @param multi_obs_aggregation character. How to aggregate multiple
#'   observations per species before a joint baseline of binary,
#'   categorical and zero-inflated traits. The joint model for all traits,
#'   the default, uses every row and not these shares. They are used by the
#'   older model and for traits that the joint model cannot take.
#'   With \code{"hard"} (default), the
#'   share of each class among the rows of a species is used to predict
#'   other species. For the species' own missing rows, that share is pulled
#'   towards the overall share, by an amount learned from how often rows of
#'   one species agree. If no species has two measured rows, this cannot be
#'   learned and a middle value is used. \code{"soft"} also uses the shares, but keeps the
#'   probabilities between about 0.21 and 0.79. The name \code{"hard"} comes
#'   from versions before 0.13.0, which used only the most frequent class.
#'   With several rows per species, \code{"soft"} selects the older model,
#'   which is deprecated (see \code{trait_model}).
#' @param lambda_mode character. Pagel-lambda mode for the CONTINUOUS-FAMILY
#'   baseline (continuous, count, proportion, zi_count magnitude columns;
#'   NOT ordinal, which the threshold-joint path treats as a liability
#'   column via \code{estep_liability_ordinal()} -- see \dQuote{Per-type
#'   lambda dispatch} in Details). \code{"estimate"} (default) fits
#'   each continuous-family column's own Pagel's lambda via profile REML;
#'   when the joint MVN or threshold-joint baseline fires, this now runs
#'   INSIDE that joint fit (\code{R/joint_mvn_solver.R}'s per-column
#'   \code{lambda_cols}) rather than being discarded in favour of a
#'   separate per-column re-fit. Estimates cannot go above 0.999.
#'   \code{"fixed_1"} preserves the classic
#'   Brownian correlation matrix (lambda = 1 everywhere). \code{"cv"} and
#'   \code{"bayes"} have no joint analogue and force the per-column BM path
#'   for continuous-family columns (as before); binary/ordinal/categorical/
#'   zi_gate columns are unaffected by \code{lambda_mode} in every case;
#'   their lambda is governed by \code{discrete_lambda} (below), and is 1
#'   when \code{discrete_lambda = "fixed_1"}.
#'   \strong{Covariate caveat}: when \code{data$covariates} is supplied,
#'   the per-column path switches to \code{bm_impute_col_with_cov()},
#'   which accepts a numeric lambda or \code{"estimate"} but not
#'   \code{"cv"} / \code{"bayes"}. When \code{lambda_fixed = NULL},
#'   requesting either unsupported mode issues a warning and fits these
#'   columns at lambda = 1. An explicit \code{lambda_fixed} takes precedence.
#'   A value other than the default selects the older model, which is
#'   deprecated (see \code{trait_model}).
#' @param lambda_fixed optional named numeric vector (names = latent column
#'   names, i.e. \code{colnames(data$X_scaled)}) giving a FIXED lambda per
#'   column, overriding \code{lambda_mode} and \code{discrete_lambda} for
#'   those columns. In \code{"per_column"} fits of an ordinal trait both
#'   candidates, the joint model and per-column BM, use it. The class columns of a categorical trait are not affected;
#'   they follow \code{discrete_lambda}. A name that matches no latent column
#'   is an error. To replay a previous fit's per-trait lambda without
#'   re-estimating it, supply that fit's \code{$lambda_per_trait}. Numeric columns not present in
#'   \code{lambda_fixed} get lambda = 1; binary and ordinal columns not
#'   present follow \code{discrete_lambda}. \code{NULL}
#'   (default) means every continuous-family column follows
#'   \code{lambda_mode} normally.
#'   Any value selects the older model, which is deprecated (see
#'   \code{trait_model}).
#' @param discrete_lambda character, \code{"estimate"} (default) or
#'   \code{"fixed_1"}. With \code{"estimate"}, the binary, ordinal and
#'   zero-inflated-count gate liability columns of the threshold-joint
#'   baseline, and the one-vs-rest column of each categorical class, get
#'   their own Pagel's lambda, so a weak-signal discrete trait shrinks toward
#'   its prevalence instead of copying close relatives. \code{"fixed_1"}
#'   restores the previous behaviour (binary and ordinal at lambda = 1, or at
#'   the shared joint lambda on the "exact" route; categorical at 1).
#'   In the reported simulated Brownian-motion and OU comparison (n = 100
#'   to 1000, 30 percent missing; see the
#'   \href{https://itchyshin.github.io/pigauto/news/index.html}{changelog}),
#'   estimating
#'   discrete lambda alone added about 0.01 to 0.04 discrete accuracy at Pagel's
#'   lambda of 0.3 or below; together with \code{safety_floor = FALSE} and
#'   \code{phylo_signal_gate = FALSE} (also the defaults) the gain was 0.04
#'   to 0.12, and binary and categorical accuracy matched or beat BACE's.
#'   Costs: with lambda near 1 and n >= 1000, accuracy -0.002 to -0.005 and
#'   Brier score +0.010 to +0.016; on AVONET300's categorical traits, Brier
#'   +0.014 to +0.020 with accuracy unchanged or better. Ordinal accuracy
#'   still trails BACE's at lambda = 0.3. The categorical one-vs-rest lambdas
#'   are not reported in \code{$lambda_per_trait}.
#'   Recorded in the returned list and in a fit's \code{model_config};
#'   binary and ordinal lambdas are replayed by \code{lambda_fixed}.
#'   With a yes/no, class (ordered or not) or zero-inflated count trait, \code{"fixed_1"} selects
#'   the older model, which is deprecated (see \code{trait_model}).
#' @param em_iterations integer. Maximum passes through each liability-prior
#'   refinement loop for binary, ordinal, and one-vs-rest categorical
#'   baselines. Default \code{0L} disables iterative refinement and uses a
#'   single-pass baseline. \code{1L} also permits only the initial pass;
#'   \code{2L} permits at most one feedback pass. The classes do not say how
#'   large the liability variance is, so every pass keeps it at 1. Later
#'   passes therefore repeat the first one, except for binary and ordinal
#'   traits with \code{em_offdiag = TRUE}. A categorical pass may require
#'   K one-vs-rest fits; \code{predict_method = "auto"} may fit two route
#'   candidates. Continuous-only joint MVN fits are unaffected.
#'   A value other than the default selects the older model, which is
#'   deprecated (see \code{trait_model}).
#' @param em_tol numeric. Relative-Frobenius convergence tolerance for
#'   liability-prior refinement (default \code{1e-3}). The binary/ordinal
#'   threshold-joint loop compares the variance diagonal by default, or the
#'   full covariance matrix when \code{em_offdiag = TRUE}. Categorical
#'   one-vs-rest refinement compares the vector of class variances.
#' @param em_offdiag logical. When \code{TRUE} and
#'   \code{em_iterations >= 2L}, binary/ordinal liability priors use
#'   conditional-MVN means and SDs based on the other traits and the full
#'   covariance matrix from the preceding pass. If that matrix becomes
#'   singular (some traits are copies of others), a warning is given and the last good pass is used. In 60
#'   simulated data sets this option did not improve ordinal classes and
#'   made binary probabilities worse (Brier score higher by about 0.03).
#'   It does not change categorical one-vs-rest refinement.
#' @param joint_solver character. Solver for the joint MVN,
#'   threshold-joint, and categorical one-vs-rest baselines.
#'   \code{"inhouse"} (default) uses pigauto's joint solver.
#'   \code{"rphylopars"} delegates to \code{Rphylopars::phylopars()},
#'   using its lambda model under \code{lambda_mode = "estimate"}, with
#'   automatic fallback to \code{"inhouse"} on failure or implausible
#'   output. This does not affect routes outside these joint fits.
#'   \code{"cv"}/\code{"bayes"} lambda modes instead use per-column
#'   numeric fits. See \code{\link{fit_baseline}} for dispatch and fallbacks.
#'   A value other than the default selects the older model, which is
#'   deprecated (see \code{trait_model}).
#' @param predict_method character. A setting of the older model: in the joint
#'   model \code{"auto"} and \code{"exact"} mean the same, and \code{"per_column"}
#'   selects the older model. Prediction route for the in-house joint
#'   solver. \code{"auto"} (default) fits the baseline once with
#'   the \code{"exact"} route and once with the \code{"per_column"} route,
#'   then for each TRAIT (each \code{trait_map} entry; a categorical
#'   trait's K latent columns and a zi_count trait's gate + magnitude
#'   columns are chosen together) picks whichever route has the lower loss
#'   on that trait's cells: mean squared error on the z-scored latent
#'   scale for continuous/count/proportion/ordinal/zi_count magnitude,
#'   mean log-loss of \code{plogis(mu)} against the observed 0/1 truth for
#'   binary/zi_count gate, and mean multinomial log-loss for categorical.
#'   \strong{Which cells the choice sees}: a trait's held-out validation
#'   rows (species in multi-observation data) are split into two halves
#'   (seeded via \code{seed}, or the ambient RNG state when
#'   \code{seed = NULL}) when the trait has at least 38 of them and the two
#'   candidate fits predict it differently. The route choice sees only half
#'   A for this outer exact-versus-per-column choice; half B is reserved
#'   for gate calibration and conformal scoring. This separation applies
#'   only to that outer choice. For ordinal traits, each candidate fit's
#'   inner threshold-joint-versus-BM selector has already used the full
#'   validation split, including half B. Below 38 rows each half would keep
#'   fewer than the 19 cells needed for a 95 percent split-conformal interval,
#'   so the same rows both choose the route
#'   and calibrate; when both fits agree, no choice is made and all rows
#'   calibrate. With fewer than 5 validation cells, or on a genuine tie, a
#'   trait requests \code{"exact"}. With \code{splits = NULL}, no
#'   validation comparison is possible, so every trait requests exact
#'   prediction; unsupported or unusable exact fits may still fall back
#'   to per-column prediction. The chosen route per trait is returned as
#'   \code{$predict_method_by_trait}. \code{"exact"} uses the full
#'   cross-trait conditional
#'   mean and variance of \code{vec(L) ~ MVN(0, Sigma \%x\% R(lambda_block))}
#'   in the sparse precision form (Hadfield & Nakagawa, 2010), with each
#'   column centred at its own GLS phylogenetic mean at \code{lambda_block}
#'   before the solve so the mean and covariance models use the same
#'   phylogenetic correlation. Discrete liability columns
#'   (binary, zi gate, ordinal-via-OVR synthetic columns) share
#'   \code{lambda_block} under \code{"exact"} rather than staying fixed at
#'   lambda = 1, so the whole joint fit uses one internally-consistent
#'   \code{R(lambda_block)}. Falls back to \code{"per_column"} above
#'   roughly 20000 unknown cells (roughly 4000 species at 5 traits), on a
#'   singular/unusable Sigma, or when fewer than 2 joint columns or no
#'   Henderson sparse precision are available; the fallback prints a
#'   one-time \code{message()} (not a warning) per R session when
#'   \code{predict_method} was left at its default, or a \code{warning()}
#'   every time when \code{"exact"} was requested explicitly.
#'   \code{"per_column"} retains the original per-column conditional
#'   prediction route (each column's own posterior, no cross-trait
#'   borrowing in the prediction step; \code{se} is that column's own
#'   conditional SE). Neither option changes covariance estimation or the
#'   \code{"rphylopars"} solver.
#'   \code{"per_column"} selects the older model, which is deprecated
#'   (see \code{trait_model}).
#' @param joint_refine_iter integer, default \code{0L}. Maximum passes of
#'   optional cross-trait refinement of joint-baseline cell imputations
#'   using the estimated covariance matrix. \code{0L} disables this
#'   refinement. The covariance step must shrink each iteration; otherwise
#'   the last accepted iterate is restored.
#'   This has no effect on traits predicted by the \code{"exact"} route,
#'   which returns the analytic conditional directly. Under
#'   \code{predict_method = "auto"}, it can therefore affect only traits
#'   routed to \code{"per_column"}. Evaluate this opt-in setting on held-out
#'   cells from the intended data.
#'   A value other than the default selects the older model, which is
#'   deprecated (see \code{trait_model}).
#' @param predict_route optional named character vector (names = trait
#'   names, i.e. \code{vapply(data$trait_map, function(tm) tm$name,
#'   character(1))}; values \code{"exact"} or \code{"per_column"}). Forces
#'   the prediction route for each named trait, bypassing the
#'   \code{"auto"} validation-loss comparison entirely (and overriding
#'   \code{predict_method}, if a value other than \code{"auto"} was also
#'   supplied). Traits not named default to \code{"exact"}. A name that
#'   matches no trait in \code{data$trait_map} is ignored, with a warning
#'   (once per call). Used internally to replay a validation-split
#'   \code{"auto"} choice onto a production refit that has no validation
#'   cells (e.g. \code{fit_pigauto()}'s \code{baseline_full}, fit with
#'   \code{splits = NULL}) so that refit reuses the SAME per-trait route
#'   rather than re-deciding with zero validation evidence. \code{NULL}
#'   (default) disables forcing; \code{predict_method} governs normally.
#'   A \code{"per_column"} entry selects the older model, which is deprecated
#'   (see \code{trait_model}).
#' @param seed optional integer. Seeds the deterministic half-A (route
#'   choice) / half-B (reserved for \code{fit_pigauto()}/\code{impute()}'s
#'   gate calibration and conformal scoring) split of each trait's
#'   validation cells under \code{predict_method = "auto"} with real
#'   validation cells (see \dQuote{"auto"} above). \code{NULL} (default)
#'   leaves the split to whatever the ambient RNG state is at call time,
#'   matching this package's other optional \code{seed} arguments.
#'   Ignored when \code{predict_method} is \code{"exact"} /
#'   \code{"per_column"}, when \code{predict_route} is supplied, or when
#'   there are no validation cells.
#' @param trait_model character. \code{"joint"} or \code{"auto"} (default): the joint model
#'   for all traits. \code{"older"}: the model of version 0.13.0, to which the
#'   other arguments about routes, lambda and solvers belong.
#'   \strong{Deprecated:} asking for the older model. This choice will be removed in
#'   the next version. pigauto warns once in a session when
#'   \code{trait_model = "older"}, or a setting that selects that model, is asked for.
#'   For new work leave them out. pigauto still uses parts of the older model by itself
#'   for traits that the joint model cannot take, and when the joint model cannot be
#'   fitted.
#' @section One joint model for all traits:
#'   By default one joint model gives the baseline of all traits; see the section of that name
#'   in \code{\link{impute}}. It has no routes and estimates its own tree signals. An
#'   argument that only the older model has (\code{predict_method = "per_column"},
#'   \code{predict_route} with a \code{"per_column"} entry, \code{lambda_mode},
#'   \code{lambda_fixed}, \code{discrete_lambda}, \code{em_iterations},
#'   \code{joint_solver}, \code{joint_refine_iter} or \code{multi_obs_aggregation},
#'   each with a value other than the default) selects the older model, with a
#'   message. So \code{lambda_fixed} cannot replay a fit of the joint model.
#'   The result then has \code{path = "two_part"}, \code{joint_model} and
#'   \code{joint_latent}: the two covariance matrices, the tree signal of each trait,
#'   \code{converged}, and the traits that are not in the model.
#'   A composition of K parts is in the model as K - 1 columns of log-ratios,
#'   named after the group, so the covariance matrices have these columns;
#'   \code{mu}, \code{se} and \code{lambda_per_trait} are given for its K parts.
#'   \code{trait_model = "older"} brings back the older model.
#' @return A list with:
#'   \describe{
#'     \item{mu}{Numeric matrix (n_species x p_latent), baseline means in
#'       latent scale.}
#'     \item{se}{Numeric matrix (n_species x p_latent) with route-specific
#'       uncertainty values. Brownian-motion conditional-MVN routes return
#'       conditional standard deviations; the zero-inflated-count constant
#'       magnitude fallback returns its observed-sample SD. Decoded
#'       threshold, one-vs-rest categorical, and label-propagation routes may
#'       store zero placeholders, which do not indicate certainty. A zero can
#'       also be genuine conditional uncertainty for a numeric observation.
#'       These baseline values are distinct from the type-specific
#'       uncertainties in \code{pred$se}.}
#'     \item{path}{Named character vector, one entry per \code{trait_map}
#'       entry (name = trait/group name), recording which dispatch branch
#'       produced that trait's baseline: \code{"two_part"} (the joint model for all
#'       traits, the default); in the older model and for traits outside the joint
#'       model, \code{"joint_mvn"} (continuous-family
#'       joint MVN), \code{"threshold_joint"} (binary, ordinal, and
#'       continuous-family liability joint), \code{"ovr_categorical"}
#'       (K one-vs-rest categorical fits), \code{"per_column_bm"}
#'       (per-column Brownian-motion conditional MVN, including lambda-aware
#'       fits and an ordinal candidate selected by fit-specific validation
#'       MSE against threshold-joint), \code{"multi_proportion_bm"}
#'       (component-wise BM on CLR columns), \code{"label_propagation"}
#'       (phylogenetic label propagation for eligible discrete columns),
#'       \code{"zi_gate_lp"} (label propagation for a zero-inflated count's
#'       gate column), or \code{"zi_mag_constant"} (global mean/sd fallback
#'       for a zero-inflated count's magnitude column when fewer than 5
#'       non-zero observations exist). For \code{zi_count} traits (2 latent
#'       columns: gate then magnitude), \code{path} reports the GATE column's
#'       dispatch -- the magnitude column can independently land on
#'       \code{"joint_mvn"}, \code{"threshold_joint"}, \code{"per_column_bm"},
#'       or \code{"zi_mag_constant"} and is not separately surfaced here.}
#'     \item{lambda_per_trait}{Named numeric vector with one entry per latent
#'       column, named by \code{colnames(data$X_scaled)}. Entries report
#'       values available for each column; exact joint prediction also uses
#'       the shared \code{lambda_block}; categorical one-vs-rest fit lambdas
#'       are not reported in this vector. For covariate-aware columns where
#'       lambda could not be estimated, the effective fallback is 1 and the
#'       latent column names are recorded in the vector's
#'       \code{lambda_unestimated} attribute.}
#'     \item{lambda_block}{Numeric scalar, the shared lambda used internally
#'       by the joint fit for covariance estimation and cross-trait
#'       conditional calculations; \code{NA} with the joint model for all traits,
#'       and when no joint fit ran.}
#'     \item{lambda_mode}{Character, echoes the resolved \code{lambda_mode}
#'       argument.}
#'     \item{predict_method_used}{Character scalar, \code{"exact"},
#'       \code{"per_column"}, or \code{"auto"}. Under a concrete
#'       \code{predict_method} (\code{"exact"} / \code{"per_column"}),
#'       aggregated across every joint fit that ran: \code{"exact"} only if
#'       every joint fit achieved exact; \code{"per_column"} if any fell
#'       back, if none ran (a pure per-column baseline), or if every joint
#'       fit used \code{joint_solver = "rphylopars"} (no exact/per_column
#'       dichotomy there). Under \code{predict_method = "auto"} (or a
#'       forced \code{predict_route}), always \code{"auto"}; see
#'       \code{$predict_method_by_trait} for the resolved per-trait routes.}
#'     \item{predict_method_by_trait}{Named character vector (names =
#'       trait names), one entry per \code{trait_map} entry, giving the
#'       route (\code{"exact"} or \code{"per_column"}) actually used for
#'       that trait's cells. Under a concrete \code{predict_method}, every
#'       entry equals \code{predict_method_used}. Under \code{"auto"} (or a
#'       forced \code{predict_route}), the per-trait validation choice (see
#'       \code{predict_method}'s \code{"auto"} entry above).}
#'   }
#' @examples
#' \donttest{
#' data(avonet300, tree300, package = "pigauto")
#' tree <- ape::keep.tip(tree300, tree300$tip.label[seq_len(30L)])
#' traits <- avonet300[match(tree$tip.label, avonet300$Species_Key),
#'                      c("Mass", "Wing.Length"), drop = FALSE]
#' rownames(traits) <- tree$tip.label
#' pd     <- preprocess_traits(traits, tree)
#' splits <- make_missing_splits(pd$X_scaled, trait_map = pd$trait_map)
#' bl     <- fit_baseline(pd, tree, splits)
#' }
#' @importFrom stats complete.cases rnorm rbinom
#' @export
fit_baseline <- function(data, tree, splits = NULL, model = "BM",
                         graph = NULL,
                         multi_obs_aggregation = c("hard", "soft"),
                         lambda_mode = c("estimate", "fixed_1", "cv", "bayes"),
                         lambda_fixed = NULL,
                         discrete_lambda = c("estimate", "fixed_1"),
                         em_iterations = 0L,
                         em_tol = 1e-3,
                         em_offdiag = FALSE,
                         joint_solver = c("inhouse", "rphylopars"),
                         predict_method = c("auto", "exact", "per_column"),
                         joint_refine_iter = 0L,
                         predict_route = NULL,
                         seed = NULL,
                         trait_model = c("auto", "joint", "older"), threads = NULL) {
  force(data)
  .local_threads(threads)
  trait_model <- match.arg(trait_model)
  if (identical(trait_model, "older")) .warn_older('trait_model = "older"')
  .hold_model(.pick_model(trait_model))
  # S5c (rose-review.md, required change 4): `predict_method_explicit` used
  # to be a documented-but-"internal use only" argument of this exported
  # signature. It is resolved here, from THIS call's own missing() check,
  # and threaded to the unexported .fit_baseline_dispatch() instead --
  # fit_pigauto()/impute() (the only callers that need to propagate a
  # DIFFERENT caller's missing() verdict) call .fit_baseline_dispatch()
  # directly rather than this exported wrapper.
  predict_method_explicit <- !missing(predict_method)
  if (!is.character(model) || length(model) != 1L || is.na(model) ||
      !model %in% c("BM", "OU")) {
    stop("'model' must be \"BM\" or \"OU\" (OU currently falls back to BM).",
         call. = FALSE)
  }
  .check_splits(splits, cells = if (inherits(data, "pigauto_data")) length(data$X_scaled) else Inf)
  if (inherits(data, "pigauto_data")) for (part in c("val_idx", "test_idx")) {
    .check_whole_traits(splits[[part]], data$X_scaled, data$trait_map,
                        paste0("splits$", part))
  }
  if (inherits(data, "pigauto_data")) data <- .rt_same(data)              # (the model that impute() uses)
  .note_trained(data, splits, .fit_baseline_dispatch(
    data = data, tree = tree, splits = splits, model = model, graph = graph,
    multi_obs_aggregation = multi_obs_aggregation, lambda_mode = lambda_mode,
    lambda_fixed = lambda_fixed, discrete_lambda = discrete_lambda,
    em_iterations = em_iterations, em_tol = em_tol,
    em_offdiag = em_offdiag, joint_solver = joint_solver,
    predict_method = predict_method, joint_refine_iter = joint_refine_iter,
    predict_method_explicit = predict_method_explicit,
    predict_route = predict_route, seed = seed))
}

# Two numbers for each row, from its trait values and from its covariates, to see
# whether two tables have the same rows in the same order. The weights follow the
# names of the columns, so the order of the traits does not matter.
.row_key <- function(X, covariates, latent = colnames(X)) {
  key <- function(m) {
    m[is.na(m)] <- 1234.5
    drop(m %*% sqrt(1 + seq_len(ncol(m))))
  }
  list(traits = unname(key(if (is.null(latent)) X else X[, order(latent), drop = FALSE])),
       covariates = if (is.matrix(covariates) && ncol(covariates)) unname(key(covariates)))
}
.same_rows <- function(a, b) {
  same <- function(u, v) length(u) == length(v) && all(abs(u - v) <= 1e-6 * (1 + abs(u)))
  same(a$traits, b$traits) &&
    (is.null(a$covariates) || is.null(b$covariates) || same(a$covariates, b$covariates))
}

# A baseline with the record of the table that it was fitted to: the measured
# cells, the order that their numbers refer to (also if `mu` is reordered later),
# and names on each of its matrices.
.note_trained <- function(data, splits, baseline) {
  latent <- colnames(data$X_scaled)
  attr(baseline, "trained_cells") <- setdiff(which(!is.na(data$X_scaled)),
                                             c(splits$val_idx, splits$test_idx))
  attr(baseline, "cell_order") <- list(
    species = data$species_names, latent = latent,
    rows = if (isTRUE(data$multi_obs)) .row_key(data$X_scaled, data$covariates))
  for (part in c("se_model", "class_shift", "row_shift", "row_se", "row_se_model", "row_class_shift")) {
    m <- baseline[[part]]
    if (!is.matrix(m) || ncol(m) != length(latent)) next
    if (is.null(colnames(m))) colnames(m) <- latent
    if (!startsWith(part, "row_") && is.null(rownames(m)) && nrow(m) == length(data$species_names)) {
      rownames(m) <- data$species_names
    }
    baseline[[part]] <- m
  }
  # The lambdas as returned, to see later which of them a user changed by hand.
  lam <- baseline$lambda_per_trait
  if (!is.null(attr(lam, "lambda_block")) || !is.null(attr(lam, "lambda_by_route"))) {
    attr(baseline$lambda_per_trait, "as_returned") <- vapply(lam, as.numeric, 0)
  }
  baseline
}

# The lambdas that were changed by hand since fit_baseline() returned them.
.changed_lambdas <- function(lambda_fixed) {
  was <- attr(lambda_fixed, "as_returned")
  if (is.null(was)) return(NULL)
  now <- vapply(lambda_fixed, as.numeric, 0)
  names(now)[!(names(now) %in% names(was)) | !(now == was[names(now)])]
}

# S5b/S5c: "auto" and `predict_route` are dispatcher-level concerns, handled
# entirely by this unexported dispatcher -- .fit_baseline_core() (the
# pre-S5b fit_baseline() body) only ever sees a concrete "exact" /
# "per_column". Takes `predict_method_explicit` directly (unlike the
# exported fit_baseline(), which infers it from its OWN missing() check)
# so fit_pigauto()/impute() can propagate whether THEIR OWN caller
# explicitly requested `predict_method`, without exposing that plumbing on
# the public signature.
#
#' @noRd
.fit_baseline_dispatch <- function(data, tree, splits = NULL, model = "BM",
                         graph = NULL,
                         multi_obs_aggregation = c("hard", "soft"),
                         lambda_mode = c("estimate", "fixed_1", "cv", "bayes"),
                         lambda_fixed = NULL,
                         discrete_lambda = c("estimate", "fixed_1"),
                         em_iterations = 0L,
                         em_tol = 1e-3,
                         em_offdiag = FALSE,
                         joint_solver = c("inhouse", "rphylopars"),
                         predict_method = c("auto", "exact", "per_column"),
                         joint_refine_iter = 0L,
                         predict_method_explicit = NULL,
                         predict_route = NULL,
                         seed = NULL, earlier = NULL, final = TRUE,
                         covariances = NULL, curve_note = TRUE) {
  if (is.null(predict_method_explicit)) {
    predict_method_explicit <- !missing(predict_method)
  }
  predict_method <- match.arg(predict_method)

  # Issue 379, version B (the default): one latent multivariate normal with a
  # tree part and a non-tree part for all trait types. One fit on all
  # measured cells; no choice between routes, so "auto" means the same as
  # "exact" here. A setting that only the older model has selects the older
  # model, with a message.
  # `earlier`: the baseline of the same table with the check cells hidden,
  # when this call makes the fit that fills the table. `final`: does this fit
  # fill the table? Messages about the model come from that fit only.
  # `covariances`: those of an earlier fit, see .fit_baseline_latent().
  # `curve_note`: FALSE when the caller warns about curved relations itself.
  graph <- .with_shared(graph)
  no_rows <- function() .stop_row_spec(data)
  if (!identical(.pigauto_shift_opt("model"), "two_part")) no_rows()
  if (identical(.pigauto_shift_opt("model"), "two_part") &&
      inherits(data, "pigauto_data") && inherits(tree, "phylo")) {
    set <- .older_model_args(
      data = data, lambda_mode = lambda_mode, lambda_fixed = lambda_fixed,
      discrete_lambda = discrete_lambda, em_iterations = em_iterations,
      joint_solver = joint_solver, predict_method = predict_method,
      joint_refine_iter = joint_refine_iter,
      multi_obs_aggregation = multi_obs_aggregation,
      # The routes of the earlier fit are not a request of the user.
      predict_route = if (is.null(earlier)) predict_route)
    if (!length(set)) {
      core_args <- list(
        data = data, tree = tree, splits = splits, model = model, graph = graph,
        multi_obs_aggregation = multi_obs_aggregation, lambda_mode = lambda_mode,
        lambda_fixed = lambda_fixed, discrete_lambda = discrete_lambda,
        em_iterations = em_iterations, em_tol = em_tol,
        em_offdiag = em_offdiag, joint_solver = joint_solver,
        predict_method = "per_column", joint_refine_iter = joint_refine_iter,
        predict_method_explicit = FALSE)
      out <- .fit_baseline_two_part(data, tree, splits, core_args,
                                    auto = identical(predict_method, "auto") &&
                                      is.null(earlier),
                                    fits = if (!is.null(earlier)) 0L else if (final) 1L else 2L,
                                    covariances = covariances)
      if (final) .warn_two_part(out, earlier, data, tree, curve_note)
      if (!is.null(out)) return(out)
    }
    no_rows()
    old_opt <- options(pigauto.joint_model = "shared")
    on.exit(options(old_opt), add = TRUE)
    # Routes chosen by the joint model say nothing about the older one.
    if (identical(earlier$joint_model, "two_part")) predict_route <- NULL
    out <- .fit_baseline_dispatch(
      data = data, tree = tree, splits = splits, model = model, graph = graph,
      multi_obs_aggregation = multi_obs_aggregation, lambda_mode = lambda_mode,
      lambda_fixed = lambda_fixed, discrete_lambda = discrete_lambda,
      em_iterations = em_iterations, em_tol = em_tol,
      em_offdiag = em_offdiag, joint_solver = joint_solver,
      predict_method = predict_method, joint_refine_iter = joint_refine_iter,
      predict_method_explicit = predict_method_explicit,
      predict_route = predict_route, seed = seed)
    if (length(set)) {
      if (final) .say_older_model(set)
    } else {
      out$joint_model <- "fallback"
    }
    return(out)
  }

  if (!is.null(predict_route)) {
    if (!is.character(predict_route) || is.null(names(predict_route)) ||
        any(!nzchar(names(predict_route))) ||
        anyDuplicated(names(predict_route)) ||
        !all(predict_route %in% c("exact", "per_column"))) {
      stop("'predict_route' must be a named character vector (names = ",
           "trait names, each used once) with values 'exact' or 'per_column'.",
           call. = FALSE)
    }
    return(.fit_baseline_route(
      data = data, tree = tree, splits = splits, model = model, graph = graph,
      multi_obs_aggregation = multi_obs_aggregation, lambda_mode = lambda_mode,
      lambda_fixed = lambda_fixed, discrete_lambda = discrete_lambda,
      em_iterations = em_iterations,
      em_tol = em_tol, em_offdiag = em_offdiag, joint_solver = joint_solver,
      joint_refine_iter = joint_refine_iter, predict_route = predict_route))
  }

  if (identical(predict_method, "auto")) {
    return(.fit_baseline_auto(
      data = data, tree = tree, splits = splits, model = model, graph = graph,
      multi_obs_aggregation = multi_obs_aggregation, lambda_mode = lambda_mode,
      lambda_fixed = lambda_fixed, discrete_lambda = discrete_lambda,
      em_iterations = em_iterations,
      em_tol = em_tol, em_offdiag = em_offdiag, joint_solver = joint_solver,
      joint_refine_iter = joint_refine_iter, seed = seed))
  }

  .fit_baseline_core(
    data = data, tree = tree, splits = splits, model = model, graph = graph,
    multi_obs_aggregation = multi_obs_aggregation, lambda_mode = lambda_mode,
    lambda_fixed = lambda_fixed, discrete_lambda = discrete_lambda,
    em_iterations = em_iterations, em_tol = em_tol,
    em_offdiag = em_offdiag, joint_solver = joint_solver,
    predict_method = predict_method, joint_refine_iter = joint_refine_iter,
    predict_method_explicit = predict_method_explicit)
}

# Stops when `data` were prepared for species slopes or a group effect.
.stop_row_spec <- function(data) {
  if (inherits(data, "pigauto_data") && length(data$row_spec)) {
    stop("These data ask for `species_slopes` or `row_group`, which only the joint model without the network has. Use ",
         "gnn = FALSE and no setting of the older model, or prepare the data without them.", call. = FALSE)
  }
}

#' @noRd
.fit_baseline_core <- function(data, tree, splits = NULL, model = "BM",
                         graph = NULL,
                         multi_obs_aggregation = c("hard", "soft"),
                         lambda_mode = c("estimate", "fixed_1", "cv", "bayes"),
                         lambda_fixed = NULL,
                         discrete_lambda = c("estimate", "fixed_1"),
                         em_iterations = 0L,
                         em_tol = 1e-3,
                         em_offdiag = FALSE,
                         joint_solver = c("inhouse", "rphylopars"),
                         predict_method = c("exact", "per_column"),
                         joint_refine_iter = 0L,
                         predict_method_explicit = NULL) {
  lambda_fixed <- .drop_old_block(lambda_fixed)
  # S3 default flip (docs/dev-log/exact-default/S3-default-report.md):
  # resolve BEFORE match.arg() reassigns `predict_method` (reassignment
  # does not retroactively change what missing() reports, but this still
  # has to run first). A concrete TRUE/FALSE passed in by a caller further
  # up the stack (fit_pigauto(), impute()) overrides the local missing()
  # check, because those callers always forward a resolved concrete value
  # here, which would otherwise make missing() wrongly report FALSE
  # (explicit) regardless of what the ORIGINAL top-level caller did.
  if (is.null(predict_method_explicit)) {
    predict_method_explicit <- !missing(predict_method)
  }
  multi_obs_aggregation <- match.arg(multi_obs_aggregation)
  soft_aggregate <- identical(multi_obs_aggregation, "soft")
  lambda_mode <- match.arg(lambda_mode)
  discrete_lambda <- match.arg(discrete_lambda)
  joint_solver <- match.arg(joint_solver)
  predict_method <- match.arg(predict_method)
  if (!is.numeric(joint_refine_iter) || length(joint_refine_iter) != 1L ||
      !is.finite(joint_refine_iter) ||
      joint_refine_iter != as.integer(joint_refine_iter) ||
      joint_refine_iter < 0L) {
    stop("'joint_refine_iter' must be a non-negative integer scalar.",
         call. = FALSE)
  }
  joint_refine_iter <- as.integer(joint_refine_iter)
  # Translate dispatcher mode to the kernel-layer lambda argument.
  # "fixed_1"  -> lambda = 1.0   (back-compat; bit-identical to v0.9.x)
  # "estimate" -> lambda = "estimate" (per-column ML)
  # "cv"       -> per-column CV-selected lambda, computed below
  bm_lambda <- switch(lambda_mode,
    "fixed_1"  = 1.0,
    "estimate" = "estimate",
    "cv"       = "cv",
    "bayes"    = "bayes",
    1.0
  )
  if (!is.null(lambda_fixed)) {
    if (!is.numeric(lambda_fixed) || is.null(names(lambda_fixed)) ||
        anyNA(names(lambda_fixed)) || any(!nzchar(names(lambda_fixed)))) {
      stop("'lambda_fixed' must be a named numeric vector (names = latent ",
           "column names).", call. = FALSE)
    }
    if (!all(is.finite(lambda_fixed)) || any(lambda_fixed < 0) ||
        any(lambda_fixed > 1)) {
      stop("'lambda_fixed' entries must be finite and in [0, 1].",
           call. = FALSE)
    }
    # A repeated name is harmless only if it repeats the value: two latent
    # columns can share a name, and a fit returns one value for each column.
    entries <- unique(data.frame(name = names(lambda_fixed),
                                 value = as.numeric(lambda_fixed)))
    if (anyDuplicated(entries$name)) {
      stop("'lambda_fixed' has different values for the same name: ",
           entries$name[anyDuplicated(entries$name)], ".", call. = FALSE)
    }
  }
  if (!is.numeric(em_iterations) || length(em_iterations) != 1L ||
      !is.finite(em_iterations) || em_iterations < 0 ||
      em_iterations > .Machine$integer.max ||
      em_iterations != trunc(em_iterations)) {
    stop("'em_iterations' must be a non-negative integer.", call. = FALSE)
  }
  em_iterations <- as.integer(em_iterations)
  em_offdiag    <- isTRUE(em_offdiag)
  if (em_offdiag && em_iterations < 2L) {
    # Silent: em_offdiag has no effect at em=0 (no EM at all) or em=1
    # (plug-in path; no previous Σ to condition on).
    em_offdiag <- FALSE
  }
  if (!inherits(data, "pigauto_data")) {
    stop("'data' must be a pigauto_data object (output of preprocess_traits).")
  }
  if (!inherits(tree, "phylo")) stop("'tree' must be a phylo object.")
  if (is.null(tree$edge.length) || !all(is.finite(tree$edge.length) & tree$edge.length >= 0)) {
    stop("Tree branch lengths must be finite and non-negative.", call. = FALSE)
  }
  absent <- setdiff(data$species_names, tree$tip.label)
  if (length(absent)) {
    stop("Species in `data` that are not in `tree`: ", .first_names(absent), ". Use the tree that ",
         "preprocess_traits() was given.", call. = FALSE)
  }
  empty <- vapply(data$trait_map, function(tm) all(is.na(data$X_scaled[, tm$latent_cols])), NA)
  if (any(empty)) {
    stop("All values are missing in: ", paste(vapply(data$trait_map[empty], `[[`, "", "name"), collapse = ", "),
         ". Leave the trait out.", call. = FALSE)
  }
  unknown <- setdiff(names(lambda_fixed), colnames(data$X_scaled))
  if (length(unknown)) {
    stop("'lambda_fixed' has names that match no latent column: ",
         paste0("'", unknown, "'", collapse = ", "), ". The columns are: ",
         paste0("'", colnames(data$X_scaled), "'", collapse = ", "), ".", call. = FALSE)
  }

  X   <- data$X_scaled
  p   <- ncol(X)

  multi_obs <- isTRUE(data$multi_obs)
  if (multi_obs) {
    # Multi-obs: X is n_obs x p, species_names is n_species
    n_obs     <- data$n_obs
    n_species <- data$n_species
    spp       <- data$species_names          # unique species (n_species)
    obs_spp   <- data$obs_species            # species per obs (n_obs)
    obs_to_sp <- data$obs_to_species         # integer mapping (n_obs)
  } else {
    n_obs     <- nrow(X)
    n_species <- n_obs
    spp       <- data$species_names
    obs_spp   <- spp
    obs_to_sp <- NULL
  }

  # Tables of all pairs of species are made only where a trait below needs them.
  graph <- .with_shared(graph)

  # Mask val + test cells before fitting
  if (!is.null(splits)) {
    X[splits$val_idx]  <- NA
    X[splits$test_idx] <- NA
  }

  trait_map <- data$trait_map

  # Output at species level (n_species x p)
  mu <- matrix(0, nrow = n_species, ncol = p)
  se <- matrix(0, nrow = n_species, ncol = p)
  dimnames(mu) <- list(spp, data$latent_names)
  dimnames(se) <- list(spp, data$latent_names)

  # Dispatch tracker (S1): one entry per latent column, filled in at the
  # same site that writes mu[, col] / se[, col] for that column, so it can
  # never drift from the branch that actually ran. Reduced to a per-trait
  # `path` vector (first latent column of each trait_map entry) at the end.
  col_path <- rep(NA_character_, p)
  # Latent columns whose prediction used data$covariates (read by impute()).
  covariates_used <- if (is.null(data$covariates)) NULL else rep(FALSE, p)

  # S5c (rose-review.md, required change 3): per-column "exact"/"per_column"
  # route actually used, tracked at the same sites that set `col_path` to a
  # joint-dispatch branch. Unlike `predict_method_used` (a single aggregate
  # over every joint fit in this call), this lets `predict_method_by_trait`
  # report each trait's OWN outcome even when only SOME joint fits in a
  # concrete "exact"/"per_column" request fell back (e.g. one OVR class
  # fit). Left NA_character_ until the corresponding dispatch site sets it;
  # any column that never goes through a joint call (label propagation,
  # per-column BM, multi_proportion, zi magnitude constant) is filled with
  # "per_column" right before `path` / `predict_method_by_trait` are built
  # below.
  trait_route <- rep(NA_character_, p)

  # S4 lambda diagnostics: one entry per latent column, 1 for every column
  # never touched by lambda estimation (every discrete column, and every
  # continuous-family column under lambda_mode = "fixed_1" / "cv" / "bayes").
  # Filled in at the same sites that populate mu[, col] / se[, col] for a
  # lambda-aware column, from either a joint fit's own $lambda_per_trait_fit
  # / $lambda_per_trait (mapped back by column NAME) or a per-column
  # bm_impute_col() / bm_impute_col_with_cov() call's $lambda_hat (or the
  # known fixed numeric value when no $lambda_hat is returned).
  # `lambda_block_out` is the block value from whichever joint fit ran
  # (NA if none did); see R/joint_mvn_solver.R's $lambda_block.
  lambda_per_trait <- stats::setNames(rep(1, p), colnames(X))
  lambda_unestimated <- character(0)
  lambda_block_out <- NA_real_

  # ---- Identify BM-eligible columns (continuous in latent space) -----------
  bm_cols <- integer(0)
  has_multi_proportion <- FALSE  # track for joint-dispatch guard
  mp_cols <- integer(0)          # multi_proportion latent cols (path labelling only)
  zi_mag_fallback <- integer(0)  # ZI magnitude cols with too few non-zero obs
  for (tm in trait_map) {
    if (tm$type %in% c("continuous", "count", "ordinal", "proportion",
                       "multi_proportion")) {
      # multi_proportion: K independent BM fits, one per CLR column
      if (tm$type == "multi_proportion") {
        has_multi_proportion <- TRUE
        mp_cols <- c(mp_cols, tm$latent_cols)
      }
      bm_cols <- c(bm_cols, tm$latent_cols)
    } else if (tm$type == "zi_count") {
      # Magnitude column (col 2) is BM-eligible if enough non-zero obs
      mag_col <- tm$latent_cols[2]
      n_finite <- sum(is.finite(X[, mag_col]))
      if (n_finite >= 5L) {
        bm_cols <- c(bm_cols, mag_col)
      } else {
        # Fallback: constant imputation (global mean of non-zero values)
        zi_mag_fallback <- c(zi_mag_fallback, mag_col)
        finite_vals <- X[is.finite(X[, mag_col]), mag_col]
        mu[, mag_col] <- if (length(finite_vals) > 0) mean(finite_vals) else 0
        se[, mag_col] <- if (length(finite_vals) > 1) stats::sd(finite_vals) else 0
        col_path[mag_col] <- "zi_mag_constant"
      }
    }
  }

  # ---- Level-C Phase 2, 3, 4 & 5: joint baseline dispatch -------------------
  # Binary and ZI-count gate cols both take the threshold-joint path (both
  # are binary-like observations with a truncated-Gaussian E-step).
  binary_cols  <- integer(0)
  zi_gate_cols <- integer(0)
  cat_cols     <- integer(0)
  ordinal_cols <- integer(0)
  for (tm in trait_map) {
    if (tm$type == "binary") {
      binary_cols <- c(binary_cols, tm$latent_cols)
    } else if (tm$type == "zi_count") {
      zi_gate_cols <- c(zi_gate_cols, tm$latent_cols[1])
    } else if (tm$type == "categorical") {
      cat_cols <- c(cat_cols, tm$latent_cols)
    } else if (tm$type == "ordinal") {
      ordinal_cols <- c(ordinal_cols, tm$latent_cols)
    }
  }
  # ZI gates join binary for dispatch purposes.
  binary_cols <- c(binary_cols, zi_gate_cols)

  # Phase 4 scope: threshold-joint fires when (binary) + BM are present.
  # Categorical-only (no binary) datasets fall back to Phase 2 MVN + LP:
  # Rphylopars has numerical instability with multi-categorical liability
  # matrices (the rank-(K-1) drop + multiple cat groups combine badly).
  # Phase 6 EM will refine this once Sigma is estimated stably.
  #
  # arc/lambda-per-type (2026-08) + S4 (feat/joint-lambda-default, 2026-09):
  # `lambda_mode` governs ONLY where CONTINUOUS-FAMILY columns get their
  # baseline mu/se, not whether the discrete-trait joint machinery runs at
  # all. Originally `lambda_mode != "fixed_1"` set `force_per_column <-
  # TRUE`, which also disabled `use_threshold_joint` and the OVR-categorical
  # loop below -- i.e. binary/ordinal/categorical traits were pushed onto
  # plain label propagation any time a user asked for lambda estimation on
  # their continuous traits. Measured cost: on AVONET data this dropped
  # Trophic.Level (categorical) accuracy from 0.789 to 0.600 (19pp) while
  # lambda_mode="bayes" only ever improves continuous traits -- discrete
  # traits have no lambda concept and were always fit at lambda = 1
  # regardless (see docs/dev-log/2026-08-16-external-comparison-results.md
  # and NEWS.md). `force_per_column` below therefore gates ONLY
  # `use_continuous_joint` (the continuous-only joint MVN path); the
  # threshold-joint / OVR-categorical dispatch further down is
  # unconditionally eligible whenever its other preconditions hold,
  # independent of `lambda_mode`.
  #
  # S4 update: `force_per_column` is now TRUE only for "cv" / "bayes" --
  # they have no joint-solver analogue (R/joint_mvn_solver.R's `lambda`
  # argument only understands "fixed_1", "estimate", or a numeric value;
  # see docs/dev-log/2026-09-22-joint-lambda-alignment.md section 5).
  # "estimate" now stays on the joint path: the in-house solver estimates a
  # per-trait Pagel's lambda for the continuous-family columns INSIDE the
  # joint fit (`lambda_cols`, S2/S4), so there is no need to discard that
  # fit's continuous-column output and re-fit it separately any more (see
  # the `cont_idx` block a few lines down, which used to gate on
  # `identical(lambda_mode, "fixed_1")` and now gates on
  # `lambda_mode %in% c("fixed_1", "estimate")`). Binary/ordinal/
  # categorical/zi_gate columns keep the joint/OVR baseline, fit at
  # lambda = 1 as they always have -- lambda_mode never touches them
  # (section 7 B iii cut of the alignment note: this is a spec non-goal,
  # and `tests/testthat/test-lambda-per-type.R` locks it in as a
  # regression gate).
  force_per_column <- lambda_mode %in% c("cv", "bayes")
  # S4: what to hand the joint helpers below. "cv"/"bayes" have no joint
  # analogue (per the alignment note section 5) so they always run the
  # joint fit's OWN internal lambda at "fixed_1" -- irrelevant to their
  # output anyway, since `force_per_column` disables use_continuous_joint
  # and the threshold-joint `cont_idx` populate block for those two modes,
  # so the joint fit's continuous-column output is always discarded for
  # "cv"/"bayes" regardless of what lambda it ran at internally.
  lambda_mode_joint <- if (lambda_mode %in% c("fixed_1", "estimate")) {
    lambda_mode
  } else {
    "fixed_1"
  }
  use_threshold_joint <- (length(binary_cols) + length(ordinal_cols)) >= 1L &&
    length(bm_cols) >= 1L &&
    !has_multi_proportion &&
    joint_mvn_available()

  use_continuous_joint <- !use_threshold_joint &&
    length(bm_cols) >= 2L &&
    !has_multi_proportion &&
    !force_per_column &&
    joint_mvn_available()

  # Joint MVN / threshold-joint solvers have no covariate design matrix.
  # Per-column numeric BM fallback columns can still use covariates in a mixed
  # fit. Warn about the selected joint baseline route; GNN covariate use is
  # handled separately by fit_pigauto() when that correction is enabled.
  if (!is.null(data$covariates) && (use_threshold_joint || use_continuous_joint)) {
    warning(.covariate_route_warning(
      "'covariates' are omitted from the selected joint ",
      if (use_threshold_joint) "threshold-joint" else "MVN",
      " baseline route; the selected joint solver has no covariate design. ",
      "Any remaining per-column numeric BM fallback may still use them. ",
      "GNN covariate use is separate and applies only when enabled through ",
      "fit_pigauto()."
    ))
  }

  # Aggregated across whichever joint dispatcher(s) run below, into the
  # $predict_method_used field on this function's return value (S3 default
  # flip). "exact" only if every joint fit that ran achieved exact;
  # "per_column" if any fell back, failed, or if no joint fit ran at all
  # (i.e. the whole baseline is per-column); NA_character_ only if every
  # joint fit used joint_solver = "rphylopars" (where the dichotomy does
  # not apply) and none fell back to in-house.
  predict_method_used_all <- character(0)

  if (use_threshold_joint) {
    jt <- if (em_iterations >= 1L) {
      fit_joint_threshold_baseline_em(data, tree, splits = splits,
                                       graph = graph,
                                       soft_aggregate = soft_aggregate,
                                       em_iterations = em_iterations,
                                       em_tol = em_tol,
                                       em_offdiag = em_offdiag,
                                       joint_solver = joint_solver, predict_method = predict_method,
                                       joint_refine_iter = joint_refine_iter,
                                       lambda_mode = lambda_mode_joint,
                                       lambda_fixed = lambda_fixed,
                                       predict_method_explicit = predict_method_explicit,
                                       discrete_lambda = discrete_lambda)
    } else {
      fit_joint_threshold_baseline(data, tree, splits = splits,
                                    graph = graph,
                                    soft_aggregate = soft_aggregate,
                                    joint_solver = joint_solver, predict_method = predict_method,
                                    joint_refine_iter = joint_refine_iter,
                                    lambda_mode = lambda_mode_joint,
                                    lambda_fixed = lambda_fixed,
                                    predict_method_explicit = predict_method_explicit,
                                    discrete_lambda = discrete_lambda)
    }
    if (!is.null(jt$predict_method_used) && !is.na(jt$predict_method_used)) {
      predict_method_used_all <- c(predict_method_used_all, jt$predict_method_used)
    }

    populated_cols <- integer(0)

    # Continuous-family passthrough (mu_liab on z-score scale).
    # Excludes binary (needs logit decode) and ordinal (needs threshold decode).
    #
    # S4 (was the "arc/lambda-per-type hybrid discard"): the joint liability
    # fit above (`jt`) always USES these continuous-family columns internally
    # to estimate the joint Sigma that the binary/ordinal posteriors condition
    # on -- that's unavoidable and desirable (it's the whole point of the
    # joint model). Previously its continuous-column mu/se were always fit at
    # lambda = 1 (neither Rphylopars nor the pre-S2 in-house solver had a
    # lambda argument), so under `lambda_mode != "fixed_1"` that lambda = 1
    # OUTPUT was discarded here and these columns fell through to `bm_cols`
    # for a separate lambda-aware per-column re-fit a few hundred lines down.
    # As of S2/S4 the in-house solver estimates a per-trait Pagel's lambda for
    # exactly these columns INSIDE the joint fit (`lambda_mode_joint` /
    # `lambda_fixed` threaded into `fit_joint_threshold_baseline()` above, via
    # its own `lambda_cols` mapping -- see that function's roxygen). The joint
    # output is therefore already lambda-aware under "estimate" too, so there
    # is nothing left to discard: keep it for both "fixed_1" and "estimate".
    # "cv"/"bayes" have no joint analogue (section 5 of the alignment note)
    # and still discard, falling through to the per-column path exactly as
    # before -- `lambda_mode_joint` forced the joint fit itself to "fixed_1"
    # for those two modes, but the OUTPUT is unused either way since this
    # `if` excludes them.
    cont_idx <- which(!(jt$liab_types %in% c("binary", "categorical", "ordinal")))
    if (lambda_mode %in% c("fixed_1", "estimate")) {
      for (idx in cont_idx) {
        col <- jt$liab_cols[idx]
        if (any(!is.na(jt$mu_liab[, idx]))) {
          mu[, col] <- jt$mu_liab[, idx]
          se[, col] <- jt$se_liab[, idx]
          populated_cols <- c(populated_cols, col)
          col_path[col] <- "threshold_joint"
        }
      }
      if (!is.null(jt$lambda_per_trait_fit)) {
        lambda_per_trait[names(jt$lambda_per_trait_fit)] <- jt$lambda_per_trait_fit
      }
      if (!is.null(jt$lambda_block) && is.finite(jt$lambda_block)) {
        lambda_block_out <- jt$lambda_block
      }
    } else if (identical(discrete_lambda, "estimate") &&
               !is.null(jt$lambda_per_trait_fit)) {
      # "cv"/"bayes" discard the joint continuous columns (they are re-fit
      # per column below), but the discrete columns were still estimated
      # inside the joint fit and are used below: record their lambdas.
      dnm <- colnames(data$X_scaled)[jt$liab_cols[jt$liab_types %in%
                                                    c("binary", "ordinal")]]
      dnm <- intersect(dnm, names(jt$lambda_per_trait_fit))
      lambda_per_trait[dnm] <- jt$lambda_per_trait_fit[dnm]
    }

    # Binary -> logit(P)
    bin_idx <- which(jt$liab_types == "binary")
    for (idx in bin_idx) {
      col <- jt$liab_cols[idx]
      if (all(is.na(jt$mu_liab[, idx]))) next
      dec <- decode_binary_liability(mu_liab = jt$mu_liab[, idx],
                                      se_liab = jt$se_liab[, idx],
                                      class_map = jt$class_map[, idx],
                                      own_share = jt$own_share[, col])
      mu[, col] <- dec$mu_logit
      se[, col] <- 0
      populated_cols <- c(populated_cols, col)
      col_path[col] <- "threshold_joint"
    }

    # Ordinal -> z-scored integer class via threshold decode
    ord_idx <- which(jt$liab_types == "ordinal")
    ordinal_threshold_populated <- integer(0)   # subset for path-selection below
    for (idx in ord_idx) {
      col <- jt$liab_cols[idx]
      if (all(is.na(jt$mu_liab[, idx]))) next
      # Find the trait_map entry for this ordinal col
      tm_ord <- NULL
      for (tm in trait_map) {
        if (tm$type == "ordinal" && col %in% tm$latent_cols) {
          tm_ord <- tm; break
        }
      }
      if (is.null(tm_ord)) next
      tm_ord$thresholds <- jt$liab_thresholds[[idx]]
      dec <- decode_ordinal_liability(mu_liab = jt$mu_liab[, idx],
                                        se_liab = jt$se_liab[, idx],
                                        tm = tm_ord)
      mu[, col] <- dec$mu_z
      se[, col] <- if (multi_obs) dec$se_z else ifelse(is.na(X[, col]), dec$se_z, 0)
      populated_cols <- c(populated_cols, col)
      ordinal_threshold_populated <- c(ordinal_threshold_populated, col)
      col_path[col] <- "threshold_joint"
    }

    # S5c: attribute this joint fit's own exact/per_column verdict to every
    # column it actually populated (may be downgraded below for an ordinal
    # column that the path-selection block re-routes to bm_mvn/lp).
    if (!is.null(jt$predict_method_used) && !is.na(jt$predict_method_used)) {
      trait_route[populated_cols] <- jt$predict_method_used
    }

    bm_cols      <- setdiff(bm_cols,      populated_cols)
    binary_cols  <- setdiff(binary_cols,  populated_cols)
    ordinal_cols <- setdiff(ordinal_cols, populated_cols)

    # ---- Per-trait ordinal path selection (Opus #6, 2026-04-30) -----------
    # The threshold-joint path is theoretically more flexible than per-
    # column BM-via-MVN on z-scored integer class for ordinal traits, but
    # at small K (especially K=3, e.g. AVONET Migration) the K-1 thresholds
    # are pinned to a narrow band by phylopars EM and produce systematically
    # worse predictions than a Gaussian conditional MVN on z-scored
    # integers.  See `useful/MEMO_2026-04-29_phase6_migration_bisect.md`
    # for the bisect localising the regression to commit a541dbd.
    #
    # Rather than ship a `K <= 3 -> LP` heuristic, we compute BOTH paths
    # for each populated ordinal trait and pick the lower-val-MSE one
    # against the held-out val cells in `data$X_scaled`.  Single-obs only
    # for now (multi-obs would require species aggregation of the
    # alternative path; out of scope for this fix).
    ordinal_path_chosen <- character(0)
    if (length(ordinal_threshold_populated) > 0L &&
        !is.null(splits) && !multi_obs) {
      # Linear-index decode helpers for splits$val_idx (integer indices
      # into the original n_obs x p_latent matrix).
      n_rows_sp <- nrow(data$X_scaled)
      val_idx   <- splits$val_idx
      val_col   <- ((val_idx - 1L) %/% n_rows_sp) + 1L
      val_row   <- ((val_idx - 1L) %% n_rows_sp) + 1L
      truth_full <- data$X_scaled

      for (col in ordinal_threshold_populated) {
        val_rows_j <- val_row[val_col == col]
        if (length(val_rows_j) == 0L) {
          ordinal_path_chosen[as.character(col)] <- "threshold_joint"
          next
        }
        # Threshold-joint prediction (currently in mu, possibly
        # species-level; for single-obs n_species == n_obs).
        tj_pred <- mu[, col]
        # BM-via-MVN alternative on the masked z-scored ordinal column.
        # Ordinal columns are documented to stay at lambda = 1 regardless
        # of `lambda_mode`, unless `lambda_fixed` names them (there is no discrete-trait analogue of Pagel's
        # lambda) -- see "Per-type lambda dispatch" in the roxygen Details
        # above. Do NOT substitute `bm_lambda` here: it tracks the
        # continuous-family setting and would leak an estimated lambda into
        # this candidate even though `lambda_per_trait` keeps reporting 1
        # for ordinal columns (Rose review, 2026-09-23).
        nm_col <- colnames(data$X_scaled)[col]
        bm_lam <- if (nm_col %in% names(lambda_fixed)) lambda_fixed[[nm_col]] else 1
        # A replay of an earlier fit whose joint model filled this trait: the
        # value reported there is that of the joint model, this candidate had its own.
        earlier <- attr(lambda_fixed, "ordinal_bm_lambda")[[nm_col]]
        if (isTRUE(earlier[["reported"]] == bm_lam)) bm_lam <- earlier[["candidate"]]
        bm_res <- bm_impute_col(X[, col], .tree_or_R(tree, spp), lambda = bm_lam)
        # Val MSE for both paths.
        truth_j  <- truth_full[val_rows_j, col]
        finite_t <- is.finite(truth_j)
        if (!any(finite_t)) {
          ordinal_path_chosen[as.character(col)] <- "threshold_joint"
          next
        }
        tj_diff  <- tj_pred[val_rows_j[finite_t]] - truth_j[finite_t]
        bm_diff  <- bm_res$mu[val_rows_j[finite_t]] - truth_j[finite_t]
        tj_mse   <- if (any(is.finite(tj_diff))) {
                      mean(tj_diff[is.finite(tj_diff)]^2)
                    } else NA_real_
        bm_mse   <- if (any(is.finite(bm_diff))) {
                      mean(bm_diff[is.finite(bm_diff)]^2)
                    } else NA_real_

        # A third candidate, label propagation via K-class OVR (Phase F,
        # a3b89e6), was removed on 2026-09-26: it decoded the 0..K-1 ordinal
        # coding as 1..K and so dropped every lowest-class observation, and
        # with that fixed it lowered ordinal accuracy on the 18 core cells
        # (docs/dev-log/ordinal-route/).

        # Pick the lower finite val MSE of the two options.
        mses <- c(threshold_joint = tj_mse,
                  bm_mvn          = bm_mse)
        mses <- mses[is.finite(mses)]
        if (length(mses) == 0L) {
          ordinal_path_chosen[as.character(col)] <- "threshold_joint"
        } else {
          chosen <- names(mses)[which.min(mses)]
          if (chosen == "bm_mvn") {
            mu[, col] <- bm_res$mu
            se[, col] <- bm_res$se
            col_path[col] <- "per_column_bm"
            # S5c: this column's own outcome is now a per-column route,
            # regardless of what the threshold-joint fit as a whole did.
            trait_route[col] <- "per_column"
            # Report the lambda of this fill. The joint fit used another one,
            # which a replay by `lambda_fixed` needs.
            attr(lambda_per_trait, "joint_lambda") <- c(
              attr(lambda_per_trait, "joint_lambda"), lambda_per_trait[col])
            lambda_per_trait[col] <- bm_lam
          } # else: threshold_joint already in mu/se, col_path, trait_route
          attr(lambda_per_trait, "ordinal_bm_lambda")[[nm_col]] <-
            c(reported = lambda_per_trait[[col]], candidate = bm_lam)
          ordinal_path_chosen[as.character(col)] <- chosen
        }
      }
    }

  } else if (use_continuous_joint) {
    joint <- fit_joint_mvn_baseline(data, tree, splits = splits, graph = graph,
                                     soft_aggregate = soft_aggregate,
                                     joint_solver = joint_solver, predict_method = predict_method,
                                     joint_refine_iter = joint_refine_iter,
                                     lambda_mode = lambda_mode_joint,
                                     lambda_fixed = lambda_fixed,
                                     predict_method_explicit = predict_method_explicit)
    mu[, bm_cols] <- joint$mu[, bm_cols]
    se[, bm_cols] <- joint$se[, bm_cols]
    col_path[bm_cols] <- "joint_mvn"
    if (!is.null(joint$predict_method_used) && !is.na(joint$predict_method_used)) {
      trait_route[bm_cols] <- joint$predict_method_used
    }
    if (!is.null(joint$lambda_per_trait)) {
      lambda_per_trait[names(joint$lambda_per_trait)] <- joint$lambda_per_trait
    }
    if (!is.null(joint$lambda_block) && is.finite(joint$lambda_block)) {
      lambda_block_out <- joint$lambda_block
    }
    if (!is.null(joint$predict_method_used) && !is.na(joint$predict_method_used)) {
      predict_method_used_all <- c(predict_method_used_all, joint$predict_method_used)
    }
    bm_cols <- integer(0)
  }

  # ---- Categorical -> K independent OVR fits (Phase 6) -------------------
  # Each categorical trait gets K separate threshold-joint fits, one per
  # class. This sidesteps the rank-(K-1) phylopars instability of the
  # single-fit approach and fires regardless of whether the threshold-joint
  # / continuous-joint dispatchers above ran. If phylopars is unavailable
  # OR a fit fails for any reason, the per-trait result falls through to LP
  # below.
  #
  # arc/lambda-per-type: NOT gated on `force_per_column` -- categorical
  # traits have no lambda concept (OVR fits are threshold-joint calls,
  # always at lambda = 1), so `lambda_mode` never forces them onto label
  # propagation. See the dispatch comment above `use_threshold_joint`.
  if (length(cat_cols) > 0L && joint_mvn_available()) {
    for (tm in trait_map) {
      if (tm$type != "categorical") next
      k_cols <- tm$latent_cols
      if (!all(k_cols %in% cat_cols)) next  # already handled
      # Extract the trait name from the "<name>=<level>" column names
      col_name_1 <- colnames(data$X_scaled)[k_cols[1]]
      trait_name <- sub("=.*$", "", col_name_1)
      probs <- tryCatch(
        if (em_iterations >= 1L) {
          fit_ovr_categorical_fits_em(data, tree, trait_name = trait_name,
                                       splits = splits, graph = graph,
                                       soft_aggregate = soft_aggregate,
                                       em_iterations = em_iterations,
                                       em_tol = em_tol,
                                       joint_solver = joint_solver, predict_method = predict_method,
                                       joint_refine_iter = joint_refine_iter,
                                       predict_method_explicit = predict_method_explicit,
                                       discrete_lambda = discrete_lambda)
        } else {
          fit_ovr_categorical_fits(data, tree, trait_name = trait_name,
                                    splits = splits, graph = graph,
                                    soft_aggregate = soft_aggregate,
                                    joint_solver = joint_solver, predict_method = predict_method,
                                    joint_refine_iter = joint_refine_iter,
                                    predict_method_explicit = predict_method_explicit,
                                    discrete_lambda = discrete_lambda)
        },
        error = function(e) {
          .warn_ovr(tm$name, "every class", conditionMessage(e))
          NULL
        }
      )
      if (is.null(probs)) next
      # If OVR came back all-NA (every class's fit failed), leave for LP.
      if (all(is.na(probs))) next
      pmu <- attr(probs, "predict_method_used")
      if (!is.null(pmu) && !is.na(pmu)) {
        predict_method_used_all <- c(predict_method_used_all, pmu)
        # S5c: this categorical trait's OWN outcome, not the aggregate
        # across every other joint fit in this call.
        trait_route[k_cols] <- pmu
      }
      log_probs <- decode_ovr_categorical(probs)
      mu[, k_cols] <- log_probs
      se[, k_cols] <- 0
      col_path[k_cols] <- "ovr_categorical"
      cat_cols <- setdiff(cat_cols, k_cols)
    }
  }

  # ---- Internal BM imputation on BM-eligible columns -----------------------
  if (model == "OU") {
    message("OU is not yet supported; using BM.")
  }

  if (length(bm_cols) > 0) {
    # (covariates still need the table of all pairs of species)
    R_phy <- if (is.null(data$covariates)) .tree_or_R(tree, spp) else .shared_correlation(graph, tree, spp)

    # Aggregate multi-obs to species-level means for BM imputation
    if (multi_obs) {
      X_sp <- matrix(NA_real_, n_species, length(bm_cols))
      colnames(X_sp) <- colnames(X)[bm_cols]
      for (j in seq_along(bm_cols)) {
        col_vals <- X[, bm_cols[j]]
        sp_means <- tapply(col_vals, obs_spp, function(v) {
          v <- v[!is.na(v)]
          if (length(v) == 0L) NA_real_ else mean(v)
        })
        X_sp[match(names(sp_means), spp), j] <- as.numeric(sp_means)
      }
    } else {
      X_sp <- X[, bm_cols, drop = FALSE]
    }

    # ---- Covariate-aware design matrix (Fix G, 2026-04-25) ------------------
    # When `data$covariates` is non-NULL, the BM baseline becomes a GLS
    # regression on covariates: y = X*beta + u, u ~ MVN(0, sigma^2 * R).
    # This puts linear covariate effects into the BASELINE so the GNN's
    # delta only has to learn the nonlinear / interactive residuals.
    #
    # Without this, the GNN had to re-derive linear cov effects from
    # scratch through several non-linear layers + a regularised gate.
    # Empirically that converged to a much worse solution than direct
    # GLS regression (see useful/GNN_ARCHITECTURE_EXPLAINED.md).
    cov_design <- NULL
    if (!is.null(data$covariates)) {
      cov_mat <- as.matrix(data$covariates)
      if (multi_obs) {
        # Aggregate covariates to species level (mean across obs per species)
        cov_sp <- matrix(NA_real_, n_species, ncol(cov_mat))
        colnames(cov_sp) <- colnames(cov_mat)
        for (j in seq_len(ncol(cov_mat))) {
          sp_means <- tapply(cov_mat[, j], obs_spp, mean, na.rm = TRUE)
          cov_sp[match(names(sp_means), spp), j] <- as.numeric(sp_means)
        }
        cov_design <- cbind(intercept = 1, cov_sp)
      } else {
        cov_design <- cbind(intercept = 1, cov_mat)
      }
      # Replace any residual NAs (defensive): mean impute by column
      for (j in seq_len(ncol(cov_design))) {
        bad <- !is.finite(cov_design[, j])
        if (any(bad)) cov_design[bad, j] <- mean(cov_design[!bad, j])
      }
      # S4: `bm_impute_col_with_cov()` gained a `lambda` argument (S3,
      # feat/joint-lambda-default) that accepts a numeric scalar or
      # `"estimate"`, so `lambda_mode %in% c("fixed_1", "estimate")` (or a
      # numeric `lambda_fixed` value) now reaches it. It does NOT accept
      # `"cv"` / `"bayes"` -- those two modes still fall back to lambda = 1
      # with a warning here (not per column).
      if (lambda_mode %in% c("cv", "bayes") && is.null(lambda_fixed)) {
        warning(
          "lambda_mode = '", lambda_mode, "' is not supported by the ",
          "covariate-aware BM baseline; bm_impute_col_with_cov() only ",
          "accepts a numeric lambda or \"estimate\". Pagel's lambda is ",
          "ignored (fit at lambda = 1) for BM-eligible columns in this fit.",
          call. = FALSE
        )
      }
    }

    # Impute each BM-eligible column (covariate-aware when cov_design supplied)
    for (j in seq_along(bm_cols)) {
      col_name_j <- colnames(X_sp)[j]
      # lambda_fixed (spec 4.5 predict-time rebuild) overrides lambda_mode
      # entirely for continuous-family columns; falls back to 1 for a name
      # lambda_fixed doesn't cover.
      lam_j <- if (!is.null(lambda_fixed)) {
        val <- unname(lambda_fixed[col_name_j])
        if (is.na(val)) 1.0 else val
      } else if (!is.null(cov_design) && lambda_mode %in% c("cv", "bayes")) {
        1.0   # bm_impute_col_with_cov() has no cv/bayes concept
      } else {
        bm_lambda
      }
      if (is.null(cov_design)) {
        res_j <- bm_impute_col(X_sp[, j], R_phy, lambda = lam_j)
      } else {
        res_j <- bm_impute_col_with_cov(X_sp[, j], cov_design, R_phy, lambda = lam_j)
        # beta_hat is all NA when too few values were observed to fit it. NA
        # marks a trait whose gaps then got the average of its measured values.
        covariates_used[bm_cols[j]] <-
          if (isTRUE(res_j$mean_fallback)) NA else {
            # (FALSE too when they explained too little to be kept)
            !all(is.na(res_j$beta_hat)) && !isFALSE(res_j$used_cov)
          }
      }
      mu[, bm_cols[j]] <- res_j$mu
      se[, bm_cols[j]] <- res_j$se
      lambda_per_trait[bm_cols[j]] <- if (!is.null(res_j$lambda_hat)) {
        if (is.finite(res_j$lambda_hat)) res_j$lambda_hat else {
          lambda_unestimated <- c(lambda_unestimated, col_name_j)
          1
        }
      } else if (is.numeric(lam_j)) {
        lam_j
      } else if (identical(lam_j, "estimate") && sum(!is.na(X_sp[, j])) >= 10L) {
        # bm_impute_col() returns early for a fully observed column (nothing to
        # impute) without estimating lambda. Report the estimate anyway so the
        # stored lambda_per_trait describes the trait, not the missingness.
        ml_lambda_for_col(X_sp[, j], R_phy)
      } else {
        1
      }
      col_path[bm_cols[j]] <- if (bm_cols[j] %in% mp_cols) {
        "multi_proportion_bm"
      } else {
        "per_column_bm"
      }
    }
  }

  # ---- Binary baseline: phylogenetic label propagation -------------------
  for (tm in trait_map) {
    if (tm$type != "binary") next
    lc   <- tm$latent_cols
    # If the Phase 3 threshold-joint populated this col, skip LP.
    # binary_cols is the set of UNpopulated binary latent cols after the
    # threshold dispatch; if our `lc` is not in binary_cols, the joint
    # fit already handled it.
    if (!all(lc %in% binary_cols)) next
    col_path[lc] <- "label_propagation"

    # Get species-level observations
    if (multi_obs) {
      sp_vals <- tapply(X[, lc], obs_spp, function(v) {
        v <- v[!is.na(v)]
        if (length(v) == 0) NA_real_ else mean(v)
      })
      vals_species <- rep(NA_real_, n_species)
      names(vals_species) <- spp
      vals_species[names(sp_vals)] <- as.numeric(sp_vals)
    } else {
      vals_species <- X[, lc]
      names(vals_species) <- spp
    }

    observed <- !is.na(vals_species)
    if (sum(observed) == 0) {
      mu[, lc] <- logit(0.5)
      se[, lc] <- 0
      next
    }

    # Phylo-weighted probability for each species
    sim_obs <- .shared_similarity(graph, tree, spp)[, observed, drop = FALSE]
    row_weights <- rowSums(sim_obs)
    # Too far from every measured species to weigh them: use the overall share.
    far <- row_weights < 1e-10
    row_weights[far] <- 1
    probs <- as.numeric(sim_obs %*% vals_species[observed]) / row_weights
    probs[far] <- mean(vals_species[observed])
    probs <- pmin(pmax(probs, 0.01), 0.99)  # clip for stability

    mu[, lc] <- logit(probs)
    se[, lc] <- 0
  }

  # ---- Categorical baseline: phylogenetic label propagation ---------------
  for (tm in trait_map) {
    if (tm$type != "categorical") next
    K    <- tm$n_latent
    lc   <- tm$latent_cols
    if (!all(lc %in% cat_cols)) next  # handled by threshold-joint path
    col_path[lc] <- "label_propagation"
    oh   <- X[, lc, drop = FALSE]  # n_obs x K one-hot (with NAs)

    # Get species-level one-hot observations
    if (multi_obs) {
      # Average one-hot within species (handles multiple obs)
      oh_species <- matrix(NA_real_, n_species, K)
      for (s in seq_len(n_species)) {
        rows <- which(obs_to_sp == s)
        obs_rows <- rows[complete.cases(oh[rows, , drop = FALSE])]
        if (length(obs_rows) > 0) {
          oh_species[s, ] <- colMeans(oh[obs_rows, , drop = FALSE])
        }
      }
    } else {
      oh_species <- oh
    }

    # Which species have observed values
    observed <- complete.cases(oh_species)
    if (sum(observed) == 0) {
      freqs <- rep(1 / K, K)
      log_freqs <- log(freqs)
      for (k in seq_len(K)) mu[, lc[k]] <- log_freqs[k]
      se[, lc] <- 0
      next
    }

    # Phylo-weighted category probabilities per species
    sim_obs <- .shared_similarity(graph, tree, spp)[, observed, drop = FALSE]
    row_weights <- rowSums(sim_obs)
    far <- row_weights < 1e-10
    row_weights[far] <- 1

    # Weighted category probs: (n_species x K)
    weighted_probs <- (sim_obs %*% oh_species[observed, , drop = FALSE]) /
      row_weights
    weighted_probs[far, ] <- rep(colMeans(oh_species[observed, , drop = FALSE]),
                                 each = sum(far))
    # Add small floor and renormalise
    weighted_probs <- pmax(weighted_probs, 1e-6)
    weighted_probs <- weighted_probs / rowSums(weighted_probs)

    for (k in seq_len(K)) {
      mu[, lc[k]] <- log(weighted_probs[, k])
    }
    se[, lc] <- 0
  }

  # ---- ZI count gate baseline: phylogenetic label propagation ---------------
  for (tm in trait_map) {
    if (tm$type != "zi_count") next
    lc_gate <- tm$latent_cols[1]
    # Phase 5: if threshold-joint handled this gate, skip LP
    if (!(lc_gate %in% binary_cols)) next
    col_path[lc_gate] <- "zi_gate_lp"

    # Get species-level gate values (0 = zero, 1 = non-zero)
    if (multi_obs) {
      sp_vals <- tapply(X[, lc_gate], obs_spp, function(v) {
        v <- v[!is.na(v)]
        if (length(v) == 0) NA_real_ else mean(v)
      })
      vals_species <- rep(NA_real_, n_species)
      names(vals_species) <- spp
      vals_species[names(sp_vals)] <- as.numeric(sp_vals)
    } else {
      vals_species <- X[, lc_gate]
      names(vals_species) <- spp
    }

    observed <- !is.na(vals_species)
    if (sum(observed) == 0) {
      mu[, lc_gate] <- logit(0.5)
      se[, lc_gate] <- 0
      next
    }

    # Phylo-weighted non-zero probability
    sim_obs <- .shared_similarity(graph, tree, spp)[, observed, drop = FALSE]
    row_weights <- rowSums(sim_obs)
    # Too far from every measured species to weigh them: use the overall share.
    far <- row_weights < 1e-10
    row_weights[far] <- 1
    probs <- as.numeric(sim_obs %*% vals_species[observed]) / row_weights
    probs[far] <- mean(vals_species[observed])
    probs <- pmin(pmax(probs, 0.01), 0.99)

    mu[, lc_gate] <- logit(probs)
    se[, lc_gate] <- 0
  }

  # ---- Own rows of a species, where label propagation was used (#379) -------
  # Label propagation leaves the species itself out, so without this a species
  # with several rows would ignore its own measured rows.
  if (multi_obs && multi_obs_aggregation == "hard" && .pigauto_indicator_decode()) {
    for (tm in trait_map) {
      if (!tm$type %in% c("binary", "categorical", "zi_count")) next
      lc <- if (tm$type == "zi_count") tm$latent_cols[1] else tm$latent_cols
      if (!all(col_path[lc] %in% c("label_propagation", "zi_gate_lp"))) next
      share <- vapply(lc, function(j) .pigauto_species_share(X[, j], obs_to_sp, n_species),
                      numeric(n_species))
      seen <- stats::complete.cases(share)
      if (!any(seen)) next
      share <- share[seen, , drop = FALSE]
      mu[seen, lc] <- if (tm$type == "categorical") {
        share <- pmax(share / rowSums(share), 1e-6)
        log(share / rowSums(share))
      } else {
        logit(pmin(pmax(share, 0.01), 0.99))
      }
    }
  }

  # ---- Dispatch record (S1) ------------------------------------------------
  # One entry per trait_map entry, named after that trait/group. Multi-column
  # traits (categorical, zi_count, multi_proportion) get all their latent
  # columns from the same dispatch branch EXCEPT zi_count, whose gate and
  # magnitude columns can go through different branches (e.g. gate via
  # "zi_gate_lp", magnitude via "per_column_bm"); `path` reports the GATE
  # column's dispatch there (latent_cols[1]), matching the "zi_gate_lp" name.
  trait_names_path <- vapply(trait_map, function(tm) tm$name, character(1))
  path <- vapply(trait_map, function(tm) col_path[tm$latent_cols[1]],
                 character(1))
  names(path) <- trait_names_path

  # predict_method_used (S3 default flip): "exact" only if every joint fit
  # that ran achieved exact; "per_column" if any joint fit fell back or
  # failed, if no joint fit ran at all (a pure per-column baseline is
  # genuinely "per_column", whether or not the caller asked for "exact"),
  # or if every joint fit used the rphylopars solver (where the
  # exact/per_column dichotomy does not apply and fit_joint_solver()
  # reports NA_character_, filtered out of predict_method_used_all above).
  predict_method_used <- if (length(predict_method_used_all) == 0L) {
    "per_column"
  } else if (all(predict_method_used_all == "exact")) {
    "exact"
  } else {
    "per_column"
  }

  # S4 fix (root cause A, docs/dev-log/exact-default/S4-fixes-report.md):
  # attach the block value used internally as an attribute on the returned
  # $lambda_per_trait vector, so a caller that replays it as a later
  # fit_baseline(lambda_fixed = ...) call reproduces this fit's mu/se
  # exactly rather than approximating lambda_block via mean(lambda_vec)
  # (see .mvn_resolve_lambda()'s numeric-vector branch in
  # R/joint_mvn_solver.R). NA when no joint fit ran (nothing to carry).
  if (is.finite(lambda_block_out)) {
    attr(lambda_per_trait, "lambda_block") <- lambda_block_out
  }
  # S5c (rose-review.md, required change 3): report each trait's OWN
  # route, read off `trait_route` (tracked at every dispatch site above),
  # not the single aggregate `predict_method_used`. Previously this was
  # `rep(predict_method_used, ...)`, which meant one fallen-back joint fit
  # (e.g. a single OVR class) mislabelled every OTHER trait as
  # "per_column" too, even traits whose own joint fit achieved exact.  Any
  # column that never went through a tracked joint call (label
  # propagation, per-column BM, multi_proportion, zi magnitude constant)
  # is genuinely "per_column"; the final NA-fill below covers those.
  trait_route[is.na(trait_route)] <- "per_column"
  predict_method_by_trait <- vapply(
    trait_map, function(tm) trait_route[tm$latent_cols[1]], character(1))
  names(predict_method_by_trait) <- trait_names_path

  if (length(lambda_unestimated)) {
    attr(lambda_per_trait, "lambda_unestimated") <- unique(lambda_unestimated)
  }
  out <- list(mu = mu, se = se, path = path,
              lambda_per_trait = lambda_per_trait,
              lambda_block = lambda_block_out,
              lambda_mode = lambda_mode,
              discrete_lambda = discrete_lambda,
              predict_method_used = predict_method_used,
              predict_method_by_trait = predict_method_by_trait)
  out$covariates_used <- covariates_used
  if (exists("ordinal_path_chosen", inherits = FALSE) &&
      length(ordinal_path_chosen) > 0L) {
    out$ordinal_path_chosen <- ordinal_path_chosen
  }
  out
}

# ---- S5b: "auto" per-trait route selection --------------------------------
# See docs/dev-log/exact-default/S5b-route-choice-report.md and the
# `predict_method` / `predict_route` roxygen on fit_baseline() above.

#' @noRd
.pigauto_route_val_loss <- function(tm, val_row, species_row, X_truth, mu) {
  type <- tm$type
  if (type %in% c("continuous", "count", "ordinal", "proportion")) {
    col   <- tm$latent_cols[1]
    truth <- X_truth[val_row, col]
    pred  <- mu[species_row, col]
    ok    <- is.finite(truth) & is.finite(pred)
    n     <- sum(ok)
    loss  <- if (n > 0L) mean((pred[ok] - truth[ok])^2) else NA_real_
    return(list(n = n, loss = loss))
  }
  if (type == "binary") {
    col   <- tm$latent_cols[1]
    truth <- X_truth[val_row, col]
    prob  <- stats::plogis(mu[species_row, col])
    ok    <- is.finite(truth) & is.finite(prob)
    n     <- sum(ok)
    if (n == 0L) return(list(n = 0L, loss = NA_real_))
    p    <- pmin(pmax(prob[ok], 1e-6), 1 - 1e-6)
    y    <- truth[ok]
    loss <- mean(-(y * log(p) + (1 - y) * log1p(-p)))
    return(list(n = n, loss = loss))
  }
  if (type == "categorical") {
    k_cols <- tm$latent_cols
    oh     <- X_truth[val_row, k_cols, drop = FALSE]
    logp   <- mu[species_row, k_cols, drop = FALSE]
    ok_row <- stats::complete.cases(oh)
    n      <- sum(ok_row)
    if (n == 0L) return(list(n = 0L, loss = NA_real_))
    oh_ok   <- oh[ok_row, , drop = FALSE]
    logp_ok <- logp[ok_row, , drop = FALSE]
    true_k  <- max.col(oh_ok, ties.method = "first")
    ll <- logp_ok[cbind(seq_len(n), true_k)]
    ok2 <- is.finite(ll)
    n2 <- sum(ok2)
    loss <- if (n2 > 0L) mean(-ll[ok2]) else NA_real_
    return(list(n = n2, loss = loss))
  }
  if (type == "zi_count") {
    gate_col <- tm$latent_cols[1]
    mag_col  <- tm$latent_cols[2]

    truth_g <- X_truth[val_row, gate_col]
    prob_g  <- stats::plogis(mu[species_row, gate_col])
    ok_g    <- is.finite(truth_g) & is.finite(prob_g)
    n_g     <- sum(ok_g)
    loss_g  <- if (n_g > 0L) {
      p <- pmin(pmax(prob_g[ok_g], 1e-6), 1 - 1e-6)
      y <- truth_g[ok_g]
      mean(-(y * log(p) + (1 - y) * log1p(-p)))
    } else NA_real_

    truth_m <- X_truth[val_row, mag_col]
    pred_m  <- mu[species_row, mag_col]
    ok_m    <- is.finite(truth_m) & is.finite(pred_m)
    n_m     <- sum(ok_m)
    loss_m  <- if (n_m > 0L) mean((pred_m[ok_m] - truth_m[ok_m])^2) else NA_real_

    parts <- c(loss_g, loss_m)
    parts <- parts[is.finite(parts)]
    loss  <- if (length(parts) > 0L) sum(parts) else NA_real_
    return(list(n = n_g + n_m, loss = loss))
  }
  # multi_proportion (never joint-dispatched; both routes are identical) or
  # any other type with no exact/per_column distinction: nothing to compare.
  list(n = 0L, loss = NA_real_)
}

#' @noRd
.pigauto_choose_predict_route <- function(data, splits, fit_exact, fit_pc,
                                          margin_se = 0, curve_R = NULL) {
  trait_map   <- data$trait_map
  trait_names <- vapply(trait_map, function(tm) tm$name, character(1))
  # S5c (rose-review.md, "Edge case B"): default each trait to whatever
  # fit_exact ITSELF actually ran for that trait (from its own, now
  # per-trait-accurate $predict_method_by_trait -- see required change 3),
  # not a hardcoded "exact" label. When fit_exact's own exact route was not
  # usable for a trait (too large, singular Sigma, etc.) it already fell
  # back to per_column internally; reporting "exact" here on a tie would
  # misdescribe what actually ran. Falls back to a plain "exact" default
  # only if fit_exact predates this field.
  route <- fit_exact$predict_method_by_trait
  if (is.null(route)) {
    route <- stats::setNames(rep("exact", length(trait_names)), trait_names)
  }

  X_truth <- data$X_scaled
  n_obs   <- nrow(X_truth)
  val_idx <- splits$val_idx
  val_col <- ((val_idx - 1L) %/% n_obs) + 1L
  val_row <- ((val_idx - 1L) %% n_obs) + 1L
  multi_obs   <- isTRUE(data$multi_obs)
  species_row <- if (multi_obs) data$obs_to_species[val_row] else val_row
  curved_traits <- character(0)

  for (tm in trait_map) {
    keep <- val_col %in% tm$latent_cols
    if (!any(keep)) next
    vr <- val_row[keep]
    sr <- species_row[keep]
    res_exact <- .pigauto_route_val_loss(tm, vr, sr, X_truth, fit_exact$mu)
    res_pc    <- .pigauto_route_val_loss(tm, vr, sr, X_truth, fit_pc$mu)
    n_total <- max(res_exact$n, res_pc$n)
    if (n_total < 5L || !is.finite(res_exact$loss) || !is.finite(res_pc$loss) ||
        # (equal up to rounding, for its own size: a trait can vary little in its unit)
        abs(res_exact$loss - res_pc$loss) <= 1.5e-8 * abs(res_exact$loss)) {
      next  # tie / insufficient evidence -> whatever fit_exact actually ran
    }
    # Issue 379 (off by default, margin_se = 0): validation cells are
    # measured cells, so they cannot show a shift in the cells that are
    # missing. The joint route is the one that uses the other traits, so the
    # per-column route must beat it by `margin_se` paired standard errors.
    # A trait that is curved in the other traits keeps the plain rule,
    # because a straight line fitted to the measured range is then not safer.
    margin <- 0
    if (margin_se > 0 &&
        tm$type %in% c("continuous", "count", "ordinal", "proportion")) {
      col <- tm$latent_cols[1]
      curved <- FALSE
      if (!is.null(curve_R) && !multi_obs) {
        Xc <- X_truth
        Xc[c(splits$val_idx, splits$test_idx)] <- NA
        other <- unlist(lapply(trait_map, function(o) {
          if (o$name != tm$name &&
              o$type %in% c("continuous", "count", "proportion")) o$latent_cols[1]
        }))
        curved <- .pigauto_curve_flag(Xc, col, other, curve_R,
                                      fit_pc$lambda_per_trait[col])
      }
      curved_traits <- c(curved_traits, if (curved) tm$name)
      if (!curved) {
        e_ex <- (fit_exact$mu[sr, col] - X_truth[vr, col])^2
        e_pc <- (fit_pc$mu[sr, col] - X_truth[vr, col])^2
        d <- (e_ex - e_pc)[is.finite(e_ex) & is.finite(e_pc)]
        margin <- margin_se * stats::sd(d) / sqrt(length(d))
        if (!is.finite(margin)) margin <- 0
      }
    }
    route[[tm$name]] <- if (res_pc$loss < res_exact$loss - margin) {
      "per_column"
    } else {
      "exact"
    }
  }
  if (margin_se > 0) attr(route, "curved") <- curved_traits
  route
}

# ---- per-trait route (half A) / calibration+conformal (half B) -----------
# validation split for "auto" (rose-review.md required change 1; unit and
# no-choice rules from rose-review-2.md B1/B2). Choosing the route that
# minimises validation error makes those same residuals optimistic, so a
# trait's validation UNITS are split into a ROUTE half (used only by
# .pigauto_choose_predict_route()) and a SCORE half (the cells
# fit_pigauto()/impute() restrict gate calibration + conformal scoring to,
# under "auto" only).
#
# The unit is the held-out trait row, not the latent cell: make_missing_splits()
# holds out all K cells of a categorical row (2 for zi_count), and
# calibrate_gates() keeps a row only by its first latent column, so a
# cell-level split leaked rows across halves and shrank calibration. In
# multi-obs data the unit is the species, because the route loss is scored
# on species-level baseline predictions.
#
# A trait is split only when (a) both candidate fits give different
# predictions on its validation cells (otherwise no route is chosen and
# halving would only widen its conformal interval: single-trait fits,
# multi_proportion, traits the joint path cannot reach), and (b) it has at
# least 38 units, so each half keeps the 19 a 95% split-conformal interval
# needs. Benchmark round 3 split every trait with >= 10 cells and lost up to
# 0.032 coverage at n <= 300. Otherwise all its cells both choose the route
# and calibrate.
#
#' @noRd
.pigauto_split_route_score <- function(val_idx, n_obs, trait_map, seed,
                                        mu_exact = NULL, mu_pc = NULL,
                                        unit_of_row = NULL) {
  if (!is.null(seed)) withr::local_preserve_seed()
  trait_names <- vapply(trait_map, function(tm) tm$name, character(1))
  val_col <- ((val_idx - 1L) %/% n_obs) + 1L
  val_row <- ((val_idx - 1L) %% n_obs) + 1L
  val_unit <- if (is.null(unit_of_row)) val_row else unit_of_row[val_row]
  base_row <- if (is.null(unit_of_row)) val_row else unit_of_row[val_row]

  route_idx <- integer(0)
  score_idx <- integer(0)
  n_route <- stats::setNames(integer(length(trait_map)), trait_names)
  n_score <- stats::setNames(integer(length(trait_map)), trait_names)

  for (i in seq_along(trait_map)) {
    tm    <- trait_map[[i]]
    keep  <- val_col %in% tm$latent_cols
    idx_j <- val_idx[keep]
    units <- unique(val_unit[keep])
    n_j   <- length(units)

    differs <- TRUE
    if (!is.null(mu_exact) && !is.null(mu_pc)) {
      cells <- cbind(base_row[keep], val_col[keep])
      d <- abs(mu_exact[cells] - mu_pc[cells])
      mu_j <- mu_exact[, tm$latent_cols]
      differs <- any(is.finite(d) & d > 1e-10 * min(1, stats::sd(mu_j[is.finite(mu_j)]), na.rm = TRUE))
    }

    if (!differs || n_j < 38L) {
      route_idx <- c(route_idx, idx_j)
      score_idx <- c(score_idx, idx_j)
      n_route[[tm$name]] <- n_j
      n_score[[tm$name]] <- n_j
      next
    }
    if (!is.null(seed)) set.seed(.offset_seed(seed, 29L + i))
    route_u <- .pick(units, ceiling(n_j / 2))
    in_route <- val_unit[keep] %in% route_u
    route_idx <- c(route_idx, idx_j[in_route])
    score_idx <- c(score_idx, idx_j[!in_route])
    n_route[[tm$name]] <- length(route_u)
    n_score[[tm$name]] <- n_j - length(route_u)
  }

  list(route_idx = route_idx, score_idx = score_idx,
       n_route = n_route, n_score = n_score)
}

# S5c (required change 2): resolve which `lambda_fixed` vector a given
# route should use, consulting a `lambda_by_route` attribute when present.
# `.fit_baseline_auto()` / `.fit_baseline_route()` attach this attribute
# (a list with $exact / $per_column, each a full per-column lambda vector
# from the fit that actually produced that route) to the $lambda_per_trait
# they return, precisely so that a later `fit_baseline(..., lambda_fixed =
# bl$lambda_per_trait)` rebuild of a MIXED-route "auto"/`predict_route` fit
# replays each route's OWN lambda values -- not a single merged vector
# that would, for example, pin a per_column-routed discrete trait's lambda
# at 1 inside what would otherwise be a fresh "exact" candidate fit,
# perturbing that fit's Sigma estimate (and therefore every other exact-
# routed trait's mu, through shared cross-trait covariance) relative to
# the original. Falls back to using `lambda_fixed` as-is when the
# attribute is absent (a bare vector, or a single-route fit).
#
#' @noRd
.drop_old_block <- function(lambda_fixed) {
  # The shared lambda of an earlier fit no longer holds once a value was changed by hand.
  if (length(.changed_lambdas(lambda_fixed))) attr(lambda_fixed, "lambda_block") <- NULL
  if (!is.null(attr(lambda_fixed, "as_returned"))) attr(lambda_fixed, "as_returned") <- NULL
  lambda_fixed
}

#' @noRd
.pigauto_lambda_fixed_for_route <- function(lambda_fixed, route) {
  if (is.null(lambda_fixed)) return(lambda_fixed)
  by_route <- attr(lambda_fixed, "lambda_by_route")
  if (!is.null(by_route) && !is.null(by_route[[route]])) {
    out <- by_route[[route]]
    # A value changed by hand counts for both routes. (Vectors of older versions
    # have no record: there, a value that neither route had was changed.)
    changed <- if (!is.null(attr(lambda_fixed, "as_returned"))) .changed_lambdas(lambda_fixed) else
      Filter(function(nm) !any(vapply(by_route, function(v) nm %in% names(v) && isTRUE(v[[nm]] == lambda_fixed[[nm]]), TRUE)),
             intersect(names(lambda_fixed), names(out)))
    for (nm in intersect(changed, names(out))) {
      out[[nm]] <- lambda_fixed[[nm]]
      attr(out, "lambda_block") <- NULL      # (the shared value of the old ones)
    }
    return(out)
  }
  lambda_fixed
}

#' @noRd
.fit_baseline_auto <- function(data, tree, splits, model, graph,
                                multi_obs_aggregation, lambda_mode, lambda_fixed, discrete_lambda,
                                em_iterations, em_tol, em_offdiag, joint_solver,
                                joint_refine_iter, seed = NULL) {
  trait_map   <- data$trait_map
  trait_names <- vapply(trait_map, function(tm) tm$name, character(1))

  no_val <- is.null(splits) || length(splits$val_idx) == 0L
  if (no_val) {
    out <- .fit_baseline_core(
      data = data, tree = tree, splits = splits, model = model, graph = graph,
      multi_obs_aggregation = multi_obs_aggregation, lambda_mode = lambda_mode,
      lambda_fixed = .pigauto_lambda_fixed_for_route(lambda_fixed, "exact"),
      discrete_lambda = discrete_lambda,
      em_iterations = em_iterations,
      em_tol = em_tol, em_offdiag = em_offdiag, joint_solver = joint_solver,
      predict_method = "exact", joint_refine_iter = joint_refine_iter,
      predict_method_explicit = FALSE)
    # No validation cells at all: "auto" cannot compare routes, so every
    # trait is REQUESTED at "exact" (spec: "No splits ... use exact for
    # every trait"). `predict_method_by_trait` keeps the core fit's own
    # actual per-trait outcome (it can still legitimately show
    # "per_column" for a trait whose exact route was not usable, e.g. too
    # large or a singular Sigma -- the exact-fallback machinery already
    # handles that below fit_baseline(), unrelated to "auto").
    out$predict_method_used <- "auto"
    out$score_val_idx <- if (is.null(splits)) integer(0) else splits$val_idx
    out$route_val_n <- stats::setNames(integer(length(trait_names)), trait_names)
    out$score_val_n <- stats::setNames(integer(length(trait_names)), trait_names)
    return(out)
  }

  fit_exact <- .fit_baseline_core(
    data = data, tree = tree, splits = splits, model = model, graph = graph,
    multi_obs_aggregation = multi_obs_aggregation, lambda_mode = lambda_mode,
    lambda_fixed = .pigauto_lambda_fixed_for_route(lambda_fixed, "exact"),
      discrete_lambda = discrete_lambda,
    em_iterations = em_iterations,
    em_tol = em_tol, em_offdiag = em_offdiag, joint_solver = joint_solver,
    predict_method = "exact", joint_refine_iter = joint_refine_iter,
    predict_method_explicit = FALSE)
  fit_pc <- .fit_baseline_core(
    data = data, tree = tree, splits = splits, model = model, graph = graph,
    multi_obs_aggregation = multi_obs_aggregation, lambda_mode = lambda_mode,
    lambda_fixed = .pigauto_lambda_fixed_for_route(lambda_fixed, "per_column"),
      discrete_lambda = discrete_lambda,
    em_iterations = em_iterations,
    em_tol = em_tol, em_offdiag = em_offdiag, joint_solver = joint_solver,
    predict_method = "per_column", joint_refine_iter = joint_refine_iter,
    predict_method_explicit = FALSE)

  # S5c required change 1: choose the route on a RANDOM HALF of each
  # trait's validation cells (`route_idx`); the other half (`score_idx`) is
  # reserved for fit_pigauto()/impute()'s gate calibration + conformal
  # scoring, so those residuals are not post-selected on the same cells
  # that picked the route.
  rsplit <- .pigauto_split_route_score(
    splits$val_idx, nrow(data$X_scaled), trait_map, seed,
    mu_exact = fit_exact$mu, mu_pc = fit_pc$mu,
    unit_of_row = if (isTRUE(data$multi_obs)) data$obs_to_species else NULL)
  splits_route <- splits
  splits_route$val_idx <- rsplit$route_idx
  route <- if (.pigauto_shift_opt("margin") > 0) {
    .pigauto_choose_predict_route(
      data, splits_route, fit_exact, fit_pc,
      margin_se = .pigauto_shift_opt("margin"),
      curve_R = if (.pigauto_shift_opt("guard") && !isTRUE(data$multi_obs)) {
        phylo_cor_matrix(tree)[data$species_names, data$species_names]
      })
  } else {
    .pigauto_choose_predict_route(data, splits_route, fit_exact, fit_pc)
  }

  mu   <- fit_exact$mu
  se   <- fit_exact$se
  path <- fit_exact$path
  lambda_per_trait <- fit_exact$lambda_per_trait
  covariates_used <- fit_exact$covariates_used
  for (tm in trait_map) {
    if (identical(route[[tm$name]], "per_column")) {
      mu[, tm$latent_cols]   <- fit_pc$mu[, tm$latent_cols, drop = FALSE]
      se[, tm$latent_cols]   <- fit_pc$se[, tm$latent_cols, drop = FALSE]
      path[tm$name]          <- fit_pc$path[tm$name]
      lambda_per_trait[tm$latent_cols] <- fit_pc$lambda_per_trait[tm$latent_cols]
      covariates_used[tm$latent_cols] <- fit_pc$covariates_used[tm$latent_cols]
    }
  }
  lb_attr <- attr(fit_exact$lambda_per_trait, "lambda_block")
  if (!is.null(lb_attr)) attr(lambda_per_trait, "lambda_block") <- lb_attr
  attr(lambda_per_trait, "lambda_by_route") <- list(
    exact = fit_exact$lambda_per_trait,
    per_column = fit_pc$lambda_per_trait
  )

  out <- list(mu = mu, se = se, path = path,
              lambda_per_trait = lambda_per_trait,
              lambda_block = fit_exact$lambda_block,
              lambda_mode = fit_exact$lambda_mode,
              discrete_lambda = fit_exact$discrete_lambda,
              predict_method_used = "auto",
              predict_method_by_trait = route,
              score_val_idx = rsplit$score_idx,
              route_val_n = rsplit$n_route,
              score_val_n = rsplit$n_score)
  out$covariates_used <- covariates_used
  out$ordinal_path_chosen <- .ordinal_paths(trait_map, route,
                                            list(exact = fit_exact, per_column = fit_pc))
  out
}

# The path of every ordinal trait, from the fit that its values are taken from.
.ordinal_paths <- function(trait_map, route, fits) {
  out <- character(0)
  for (tm in trait_map) if (tm$type == "ordinal") {
    r <- if (identical(route[[tm$name]], "per_column")) "per_column" else "exact"
    col <- as.character(tm$latent_cols)
    here <- fits[[r]]$ordinal_path_chosen
    if (col %in% names(here)) out[col] <- here[[col]]
  }
  if (length(out)) out
}

#' @noRd
.fit_baseline_route <- function(data, tree, splits, model, graph,
                                 multi_obs_aggregation, lambda_mode, lambda_fixed, discrete_lambda,
                                 em_iterations, em_tol, em_offdiag, joint_solver,
                                 joint_refine_iter, predict_route) {
  trait_map   <- data$trait_map
  trait_names <- vapply(trait_map, function(tm) tm$name, character(1))
  resolved <- stats::setNames(rep("exact", length(trait_names)), trait_names)
  known <- intersect(names(predict_route), trait_names)
  resolved[known] <- predict_route[known]
  # S5c (required change 4): warn once per call on a name that matches no
  # trait in this dataset -- previously silently ignored, so a misspelled
  # trait name gave no feedback at all.
  unknown_names <- setdiff(names(predict_route), trait_names)
  if (length(unknown_names) > 0L) {
    warning(
      "'predict_route' has name(s) that match no trait in this dataset ",
      "(ignored): ", paste(unknown_names, collapse = ", "), call. = FALSE
    )
  }

  needed <- unique(resolved)
  fits <- list()
  for (r in needed) {
    fits[[r]] <- .fit_baseline_core(
      data = data, tree = tree, splits = splits, model = model, graph = graph,
      multi_obs_aggregation = multi_obs_aggregation, lambda_mode = lambda_mode,
      lambda_fixed = .pigauto_lambda_fixed_for_route(lambda_fixed, r),
      discrete_lambda = discrete_lambda,
      em_iterations = em_iterations,
      em_tol = em_tol, em_offdiag = em_offdiag, joint_solver = joint_solver,
      predict_method = r, joint_refine_iter = joint_refine_iter,
      predict_method_explicit = FALSE)
  }

  if (length(needed) == 1L) {
    out <- fits[[needed]]
    out$predict_method_by_trait <- resolved
    out$predict_method_used <- "auto"
    return(out)
  }

  base <- fits[[needed[1]]]
  mu   <- base$mu
  se   <- base$se
  path <- base$path
  lambda_per_trait <- base$lambda_per_trait
  covariates_used <- base$covariates_used
  for (tm in trait_map) {
    r <- resolved[[tm$name]]
    f <- fits[[r]]
    mu[, tm$latent_cols] <- f$mu[, tm$latent_cols, drop = FALSE]
    se[, tm$latent_cols] <- f$se[, tm$latent_cols, drop = FALSE]
    path[tm$name] <- f$path[tm$name]
    lambda_per_trait[tm$latent_cols] <- f$lambda_per_trait[tm$latent_cols]
    covariates_used[tm$latent_cols] <- f$covariates_used[tm$latent_cols]
  }
  lb_attr <- attr(base$lambda_per_trait, "lambda_block")
  if (!is.null(lb_attr)) attr(lambda_per_trait, "lambda_block") <- lb_attr
  attr(lambda_per_trait, "lambda_by_route") <- lapply(fits, function(f) f$lambda_per_trait)

  out <- list(mu = mu, se = se, path = path,
              lambda_per_trait = lambda_per_trait,
              lambda_block = base$lambda_block,
              lambda_mode = base$lambda_mode,
              discrete_lambda = base$discrete_lambda,
              predict_method_used = "auto",
              predict_method_by_trait = resolved)
  out$covariates_used <- covariates_used
  out$ordinal_path_chosen <- .ordinal_paths(trait_map, resolved, fits)
  out
}
