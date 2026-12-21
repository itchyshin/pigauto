# Reader-facing documents audit (personal-writing mode), 2026-12-21

> **Coordinator corrections (21 December 2026), read before the findings.**
>
> 1. Findings X1 and M1 say "no 0.12.0 exists". That is wrong as written.
>    A GitHub release "Pigauto 0.12.0" (tag `v0.12.0`, commit `511f99b3`) exists
>    and is marked Latest, but it sits on `codex/pigauto-012-rc` and is not an
>    ancestor of main, whose `DESCRIPTION` says 0.11.2.9000 (`consistency.md`,
>    V2). The two tutorial sentences are therefore consistent with the release
>    and inconsistent with main. Which one changes is the owner's decision.
> 2. None of the findings below has been applied. Every document audited here
>    is already edited by an open draft pull request: #346 touches the README,
>    the site index and all ten vignettes; #358 touches five vignettes and the
>    site index; #354 touches `NEWS.md`. Editing them in this lane would
>    collide with those lanes, so this file is the hand-over to their owners.
> 3. Finding R2 (the README's first example passes `species_col` on a
>    one-row-per-species table) was re-read on main at `README.md:106-109` and
>    stands. Neither #346 nor #358 changes those lines.


Scope: README.md, pkgdown/index.md, NEWS.md (top two sections), ten vignettes. Checkout `df5547a3` (origin/main), DESCRIPTION Version 0.11.2.9000. Read-only; no R tests, checks or renders were run.

**Method.** (a) Every `pigauto` call in every R chunk was parsed statically (R `parse()` only) and its argument names compared with the function formals in `R/*.R`; no unknown argument or unknown exported function was found. Prose claims were then checked by hand against `R/*.R`, `NAMESPACE`, `DESCRIPTION`, `NEWS.md`, and (for the Sparse Joint preview) `git show origin/codex/sparse-joint-preview` (DESCRIPTION 0.11.2.9001; `engine = c("classic","sparse_joint","auto")` at `R/impute.R:553`, `R/multi_impute.R:689`). (b) Alt text, headings, link text, jargon, long sentences checked by grep and reading. (c) Structure read page by page. (d) Voice judged against `~/shinichi-brain/memory/VOICE.md` (rules cited as "VOICE: Mechanics / Avoid / Do / Core voice / How he thinks") and `protocols/writing-naturalness.md` (repetitive scaffolding, unnecessary signposting, generic abstraction). This is an editorial judgment, not an authorship test; style score is NOTASSESSED (no formal assessment record produced).

Severity: **wrong** = factually or mechanically incorrect; **unclear** = misleading or contradictory for a reader; **polish** = improvement.

**Things that checked out (no finding):** the GNN is described as "not a statistical residual" wherever it is discussed (`gnn-architecture.Rmd:446`, `:842`); binary/categorical `se` is consistently called an uncertainty score, never a Gaussian SE (README, mixed-types, gnn-architecture, common-pitfalls); `impute()` default engine Classic and `gnn = FALSE` default are stated correctly everywhere; all internal anchors I checked resolve to real headings; all images and `fig.alt` chunks have alt text; no `[here]`/`[this]` link text; no em dashes except in gnn-architecture (see A6).

---

## README.md

| ID | file:line | axis | quote | problem and evidence | proposed fix | severity |
|---|---|---|---|---|---|---|
| R1 | README.md:25 (also 153, 165) | a | "requires pigauto 0.11.1 or later" | The same README documents `cross_validate(holdout = "species"/"clade")` (L153; added in 0.11.2, NEWS.md:26-28) and `multi_impute(draws_method = "auto")` that "stops" instead of falling back (L165-168; NEWS.md:14-16 in 0.11.2.9000; `multiple-imputation.Rmd:771` says CRAN 0.11.1 falls back to conformal draws). A reader on CRAN 0.11.1 following L133 gets the old fallback behaviour. DESCRIPTION is 0.11.2.9000. | "Use pigauto 0.11.2 or later; `multi_impute()` routing described below needs the development version." (state per-feature minimums once.) | wrong |
| R2 | README.md:106, 109 | a | `check_pigauto(traits, tree, species_col = "Species_Key")` | The headline example passes `species_col` on a one-row-per-species table. `multi_obs` is TRUE "whenever species_col is supplied" (`R/preprocess_traits.R:200`, `:291`), so it takes the repeated-observation path, where numeric SEs are `NA` (NEWS.md:9-12) and posterior `auto` is unavailable (README:165-168 requires `species_col = NULL`). The README itself says one-row-per-species data need no `species_col` (L127-131), and `getting-started.Rmd:50-51` uses row names. | Set row names to `Species_Key` in "Start here" and drop `species_col`, as getting-started does. | unclear (high impact: first example every reader runs) |
| R3 | README.md:354-356 | a | `check$species$matched    # in both data and tree` | `matched`, `data_only`, `tree_only` are lists with `names`, `examples`, `count`, `consequence` (`R/check_pigauto.R:234-236`), not name vectors. Printing gives a list. | Use `check$species$data_only$names` etc. | unclear |
| R4 | README.md:165, 171 | a | "For Classic in the GitHub release and development build" | "Classic" is never defined in the README (first use), and the page names "GitHub release", "development build", "downloadable Sparse Joint prerelease" and "newer experimental REML methods" without saying which is which or how to tell. Build distinction is the weak point across the docs (see M2). | One sentence near Installation: "Classic is the default engine. A separate Sparse Joint preview (0.11.2.9001) is described in the large-tree article." | unclear |
| R5 | README.md:130, 171 | b | "[MI guide]" / "experimental REML methods" | "MI" and "REML" are used before definition; "posterior route", "plug-in setting" (L176-178) are package-internal terms. | Spell out "multiple imputation (MI)" at first use; drop REML here. | polish |
| R6 | README.md:46, 340 | b | "### How pigauto works" | H3 sits under H2 "Installation"; "When data and tree species names do not match" (H3, L340) sits under "Example Imputations with Different Traits" though it is not a trait example. No heading is skipped. | Promote "How pigauto works" to H2; move the name-matching section under "Start here". | polish |
| R7 | README.md:17-92 | c | (structure) | Opening paragraph says what pigauto does but not what the reader will be able to do or need. The first runnable example is at L93, after install and a five-step explainer (L46-87). | Put a 6-line example directly after the opening paragraph; move "How pigauto works" below it. | polish |
| R8 | README.md:93-480 | c | (structure) | 491 lines / 3,384 words. The README carries a function table, six trait-declaration recipes, tree-matching help, MI caveats and diagnostic-route fencing that overlap `mixed-types.Rmd`, `common-pitfalls.Rmd` and `multiple-imputation.Rmd`. Legacy `n_imputations` (L160) and diagnostic draws (L156-185) sit in the main flow. The pkgdown index is 31 lines, so the two entry pages disagree on how much a landing page should say. | Keep Install, Start here, the function table, and "More help" in the README; move trait recipes and inference caveats to the vignettes. | unclear |
| R9 | README.md:367-376, 395-404 | d | "None passed. These results do not validate that route for downstream inference." | Stacked hedging and a repeated "does not establish / has not been established" refrain (README 3×, multiple-imputation 8×, gnn-architecture 7×). VOICE "Avoid": "Hedging stacked on hedging"; "Do": name the limitation once, early, sized to the evidence. The content is right; the repetition reads as scaffolding (writing-naturalness: "unnecessary signposting"). | State the limit once in the callout and link; delete repeats in later paragraphs. | polish |
| R10 | README.md:342, 367 | d | "The trait table and the tree usually come from different sources, so…" | Sentences of 53-55 words (also L307, 49 words). VOICE: "Prefer the short, true word"; Precise > Clear > Brief. | Split at "so" and at the colon. | polish |

**Overall: needs restructuring.** The science and caveats are careful and the function table is useful, but R1 and R2 mislead on the first screen, and the page is doing the work of four vignettes.

---

## pkgdown/index.md

| ID | file:line | axis | quote | problem | fix | severity |
|---|---|---|---|---|---|---|
| P1 | pkgdown/index.md:1-31 | c | (structure) | No install line, version, or code on the landing page; the reader must follow a link to learn how to start. Otherwise the page leads with the right workflow (single missing value) and ends with limits. | Add `pak::pak("itchyshin/pigauto")` or the CRAN line and a one-line `impute()` call. | polish |
| P2 | pkgdown/index.md:5 | b | "uses the Classic phylogenetic baseline" | "Classic" is undefined here and the preview build is not mentioned until the last bullet block. | "Classic (the default engine)". | polish |
| P3 | pkgdown/index.md:3 | d | "Pigauto fills missing species trait values" | Capitalised "Pigauto" at sentence start; README uses lower-case `pigauto` and inconsistently the articles use "Pigauto" (getting-started:16, large-tree:20). Pick one. | Use `pigauto` (package names are lower-case in R prose). | polish |

**Overall: ready** (small edits P1-P3).

---

## NEWS.md (top two sections: 0.11.2.9000, 0.11.2)

| ID | file:line | axis | quote | problem | fix | severity |
|---|---|---|---|---|---|---|
| N1 | NEWS.md:1-9 | a | "`plot(pred, data = )` now matches observed values" | Verified: `plot.pigauto_pred(..., species_col = NULL)` exists (`R/plot.R:352`) and `options(pigauto.device)` is read at `R/utils_torch.R:5`. The entry has no sign of the Sparse Joint preview (0.11.2.9001), so a NEWS reader cannot tell where `engine` arrived. | One line: "Sparse Joint preview: see the large-tree article; not in this version." | polish |
| N2 | NEWS.md:3 | b | "`plot(pred, data = )`" | Dangling empty argument reads as a typo. | "`plot(pred, data = traits)`". | polish |
| N3 | NEWS.md:16 | d | "Printed results explain the limitation (#315)." | Issue number with no link; reader cannot follow it. | Link or drop. | polish |
| N4 | NEWS.md:26-35 | c | "tolerate small numerical differences across BLAS" | 0.11.2 entry is developer-facing (BLAS/MKL test tolerance) under a user heading. | Move to "Internal" or delete. | polish |

**Overall: ready.**

---

## vignettes/getting-started.Rmd

| ID | file:line | axis | quote | problem | fix | severity |
|---|---|---|---|---|---|---|
| G1 | getting-started.Rmd:129 | a | "The hidden measurement falls inside this interval." | Hard-coded outcome next to a computed interval (L126 uses inline R). If the calibration or seed behaviour changes, this sentence goes stale silently. | Compute it inline: `r measured_mass >= interval$lower_g & ...`. | unclear |
| G2 | getting-started.Rmd:100 | a | "The optional plotting code uses `ggplot2`." | `ggplot2` is in DESCRIPTION Imports, so it is not optional for an installed pigauto. | "The plot uses ggplot2, which pigauto installs." | polish |
| G3 | getting-started.Rmd:183 | c | "[Use repeated measurements per species](gnn-architecture.html#run-and-check-your-own-data)" | The target section is the baseline-vs-GNN comparison with one sentence on `species_col`; the link text promises a repeated-measurements tutorial. | Link to README "Repeated species observations" or retitle the link. | unclear |
| G4 | getting-started.Rmd:10-16 | c | "Try it with the bird data and tree bundled with pigauto." | Good opener (question, then task). It does not say what the reader needs (R, 0.11.1+) until L16, and does not say what they will be able to do afterwards. | Add: "By the end you will have filled one hidden body mass and read its 95% interval." | polish |
| G5 | getting-started.Rmd:16 | d | "Use Pigauto 0.11.1 or later." | Capital P; see P3. Voice otherwise matches VOICE well: short sentences, concrete example, no em dashes, no hype. | `pigauto`. | polish |

**Overall: ready** (small edits). This is the model page for the rest.

---

## vignettes/mixed-types.Rmd

| ID | file:line | axis | quote | problem | fix | severity |
|---|---|---|---|---|---|---|
| X1 | mixed-types.Rmd:43-46 | a | "added in Pigauto 0.12.0" | No 0.12.0 exists: DESCRIPTION 0.11.2.9000; preview branch 0.11.2.9001. `discrete_lambda` arrived in 0.11.0 (NEWS.md "New defaults: discrete traits get their own λ", exists at `R/fit_pigauto.R:231`, `:403`). The same sentence says the example needs "the development build", but getting-started (L16-36) says 0.11.1+ suffices and every call in the chunk exists on CRAN 0.11.1. | Delete the version sentence; say "needs pigauto 0.11.1 or later". | wrong |
| X2 | mixed-types.Rmd:315-325 | a | "**CRAN 0.11.0:** use `evaluate(fit)` for held-out scores." | Stale bold caveat for a version the page's own install guidance excludes; it also splits the sentence "Use `evaluation = TRUE`…" from its code chunk. | Remove or fold into one sentence. | polish |
| X3 | mixed-types.Rmd:357-384 | a | "The checked run returned a slope of **0.47**" | Numbers come from an `eval=FALSE` chunk, so the site cannot reproduce them; "checked run" has no provenance. | "A stored run gave…" and name the seed (the chunk uses `set.seed(51)`, `seed = 1L`). | unclear |
| X4 | mixed-types.Rmd:180-216 | b | "Gray cells were already missing." | Four states are separated by fill colour only (#d9ece6, #e4ac4e, #376da0, #b9bdc4), with the text naming gray. Alt text is present, but no pattern or label supports colour-blind readers; the pale green and grey are near in lightness. | Add cell labels ("Tr/V/Te/NA") or distinct patterns. | polish |
| X5 | mixed-types.Rmd:61, 249 | b | "centred log-ratio (CLR)"; "Pagel's lambda" | CLR and Pagel's lambda are used before any definition (lambda first appears L249 without gloss). | One-clause gloss at first use. | polish |
| X6 | mixed-types.Rmd:119-340 | c | (structure) | The recommended path is `impute()` (L27), but about 60% of the page teaches the lower-level pipeline (`preprocess_traits` → `make_missing_splits` → `fit_baseline` → `fit_pigauto` → `predict`). The only fence is one sentence at L48. | Collapse the pipeline under a "Lower-level steps (optional)" heading or `<details>`. | unclear |
| X7 | mixed-types.Rmd:19-118 | c | (structure) | First runnable `impute()` is at L119, after the type table and two caveat paragraphs. | Put the 8-line `impute()` example first, then the table. | polish |
| X8 | mixed-types.Rmd:89 | d | "Validation evidence is described separately." | Filler pointer with no link. | Link to validation-results or delete. | polish |

**Overall: needs small edits** (fix X1, X2; decide on X6). The prose is clear and the type table is the best reference in the set.

---

## vignettes/multiple-imputation.Rmd

Global `eval = FALSE` (L14): no chunk runs; all numbers are stored output.

| ID | file:line | axis | quote | problem | fix | severity |
|---|---|---|---|---|---|---|
| M1 | multiple-imputation.Rmd:252 | a | "Classic in GitHub 0.12.0 and this site's development Reference." | No 0.12.0 anywhere (DESCRIPTION 0.11.2.9000; preview 0.11.2.9001). Contradicts L28 ("checked with Pigauto 0.11.1") and README L25. | "Classic in the development version (0.11.2.9000)". | wrong |
| M2 | multiple-imputation.Rmd:247-285 | a | "The two Sparse Joint builds have different capabilities." | The list names three or four builds (Classic dev, "downloadable prerelease", "development branch", CRAN 0.11.1 at L254) while saying "two". The prerelease tag `v0.11.2.9001-sparse-joint-refresh` and the branch both report 0.11.2.9001 (`large-tree-imputation.Rmd:110`, `:163`), so `packageVersion()` (L249) cannot tell the reader which they have. The REML draw methods (`fit_once`, `reml_profile`, `reml_bootstrap`) exist only on the branch (`origin/codex/sparse-joint-preview:R/impute.R:558`), not in this checkout's `R/multi_impute.R`. | One table: build, version string, install route, `engine` values, `draws_method` values; add a one-line check (`"auto" %in% eval(formals(pigauto::impute)$engine)`). | unclear (high) |
| M3 | multiple-imputation.Rmd:36-40 | a | "for when automatic Classic REML profile is available" | Garbled; "Classic REML profile" is not a defined route. | "for when `draws_method = "auto"` selects REML profile". | unclear |
| M4 | multiple-imputation.Rmd:28, 159, 194 | a | "checked with Pigauto 0.11.1" / "at Pigauto commit `85cd852e`" | Three provenance schemes (version, commit, commit) for numbers on one page; the version claim conflicts with the later "current Classic release" text (L771-773). | Name one build and date for all stored numbers. | unclear |
| M5 | multiple-imputation.Rmd:343-358 | b | "half-Cauchy priors… LKJ(1) prior… inverse-Wishart" | Prior jargon, R-hat/ESS and "separation prior" appear in a tutorial page without definition. | Move to an "Sampler details" `<details>` or to the reference. | polish |
| M6 | multiple-imputation.Rmd:450 | b | "median 616 s, Totoro server" | Totoro is an internal lab machine; unexplained for readers (also validation-results:238, large-tree:374, :703). | "one core of a lab server". | polish |
| M7 | multiple-imputation.Rmd:202-205 | b | "The green points below… The orange point and line" | Points are separated in the prose by colour names only; red-green pair. The PNG alt (L207) does not give the position cue (pooled estimate on a separate bottom row is only in the alt). | Say "the pooled estimate sits on the bottom row". | polish |
| M8 | multiple-imputation.Rmd:45-85 | c | (structure) | Validation caveats (L45-56, 77-85) come before the first example (L115). The reader is told "none of 44 rows supported" before seeing the workflow; the caveat is repeated at L243, L315-325, L370, L560. | One caveat box before the example; link from the later spots. | polish |
| M9 | multiple-imputation.Rmd:769-822 | c | (structure) | Ends with "Older scripts" and References; no "what to read next". Older diagnostic path is properly fenced in `<details>` (good). | Add 2 links. | polish |
| M10 | multiple-imputation.Rmd:159-163, 194-197 | d | "In a run at Pigauto commit `85cd852e`, the point estimate was…" | Log-style provenance in running prose (commit hashes, "All 600 fits passed"). Reads as machine output, not as the reader-facing explanation VOICE asks for ("an example a reader can picture"). | Say what the example shows; put hash in a figure caption. | polish |
| M11 | multiple-imputation.Rmd:424 | d | "issue #315" | Internal issue number as the only context for a model class. | Describe the case in a clause. | polish |

**Overall: needs restructuring** (M1-M3: one build table, one caveat box). The statistics are careful; the build story is where a new reader gets lost.

---

## vignettes/tree-uncertainty.Rmd

| ID | file:line | axis | quote | problem | fix | severity |
|---|---|---|---|---|---|---|
| T1 | tree-uncertainty.Rmd:19-21, 126 | a | "In a verified run with `seed = 2026`" | Setup chunk gates `eval` on torch being installed, but the whole workflow is `gnn = FALSE` and every code chunk is `eval = FALSE` anyway; "verified" has no provenance and the RMSE 35.3 / MAE 15.9 / 67 s cannot be rebuilt. | Remove the torch gate; say "stored run, 2026-xx, build x". | unclear |
| T2 | tree-uncertainty.Rmd:215-218 | a | "returns a deterministic prediction for each tree" | Default `draws_method` is `c("mc_dropout","conformal")` (`R/multi_impute_trees.R:334`), so `"mc_dropout"` is correct; whether it is deterministic at `gnn = FALSE, m_per_tree = 1` I could not confirm from the docs alone: UNVERIFIED. The following link points to REML methods that exist only on the preview branch, with no build label. | Verify; add "(preview build only)" to the link. | unclear |
| T3 | tree-uncertainty.Rmd:333 | b | "predicted species effect (BLUP or conditional mode), or latent loading" | BLUP and "latent loading" undefined for an ecologist reader. | Gloss or drop. | polish |
| T4 | tree-uncertainty.Rmd:278-299 | b | "These tree-level spreads do not show whether tree topology alone…" | One paragraph (about 190 words) carries three topics: `m_per_tree > 1`, a CRAN-vs-dev conformal fallback, and the worked NA examples. | Split into three. | polish |
| T5 | tree-uncertainty.Rmd:141-261 | c | (structure) | Runnable code starts at L172 after ~120 lines of scope and an "adapt this" list. Ends with References, no next link. | Put the Stage 1-3 code first; add "Next: multiple imputation". | polish |
| T6 | tree-uncertainty.Rmd:26-45, 152 | d | "Do not report it as any of those quantities." | Opening is a negation block (3 paragraphs say what the spread is not) before saying what the reader gets; "Pigauto aligns" (L152) capital. VOICE: lead with the question and the stakes. | Lead with the question (L26 is good), cut the second paragraph. | polish |

**Overall: needs small edits.** Clear, honest scope; code is the right size.

---

## vignettes/visualisation.Rmd

| ID | file:line | axis | quote | problem | fix | severity |
|---|---|---|---|---|---|---|
| V1 | visualisation.Rmd:97, 111 | a | "All measured masses sit outside the intervals." | Data-dependent result is baked into `fig.alt` and prose; the chunk is live (`eval` default TRUE), so a changed fit makes the alt text false. | Compute the count into the text; keep alt generic. | unclear |
| V2 | visualisation.Rmd:10-62 | b | (headings) | No heading before L64; the whole missingness half sits under the title. | Add "## See where the gaps are". | polish |
| V3 | visualisation.Rmd:50-62 | b | (figures) | `plot_missingness()` draws observed/missing as #eeeeee vs #397a9b (`R/plot_missingness.R:73-76`), distinguished by colour only; light grey on white has low contrast. Alt text and a legend exist. | Mention the legend in the text; consider a darker observed colour. | polish |
| V4 | visualisation.Rmd:199-203 | b | "zRMSE" | Table cells run to 150+ characters; "zRMSE" is introduced in a table cell, not in prose. | Define in the sentence above. | polish |
| V5 | visualisation.Rmd:75-110 | c | (structure) | getting-started L185 sends readers here to "visualise your results", but the only imputation plot is hand-built `ggplot2`. The package exports `plot.pigauto_pred(type = "intervals")` (`R/plot.R:352`), `plot_uncertainty()`, `calibration_df()`, `confusion_matrix()`, none of which appear. | Show `plot(result$prediction, ...)` first; keep the ggplot as optional. | unclear |
| V6 | visualisation.Rmd:166-220 | c | (structure) | "Checking prediction accuracy" and "Reading the prediction metrics" repeat `evaluate(result$fit)` twice (L171, L179); page then ends mid-topic on draws with no next link. | Merge the two sections; add next steps. | polish |

**Overall: needs small edits.** Opening question is on-voice; V5 is the substantive gap.

---

## vignettes/common-pitfalls.Rmd

| ID | file:line | axis | quote | problem | fix | severity |
|---|---|---|---|---|---|---|
| C1 | common-pitfalls.Rmd:290-291 | a | "If your Pigauto install does not export `trait_signal()`" | `trait_signal` is exported (`NAMESPACE:60`); the conditional is stale. | Remove, or say "needs the phylolm package". | polish |
| C2 | common-pitfalls.Rmd:233-244 | a | "**Fix.** First treat the closed gate as the calibration result" | Pitfall 3's Fix has no code; it points to another page. The other four pitfalls give runnable fixes. | Add the 6-line paired `cross_validate()` call. | unclear |
| C3 | common-pitfalls.Rmd:186-200 | b | "`r_cal_gnn` ≈ 0" | `r_cal_gnn`, "gate", "safety_floor" appear before any gloss (gloss is at L229-231, after use). | Move the gloss up. | polish |
| C4 | common-pitfalls.Rmd:257 | b | "### Repeated observations, seeds and interval widths" | Off-template H3 inside Pitfall 3, unrelated to the gate. | Make it Pitfall 6. | polish |
| C5 | common-pitfalls.Rmd:390-392 | c | (structure) | Ends at Pitfall 5 "See also"; no "what to read next". Opening (L19-27) states the template well. | Add two links. | polish |
| C6 | common-pitfalls.Rmd:22, 33 | d | "the surprising output, in user voice" | Meta language about the doc's own template; an HTML comment `slop-ok: …` (L33) leaks a lint marker into the source. | Drop the meta phrases. | polish |
| C7 | common-pitfalls.Rmd:114-121 | d | "At default settings (`n_imputations = 1L`…" | 54-word sentence. | Split. | polish |

**Overall: needs small edits.** Good, direct FAQ voice ("Why this happens").

---

## vignettes/gnn-architecture.Rmd

| ID | file:line | axis | quote | problem | fix | severity |
|---|---|---|---|---|---|---|
| A1 | gnn-architecture.Rmd:130 | a | "compares Classic and the GNN on the same test folds" | Elsewhere "Classic" is the engine (which can include the GNN). Here it means "baseline-only". Code compares `gnn = FALSE` vs `gnn = TRUE` (L171-174). | "compares the baseline-only fit and the GNN". | unclear |
| A2 | gnn-architecture.Rmd:142, 200 | b | absolute `https://itchyshin.github.io/pigauto/reference/…` | Absolute site URLs mixed with relative links; break in local builds and versioned sites. | Use `../reference/…`. | polish |
| A3 | gnn-architecture.Rmd:525-531 | b | "uses a learned per-column neural gate:" | Colon introduces a paragraph, not the equation that follows 6 lines later. | Reorder. | polish |
| A4 | gnn-architecture.Rmd:788-796 | b | "Predictions from the production refit use a procedure trained on…" | 60-word sentence; the conformal technical paragraph (L784-800) says the 1-18/≥19 rule twice. | Split; delete the duplicate. | polish |
| A5 | gnn-architecture.Rmd:16-17, 216-860 | c | (structure) | Page opens as a tutorial (question, route, runnable comparison L89-184: good) then becomes a reference. The fence ("The full technical map…follows") is present. Ends with a code-map table and references, no next link. | Add a "Next" line. | polish |
| A6 | gnn-architecture.Rmd:414, 415, 453, 457, 724 | d | "threshold-joint fits — class" | Five em dashes. VOICE Mechanics (hard rule): never use the em-dash in text written in his voice; use parentheses, comma, colon or a full stop. | Replace with parentheses/colon. | polish (hard rule) |
| A7 | gnn-architecture.Rmd (9 places) | d | "The GNN is off by default." | The "off by default / gnn = FALSE" reminder appears about 9 times. writing-naturalness: repetitive scaffolding. | Keep L27 and L110; cut the rest. | polish |

**Overall: needs small edits.** Residual-vs-delta wording is correct (L446-448); the worked example (L105-113) is on-voice (idea + arithmetic).

---

## vignettes/validation-results.Rmd

| ID | file:line | axis | quote | problem | fix | severity |
|---|---|---|---|---|---|---|
| VR1 | validation-results.Rmd:51, 340 | a | "reported 3,554 passes" / "reported 3,272 passes" | Two different test tallies (different runs) with different warning counts, 17 lines apart in the same article. Explained only by context. | Say which run each is, or keep one. | unclear |
| VR2 | validation-results.Rmd:98, 115-117, 238 | b | "Holm-adjusted paired tests and Bonferroni intervals"; "On Totoro" | Holm, Bonferroni, "gate" and Totoro are not glossed for an ecologist. | One clause each. | polish |
| VR3 | validation-results.Rmd:344-361 | c | (structure) | Ends on commit hashes and links; no "what this means for what you do next". The opening quick guide (L23-34) is good: it leads with the reader's questions. | Add a 3-line "What to do" close. | polish |
| VR4 | validation-results.Rmd:204, 335-361 | d | "`7275f725e4f121f426290768144d2942d7e1ae9a`" | Full commit hashes and SHA-256 strings in reader prose; "Package-check scope" is a release-engineering record. | Move to the dev-log; keep one link. | polish |
| VR5 | validation-results.Rmd:80-86, 131-134, 176-179 | d | "They do not guarantee coverage for a new dataset" | Each section ends with a not-establish sentence; same pattern as R9. | Keep the top-level statement; cut repeats. | polish |

**Overall: needs small edits.**

---

## vignettes/articles/large-tree-imputation.Rmd

Build distinction is stated clearly at L10-11 ("regular package release does not include this engine"); the problems are inside the preview builds.

| ID | file:line | axis | quote | problem | fix | severity |
|---|---|---|---|---|---|---|
| L1 | large-tree-imputation.Rmd:16-31, 110, 163 | a | `stopifnot(version == "0.11.2.9001")` | The downloadable prerelease (tag `v0.11.2.9001-sparse-joint-refresh`), the pinned source `c61940ac…` (which adds `engine = "auto"`) and the branch HEAD all report 0.11.2.9001. L30-31 says the prerelease "predates automatic routing", but the smoke test cannot tell them apart, and the section-1 example silently fails on the prerelease. | Add a feature check: `stopifnot("auto" %in% eval(formals(pigauto::impute)$engine))` in the auto section. | unclear |
| L2 | large-tree-imputation.Rmd:12-14 | a | "figures from the prerelease are included as images so pkgdown can build" | Build-system note for maintainers in reader text. | Move to an HTML comment. | polish |
| L3 | large-tree-imputation.Rmd:275 | a | "57 of the 60 hidden values would be exactly 95% coverage." | Ungrammatical; reads as a broken sentence. | "57 of 60 hidden values is 95% coverage." | polish |
| L4 | large-tree-imputation.Rmd:56-58 | b | "The orange dashed line… the green dashed line" | Two dashed lines, same linetype, separated only by colour (red-green pair). The PNG alt (L81) omits which is which. | Use different linetypes; name them in the alt. | unclear |
| L5 | large-tree-imputation.Rmd:374, 384, 703, 713 | b | "Totoro", "Kohaku", "(ef8d9ef1)" | Lab host names and a bare commit hash without a link or gloss. | "a lab server"; link the commit. | polish |
| L6 | large-tree-imputation.Rmd:10-20, 473-484 | c | (structure) | Opens with build logistics rather than what the reader can do; ends with reproducibility, no next link. Minimal runnable example is early (L46-70) and the preview is clearly labelled experimental: good. | Open with "You will fit a 1,000-tip tree in seconds…" | polish |
| L7 | large-tree-imputation.Rmd:594 | d | "For the 1,000-tip clades, coverage rose from 92.7% to 94.8% and mean…" | 47-word sentence joining three results with "and". Otherwise the article's "we simulated…" voice and plain asides ("If you have used mice, the steps will be familiar") match VOICE. | Split into two. | polish |

UNVERIFIED: `posterior_control = list(cores = 4L)` (L199) and `refresh_every` (L160) exist on the branch (`refresh_every` confirmed in `R/sparse_mi.R`; `cores` not confirmed inside `posterior_control`).

**Overall: needs small edits.** L1 and L4 matter most.

---

## vignettes/articles/simulation-study.Rmd

| ID | file:line | axis | quote | problem | fix | severity |
|---|---|---|---|---|---|---|
| S1 | simulation-study.Rmd:123 | a | "Monte Carlo standard errors are in the accompanying csv and on every figure." | The file contains no figure chunk (grep for `plot`, `ggplot`, `png`: none). Every result is a table. | "…in the accompanying csv." | wrong |
| S2 | simulation-study.Rmd:36-38, 48-51; `_pkgdown.yml` | a | "excluded from the 0.11.0 package build and public site" | The page still renders a "placeholder" block when `summary.csv` is not found (L18-29: `system.file("simstudy")` is empty because `inst/simstudy` does not exist; falls back to `../../script/campaign_sim_results`, which exists in the repo but `script/` is build-ignored). `_pkgdown.yml` does not list the article, and I found no exclusion rule; whether it reaches the public site is UNVERIFIED. | Decide: publish (and ship the csv in `inst/simstudy`) or retire; fix the banner either way. | unclear |
| S3 | simulation-study.Rmd:316 | a | "pigauto with the GNN off does not take covariates" | Conflicts with README:330-335 and gnn-architecture:354-359 (a per-column numeric BM fit can use covariates). Page is marked historical but not at this line. | Add "in this campaign". | polish |
| S4 | simulation-study.Rmd:165-171, 265, 314 | b | "At lambda = 1 it errors with singular mixed-model equations on 53%…" | Three sentences of 52-60 words. | Split. | polish |
| S5 | simulation-study.Rmd:1-51, 299-315 | c | (structure) | Result-style page, no runnable code (acceptable); but the title promises "Four ways" while the status block says historical, placeholder-possible, and not on the site. No next link. | Resolve S2 first. | unclear |

Voice note (positive): this page is the closest to VOICE in the set: states the main result in one plain sentence ("The ranking is not stable… that is the main result rather than a complication"), concedes before disagreeing, pairs numbers with meaning, zero em dashes.

**Overall: needs restructuring** (status decision), then small edits.

---

## Counts

Findings per document and axis (a wrong/unclear/polish counted together).

| Document | a | b | c | d | total | of which wrong |
|---|---|---|---|---|---|---|
| README.md | 4 | 2 | 2 | 2 | 10 | 1 |
| pkgdown/index.md | 0 | 1 | 1 | 1 | 3 | 0 |
| NEWS.md | 1 | 1 | 1 | 1 | 4 | 0 |
| getting-started | 2 | 0 | 2 | 1 | 5 | 0 |
| mixed-types | 3 | 2 | 2 | 1 | 8 | 1 |
| multiple-imputation | 4 | 3 | 2 | 2 | 11 | 1 |
| tree-uncertainty | 2 | 2 | 1 | 1 | 6 | 0 |
| visualisation | 1 | 3 | 2 | 0 | 6 | 0 |
| common-pitfalls | 2 | 2 | 1 | 2 | 7 | 0 |
| gnn-architecture | 1 | 3 | 1 | 2 | 7 | 0 |
| validation-results | 1 | 1 | 1 | 2 | 5 | 0 |
| large-tree-imputation | 3 | 2 | 1 | 1 | 7 | 0 |
| simulation-study | 3 | 1 | 1 | 0 | 5 | 1 |

(Axis-d count for visualisation is 0 as written; V6's repeat is filed under c.)

## Overall judgments

- **README.md:** needs restructuring. The first example opts into the repeated-observation path (R2) and the minimum version is too low for features it documents (R1); the page also duplicates four vignettes.
- **pkgdown/index.md:** ready; add one install line.
- **NEWS.md:** ready.
- **getting-started:** ready. Best on voice and structure; fix the stale hard-coded sentence (G1) and the mislabelled link (G3).
- **mixed-types:** needs small edits. Remove the false "0.12.0" and stale CRAN 0.11.0 block; consider fencing the lower-level pipeline.
- **multiple-imputation:** needs restructuring. One build table, one caveat box, remove "0.12.0", define "Classic REML profile".
- **tree-uncertainty:** needs small edits. Move the code earlier; fix the "verified run" provenance.
- **visualisation:** needs small edits. Use the package's own `plot()` and uncertainty helpers; add a heading for the first half.
- **common-pitfalls:** needs small edits. Add code to Pitfall 3's fix.
- **gnn-architecture:** needs small edits. Remove five em dashes, trim repeated "off by default", fix "Classic and the GNN".
- **validation-results:** needs small edits. Gloss Holm/Bonferroni/Totoro; reconcile the two test tallies; move hashes out.
- **large-tree-imputation:** needs small edits. Add a feature check that separates the two 0.11.2.9001 builds; fix the colour-only line description.
- **simulation-study:** needs restructuring. Decide whether it is published; fix the false "every figure" claim.
