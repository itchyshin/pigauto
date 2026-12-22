# Tutorial plan for pigauto

21 December 2026. Five readers went through every tutorial page: Pat (a new PhD student), Florence
(figures and accessibility), Rose (claims), and two planners, one for the reader's route and one for
the content. This is the single plan drawn from their reports and from checks made since.

## What is wrong now

The pages are good one by one. The set is the problem.

1. There is no route through it. A new user cannot tell which page to read next, which version they
   need, or how long a run will take.
2. The question people care about most, "how well does this fill *my* gaps?", is spread over six to
   eight pages and has no page of its own.
3. Several pages do two to four jobs each: multiple imputation, mixed types, visualisation, the
   neural network page and large trees.
4. Common tasks have no tutorial: covariates, repeated measurements, planning what to measure, and
   going from a table to a paragraph in the Methods.
5. R prints lines that no page explains ("Calibrated gates: mass=0", "Conformal scores"), and six menu
   labels differ from the titles of their pages.
6. In places the tutorials were kinder to pigauto than our own evidence. These are fixed already
   (see the last section).

## The forest: the menu

New pages are in bold. "Split" means the text already exists and moves.

| Group | Page | Question it answers |
|---|---|---|
| Start | **Overview** | Is pigauto for me, and which page do I need? |
| | Getting started | How do I fill my first gap? |
| | Trait types (mixed types, first half) | How do I declare diet, clutch size or a yes/no trait? |
| Check | **Check your own predictions** | How wrong are the filled values, for gaps like mine? |
| | Plots of gaps and predictions (visualisation, plots only) | What do my gaps and intervals look like? |
| Add information | **Covariates** | Will climate or habitat data be used, and does it help? |
| | **Repeated measurements** | What do I do with many rows per species? |
| Use the filled table | **From a table with gaps to your Methods** | What does a whole analysis look like, and what do I report? |
| | Regression with filled traits (multiple imputation, main route) | Can I fit a regression, and may I trust it? |
| | **More models** (split) | How do I connect lme4, brms and others? |
| | Does my tree matter? | Would another tree change the answer? |
| Go further | **What to measure next** | Which species should I measure? |
| | Large trees | What if I have thousands of species? |
| | The neural network | Should I turn it on? |
| Look things up | Common pitfalls | Why did this go wrong? |
| | What we tested | What is the evidence? |
| | **How it works** (split) | What is the mathematics, and what are the steps? |
| | **Large trees: test results** (split) | How well did Sparse Joint do? |
| | **Roadmap** | What works, what is experimental, what is open? |

Seven pages are new and three are splits. Each new page opens by saying who it is for, which version it needs and
how long it takes, and every page ends with one "next" page, then other choices. Menu labels
match page titles.

**Where the readers disagreed, and what I chose.** One planner wanted no overview page, only a
better home page; the others and Shinichi wanted one, so the home page stays short and points to it. Two
wanted covariates and repeated measurements on one page; I keep two, because they fail for different
reasons. A page on "your own files" and a page on "reporting" were both proposed; one worked story
covers them. A separate glossary and a page on planning a long run became parts of the overview.

## The trees: page by page

| Page | What changes | Must stay |
|---|---|---|
| README, home | Point to the overview. Add the missing doors (tree uncertainty, checking accuracy) | Opening paragraph, name matching, "which function" table |
| Getting started | Save which cells were filled along with the table. Say why the same bird gets 284 g elsewhere | Almost everything. It is the best page |
| Trait types | Splits, step-by-step fitting and the known-model regression move out. Composition warning goes in a box | Declaration table, the 0/1 trap, results table |
| Visualisation | Stress test, metrics and method comparison move to Check your own predictions | Gap plots, class probabilities |
| Common pitfalls | List of the seven symptoms at the top. Repeated rows move out, with a short answer left behind | "What you see, why, check, fix" |
| Multiple imputation | A plain verdict at the top. Model gallery moves out | Pooling conditions, convergence, "recover a slope you know" |
| Tree uncertainty | Wrong-species warning at the top (done) | Warning and example together |
| What we tested | Accuracy table, the neural network result and the correction (done) | Coverage table |
| Neural network | Mathematics moves to How it works | Worked 112 mm example |
| Large trees | Regular package first, with times (done). Result tables move out | Warning about unusual clades |

All old links keep working: a heading that others link to keeps its address or a one-line pointer.

## The new pages, in order of value

1. **Check your own predictions.** Hide scattered values, then whole groups, and score both. On bird
   body mass alone the typical error was about 2.6-fold for scattered gaps and 4.0-fold for whole
   groups (120 of 300 birds hidden, 60 repeats). Includes gaps that depend on the missing value.
2. **Overview.** A picture from table and tree to filled table, a "what do you want at the end?"
   table, one version table, one table of run times, twelve key words, and a fair comparison with
   Rphylopars, BACE and mice, including what they do better.
3. **From a table with gaps to your Methods.** Starts from files, fixes a name that does not match,
   explains every line R prints, checks, fills, flags the filled cells and saves. In the bundled 300 birds, 33 body masses are
   themselves estimates according to AVONET. They belong to birds with small ranges near the equator, so real gaps
   are not random. The page ends with a Methods paragraph to adapt.
4. **Covariates.** With two or more traits and the default settings, `covariates` is ignored. Adding
   the variable as a trait column works. No page says so for one row per species.
5. **Repeated measurements.** The default gives one value per species. On our simulated heat
   tolerance data a plain mixed model did much better (mean error 1.72 against 3.93), so the page
   starts there.
6. **What to measure next.** `suggest_next_observation()` is on no page. Taking its top ten picks
   gave ten hummingbirds. Picking one, filling it and asking again beat random choice in 58 of 60 repeats
   with whole groups missing, against 34 of 60 for the top ten.
7. **Roadmap.** Four lists: works now, experimental, open questions, not available. No dates and no
   promises.

## Figures

- New: the overview picture, coverage by gap pattern, and baseline against network for one species.
- Repairs: a plot that repeats the one before it, a cut-off symbol, a target line that cannot be
  seen, text over a box edge, and missing units.
- One shared style: measured (green triangle), hidden (black cross), predicted (orange circle), always
  with a shape as well as a colour.

## Already fixed today

- The neural network was worse in all ten settings with one row per species. Only the changelog said so.
- The regular package fills 10,000 species in about three minutes. The page said it was not built
  for that.
- Fifteen of the 151 October settings (zero-inflated counts and compositions) have invalid scores for
  the final predictions, because the model saw the answers. The page now says so.
- Accuracy by trait type and signal is now published. It was in our results but on no page.
- The wrong-species warning for release 0.12.0 is at the top of the tree page.

## Left out on purpose

A GBIF or WorldClim tutorial (the download is large and climate gave no gain in our tests), a page for
tuning the network, a separate glossary, and pooling across trees.

## Order of work

1. Corrections (done). 2. The new and split pages, each tested by a fresh reader who runs every block.
3. Menu, home page, README and links. 4. Figure repairs. 5. Site build and checks. 6. Draft pull request.
Two things wait for later: a pass with a real screen reader, and asking the authors of issues 318 and
320 to try the new route.

## Decisions for Shinichi

1. Rerun the 15 October settings with correct scoring? Recommended.
2. Is the roadmap wording right? It goes public only when the draft is merged.
3. `covariates` ignored with several traits: words only for now, or also a clearer warning in the code?
4. Add a "pick one at a time" option to `suggest_next_observation()` later? Recommended.
5. Close or merge draft PR 346? It edits every page and will conflict with this work. I recommend closing it
   once this set is merged.
6. Publish the comparison with other packages in its short form? Recommended.
