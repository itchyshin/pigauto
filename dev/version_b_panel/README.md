# Panel that decides on version B (#379)

Version B is one latent normal model for all traits. It replaces the 0.13.0 model as the default
only if it passes the rules below. The rules were fixed on 24 December 2026, before the model was tuned
further. Do not change them after seeing results; write down any exception and who approved it.

| Rule | Limit |
|---|---|
| Error | at most 2% above 0.13.0 in any setting (RMSE; Brier score for classes; class distance for ordered classes) |
| Shift | mean error under 0.05 SD, or no larger than with `predict_method = "exact"` |
| "se" intervals | cover 93 to 97% with scattered gaps and with gaps that depend on another trait |
| Time | 20 traits x 1,000 species within 5 minutes on one core |

How `verdict.R` reads them, because every number has a simulation error:

- **fail**: the estimate breaks the limit, and is more than 2 SE from "no difference" (error), or
  from the limit (shift, intervals);
- **unclear**: the estimate breaks the limit by less than that; add data sets on new seeds;
- **pass**: the estimate keeps the limit.

The error of a zero-inflated count is scored on `expected_counts`, because the filled value is 0
where zero is more likely, which costs squared error on purpose. Its shift is not judged by `verdict.R`:
errors are taken on the log scale, where an expected count is shifted for any model. `verdict_zero_heavy.R`
judges it by the same limit with a fair measure, added on 25 December 2026: the expected log count (chance of a count
above zero times the mean log size) minus the true log count.

One trial of 10 data sets (block 1) was run before the rules were used, only to test the scripts.

Run on a server, not on a laptop: `Rscript run.R <method> <setting> <block> <outdir>` with method
`old` (0.13.0), `exact` or `B`; a block is 10 data sets. Then `Rscript verdict.R <outdir>`.
Blocks 1 to 4 are for design. Blocks from 101 on are for the decision and are run once.
`settings.R` lists the settings.
