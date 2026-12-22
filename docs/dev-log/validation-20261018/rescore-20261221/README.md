# Rescored: 15 zero-inflated count and composition settings

21 December 2026. In October the runner scored `predict(fit)` for these 15 settings. The hidden
values were back in the model by then, so the final pigauto scores were perfect and not valid. We reran the
same 3,000 jobs (same seeds, data and gaps) with `predict(fit, evaluation = TRUE)`, on version
0.12.0.9000 at commit 4312c7b1, with the neural network off. All 3,000 jobs finished.

The mean and baseline scores agree exactly with October in every setting, so only the scoring of the final
prediction changed. The final prediction now equals the baseline, and beats filling with the mean in
all 15 settings.

| Zero-inflated counts | Zero or not, correct | Always the commoner | Error (RMSE) | Error of the mean |
|---|--:|--:|--:|--:|
| 20% zeros | 88% | 80% | 36.9 | 54.7 |
| 40% zeros | 84% | 60% | 34.3 | 46.2 |
| 60% zeros | 84% | 40% (see note) | 32.0 | 41.8 |
| 80% zeros | 89% | 20% (see note) | 22.8 | 29.4 |

Note: the "mean" control rounds an average on the model's scale and always answered "not zero", so
with 60% or 80% zeros a user guessing "zero" would be right in about 60% or 80% of cases. Compare 84% with 60%,
and 89% with 80%.

| Compositions of five parts, signal | Error in standard deviations | Error of the mean |
|---|--:|--:|
| 0.2 | 0.97 | 1.00 |
| 0.4 | 0.90 | 1.00 |
| 0.6 | 0.82 | 1.00 |
| 0.8 | 0.70 | 1.01 |
| 1.0 | 0.49 | 1.01 |

Script: `script/validation_20261018/rescore_zi_composition.R`. Table of all results: `summary.csv`.
Not yet on the website: Shinichi asked to see the numbers first.
