# Unordered traits: K - 1 columns in steps (0.14.0)

**What.** An unordered trait with K classes takes K - 1 yes/no columns of the joint latent normal, as in the multinomial
models of Hadfield and Nakagawa (2010, J Evol Biol) and Mizuno et al. (2025, J Evol Biol, doi:10.1093/jeb/voaf116). Those papers contrast
K - 1 classes with a reference class on a logit scale. Here the columns are steps on a probit scale: the commonest class or not; if
not, the second or not; and so on (`.class_steps()`). A species in an earlier class has nothing to say in later steps.

**Why steps.** Each step needs only one cut at 0, so the same fast tree code and AI-REML search work for it. The full
multinomial probit has K - 1 linked cuts per species and priors that depend on the reference class unless they are derived again.
Every pattern of steps is exactly one class, so the likelihood is proper. Before, K columns "this class against the rest"
gave weight to patterns that cannot occur, and nearly repeated each other.

**Price.** The model depends on the order of the classes.

## Tests (simulated from a model with one latent value per class, not from the steps)

One row per species, 590 tables, 3 or 5 classes, against K columns (`rowsreml/ms.R`). Brier score and log score: smaller is better.
"Too sure" is the mean largest probability minus the share of correct fills.

| Species | Classes | Tables | Brier, K | K - 1 | Log score, K | K - 1 | Too sure among draws, K | K - 1 | Time of 40 data sets, K | K - 1 |
|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| 60 | 3 | 89 | 0.435 | 0.430 | 0.747 | 0.743 | 0.018 | 0.002 | 12.2 s | 8.0 s |
| 60 | 5 | 61 | 0.631 | 0.632 | 1.221 | 1.232 | 0.068 | 0.019 | 27.8 s | 10.9 s |
| 150 | 3 | 99 | 0.354 | 0.351 | 0.612 | 0.608 | -0.005 | -0.006 | 1.4 s | 1.1 s |
| 150 | 5 | 93 | 0.535 | 0.533 | 1.046 | 1.040 | 0.030 | 0.000 | 2.5 s | 2.0 s |
| 400 | 3 | 100 | 0.338 | 0.336 | 0.580 | 0.577 | 0.001 | -0.002 | 2.5 s | 1.8 s |
| 400 | 5 | 99 | 0.504 | 0.500 | 0.964 | 0.956 | 0.013 | 0.001 | 4.4 s | 3.3 s |

Error and standard error of pooled slopes were the same within simulation error. With 5 classes, slopes were a little more
negative (150 species: -0.017 against 0.000, 60 species: -0.040 against -0.015, where the standard error is 0.23 and 0.38).

Three rows per species, 96 tables (`rowsreml/mr.R`): Brier 0.478 against 0.487 (40 species, 3 classes), 0.670 against 0.682 (40, 5), 0.435
both (100, 3), 0.641 both (100, 5). `impute()` was too sure by 0.02 to 0.07, against 0.04 to 0.12. Time of 40 data sets: about half.

**Order of the classes** (`rowsreml/mo.R`, 69 tables): with the order reversed (rarest first) a class probability moved by 0.04 to 0.05 on
average, and with a random order by 0.03 to 0.04. Two runs with 200 data sets each and other seeds differ by 0.02. No order was clearly better.

**Covariance of the steps.** `impute()` works out the probability of a class from the joint normal of its steps (Mendell and Elston 1974).
Multiplying the steps as if they were independent was wrong by up to 0.1 at a correlation of 0.6 (`test-class-steps.R`).
