# Same-version amphibian CTmax benchmark

This comparison uses the 2,661 experimental CTmax measurements from 524
amphibian species prepared for the BACE vignette. The workflow commit
`18086dbe` supplies the fit runner and this directory also contains the
data preparation and scoring scripts. Use R with `ape`, `pkgload`, the
Pigauto imports and a working CPU installation of `torch`.

From the workflow checkout, run the commands below in a shell. Set
`source` to a separate, clean Pigauto checkout at the exact commit shown.
The output directory must be outside that checkout.

```sh
source=/path/to/clean/pigauto
sha=7275f725e4f121f426290768144d2942d7e1ae9a
runner=script/seed_validation_260
out=$(mktemp -d)
mkdir "$out/pilot" "$out/production"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2 MKL_NUM_THREADS=1
Rscript --vanilla "$runner/prepare.R" "$out" || exit 1
for mode in within whole; do
  Rscript --vanilla "$runner/run_workflow.R" "$source" "$sha" \
    "$out/prepared.rds" "$out/pilot/$mode.rds" "$mode" 51001 1 || exit 1
done
Rscript --vanilla "$runner/verify_workflow.R" "$out/prepared.rds" "$out/pilot" pilot || exit 1

for mode in within whole; do
  for seed in 51000 51001 51002 51003; do
    Rscript --vanilla "$runner/run_workflow.R" "$source" "$sha" \
      "$out/prepared.rds" "$out/production/$mode-$seed.rds" \
      "$mode" "$seed" 2000 || exit 1
  done
done
Rscript --vanilla "$runner/verify_workflow.R" \
  "$out/prepared.rds" "$out/production" production || exit 1
Rscript --vanilla "$runner/score_workflow.R" "$out/prepared.rds" "$out/production" "$out"
```

The within-species design hides the first measurement for each of 52
repeated species selected by the seeded fold assignment. The whole-species
design hides all 339 measurements for those same species. Both designs keep
the same six covariates on every row. The `whole_matched` score uses the
whole-species fits and evaluates only the 52 measurements scored by the
within-species design.

Seed 51000 uses the phylogenetic baseline. The three other seeds use Pigauto's
internally calibrated GNN. The fallback rule uses the average of those three
predictions when the species has observed CTmax in training and the baseline
when it has none. The rule therefore matches the GNN average in the
within-species design and the baseline in the whole-species design.
Species-weighted RMSE is the square root of the mean of the within-species
mean squared errors, giving each species equal weight. The per-row prediction
range is the maximum minus the minimum across GNN seeds.

The fit timers cover the `impute()` call and extraction of predictions.
The time for a three-seed average is the sum of the three fit times.
The Totoro benchmark ran fits concurrently, so aggregate fit time can
exceed elapsed wall time. Absolute timings depend on hardware and load.

## Recorded run

The paired run used Pigauto source `7275f725e4f121f426290768144d2942d7e1ae9a`,
prepared input MD5 `33568d2d80275c7e5823e63a657445d8`, R 4.6.1, torch 0.17.0,
ape 5.8.1 and pkgload 1.5.1 on an AMD EPYC 9655. Each GNN fit used two Torch
intra-op threads and one inter-op thread. The baseline skipped neural training.
