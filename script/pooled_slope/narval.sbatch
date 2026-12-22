#!/bin/bash
#SBATCH --job-name=pig_slope
#SBATCH --account=def-snakagaw_cpu
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --time=01:00:00
#SBATCH --output=logs/%x-%A_%a.out
# Submit from the output folder:
#   sbatch --array=1-40 --time=HH:MM:SS --export=ALL,PS_CODE=<frozen code>,PS_LIST=<cells file> narval.sbatch
# <cells file> holds "task setting rep" lines. Existing results are skipped.
set -euo pipefail
module load StdEnv/2023 gcc/12.3 r/4.4.0
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export R_LIBS="$PS_CODE/../rlib" PS_SHA="$(cat "$PS_CODE/SHA")"
OUT="$SLURM_SUBMIT_DIR"; bad=0
cd "$PS_CODE"
while read -r task setting rep || [[ -n "${task:-}" ]]; do
  [[ "$task" == "$SLURM_ARRAY_TASK_ID" ]] || continue
  Rscript script/pooled_slope/run_cell.R "$setting" "$rep" "$OUT" || { echo "CELL_FAILED $setting $rep"; bad=1; }
done < "$PS_LIST"
echo TASK_DONE; exit $bad
