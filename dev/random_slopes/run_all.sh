#!/bin/bash
# At most 60 processes, one thread each. A run that already has its file is skipped, so this can be restarted.
cd "$(dirname "$0")"; export RS_HOME=$PWD OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; mkdir -p raw
while read -r c r o m t; do [ -s "$(printf '%s/c%02d_r%03d_%s.rds' "$o" "$c" "$r" "$t")" ] || echo "$c $r $o $m $t"; done < jobs.txt | nice -n 5 xargs -P 60 -L 1 timeout 3600 Rscript sim_one.R >> run.log 2>&1
Rscript -e 'f <- list.files("raw", full.names = TRUE); saveRDS(do.call(rbind, lapply(f, readRDS)), "results/all.rds"); cat(length(f), "files\n")' >> run.log 2>&1; echo finished >> run.log
