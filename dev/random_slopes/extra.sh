#!/bin/bash
# After the Codex review: two-trait settings with realistic gaps; intervals from draws; models with one slope part only.
cd "$(dirname "$0")"; export RS_HOME=$PWD OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1; mkdir -p raw_k2 raw_draws
( Rscript -e 'source("settings.R"); s <- settings; v <- s$vP + s$vS; k <- s$cell[s$K == 1 & s$S > 20 & (v == 0 | v > .19)]; g <- rbind(data.frame(expand.grid(c = c(56, 54), r = 1:120), o = "raw_k2", m = "default,joint,proto,common,lmer,full,rows,mi_slopes,mi_common", t = "k2"), data.frame(expand.grid(c = k, r = 1:120), o = "raw_draws", m = "proto,proto_tree,proto_non,common,draws", t = "draws")); write.table(g, "", quote = FALSE, row.names = FALSE, col.names = FALSE)' ) > jobs_x.txt
while read -r c r o m t; do [ -s "$(printf '%s/c%02d_r%03d_%s.rds' "$o" "$c" "$r" "$t")" ] || echo "$c $r $o $m $t"; done < jobs_x.txt | nice -n 5 xargs -P 60 -L 1 timeout 3600 Rscript sim_one.R > run_x.log 2>&1; echo finished >> run_x.log
