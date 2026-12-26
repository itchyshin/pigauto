#!/bin/sh
# on Totoro: 2,000 tables in settings 1 to 6, 500 in 7 to 9; 60 processes
cd ~/hsq_work/pigauto-slopes; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1; mkdir -p final
{ for b in $(seq 0 79); do for s in 1 2 3 4 5 6 7 8 9; do n=25; [ $s -ge 7 ] && [ $b -ge 20 ] && continue; echo $s $((b*n+1)) $((b*n+n)); done; done; } |
  xargs -P 60 -L 1 sh -c 'nice -n 10 Rscript pkg/dev/random_slopes/check/final.R $0 $1 $2 >> final/log_$0_$1.txt 2>&1'
echo done > final/DONE
