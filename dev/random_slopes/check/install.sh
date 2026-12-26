#!/bin/sh
# on Totoro: compile and install the package into newlib
cd ~/hsq_work/pigauto-slopes/pkg || exit 1
mkdir -p ../newlib; export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
Rscript -e 'Rcpp::compileAttributes()'
R CMD INSTALL --preclean --no-docs --no-test-load -l ../newlib . > ../install.log 2>&1 || { tail -30 ../install.log; exit 1; }
echo installed
