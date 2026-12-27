#!/bin/sh
# copy the package to Totoro (never the results), and bring generated files back
P=${TOTORO_SOCKET:?set TOTORO_SOCKET to the path of the open ssh connection}
cd "$(dirname "$0")/../.." || exit 1
if [ "$1" = back ]; then
  rsync -a -e "ssh -o ControlPath=$P" totoro:hsq_work/pigauto-slopes/pkg/{man,NAMESPACE,src/RcppExports.cpp,R/RcppExports.R} ../.rs_back/ && cp -R ../.rs_back/man/. man/ && cp ../.rs_back/NAMESPACE . && cp ../.rs_back/RcppExports.cpp src/ && cp ../.rs_back/RcppExports.R R/
else
  rsync -a -e "ssh -o ControlPath=$P" --exclude .git --exclude graft --exclude '*.o' --exclude '*.so' --exclude .tmpback --exclude dev/random_slopes/results ./ totoro:hsq_work/pigauto-slopes/pkg/
fi
