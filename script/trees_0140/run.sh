# Runs run.R and adds up the memory of the R process and its forked processes (PSS, so shared pages count once),
# read 5 times a second from /proc. Linux only. Usage: bash run.sh <birds|mixed> <threads> <outdir> [trees]
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
here=$(cd "$(dirname "$0")" && pwd)
nice -n 15 Rscript "$here/run.R" $1 $2 $3/$1-$2.rds $4 > $3/$1-$2.log 2>&1 &
job=$!
peak=0; most=0
while kill -0 $job 2>/dev/null; do
  pids="$job $(pgrep -P $job)"; sum=0; kids=-1
  for p in $pids; do
    m=$(awk '/^Pss:/{print $2}' /proc/$p/smaps_rollup 2>/dev/null)
    [ -n "$m" ] && sum=$((sum + m)) && kids=$((kids + 1))
  done
  [ $sum -gt $peak ] && peak=$sum
  [ $kids -gt $most ] && most=$kids
  sleep 0.2
done
wait $job; status=$?
echo "$(grep RESULT $3/$1-$2.log) peak_MB=$((peak / 1024)) forked_at_once=$most status=$status"
