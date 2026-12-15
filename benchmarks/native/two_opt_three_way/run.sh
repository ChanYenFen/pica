#!/bin/bash
# Full run: about an hour on an i7-9750H, most of it exhaustive at n = 50,000.
#   ./run.sh <out_dir>
cd "$(dirname "$0")"
OUT=${1:?out dir}
mkdir -p "$OUT"
M=exhaustive,windowed,pruned
B=build
: > "$OUT/time.csv"; : > "$OUT/count.csv"; : > "$OUT/load.log"
echo "start $(date '+%F %T') $(uptime)" >> "$OUT/load.log"
for n in 1000 2000 5000 12000 25000 50000; do
  $B/bench_time $B/data time 20 $n 1,2,3 $M | { [ -s "$OUT/time.csv" ] && tail -n +2 || cat; } >> "$OUT/time.csv" || exit 1
  echo "time n=$n $(date '+%T') $(uptime)" >> "$OUT/load.log"
done
for n in 1000 2000 5000 12000 25000 50000; do
  $B/bench_count $B/data count 20 $n 1,2,3 $M | { [ -s "$OUT/count.csv" ] && tail -n +2 || cat; } >> "$OUT/count.csv" || exit 1
  echo "count n=$n $(date '+%T') $(uptime)" >> "$OUT/load.log"
done
# Cross-check against the committed sort_curves_crossover (seed 1, 10 passes).
$B/bench_count $B/data count 10 12000,25000,50000 1 windowed > "$OUT/check10.csv"
$B/bench_count $B/data count 10 12000 1 exhaustive | tail -n +2 >> "$OUT/check10.csv"
echo "end $(date '+%F %T') $(uptime)" >> "$OUT/load.log"
python3 summarize.py "$OUT"
