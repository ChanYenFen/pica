#!/bin/bash
# Builds build/bench_time (no counter) and build/bench_count (pair counter on).
set -e
cd "$(dirname "$0")"
python3 patch.py build
python3 gen.py build/data
FL="-std=c++17 -O2 -ffp-contract=off -pthread"
for C in 0 1; do
  c++ $FL -DCOUNT_PAIRS=$C -Dsort_curves=sort_curves_archive -c build/v_archive.cpp -o build/a$C.o
  c++ $FL -DCOUNT_PAIRS=$C -Dsort_curves=sort_curves_pruned -c build/v_pruned.cpp -o build/p$C.o
  c++ $FL -DCOUNT_PAIRS=$C -Ibuild -c harness.cpp -o build/h$C.o
  if [ $C = 1 ]; then out=bench_count; else out=bench_time; fi
  c++ $FL build/a$C.o build/p$C.o build/h$C.o -o build/$out
done
shasum -a 256 build/bench_time build/bench_count
