#!/bin/bash
THREADS=${THREADS:-"1 2 4"}
NS=${NS:-"32 64 128 256"}
EPS=${EPS:-"1e-6"}
BLOCK=${BLOCK:-"16"}
REPEATS=${REPEATS:-3}

make -s dirichlet
mkdir -p results
echo "threads,n,time" > results/dirichlet_bench.csv

for n in $NS; do
  for p in $THREADS; do
    best=""
    for r in $(seq 1 "$REPEATS"); do
      ./dirichlet "$p" "$n" "$EPS" "$BLOCK" 1 >/dev/null 2> /tmp/dirichlet_bench.err
      t=$(sed -n 's/.*time=\([0-9.]*\).*/\1/p' /tmp/dirichlet_bench.err | head -1)
      if [ -n "$t" ]; then
        if [ -z "$best" ] || awk -v a="$t" -v b="$best" 'BEGIN{exit !(a < b)}'; then
          best="$t"
        fi
      fi
    done
    echo "$p,$n,$best" >> results/dirichlet_bench.csv
    echo "threads=$p n=$n time=$best"
  done
done

python3 plots.py
echo "done: results/dirichlet_bench.csv results/dirichlet_scaling.png"
