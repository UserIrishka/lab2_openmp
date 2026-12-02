#!/bin/bash
THREADS=${THREADS:-"1 2 4"}
NS=${NS:-"10000 100000 1000000 5000000"}
REPEATS=${REPEATS:-3}

make -s hull
mkdir -p bench_inputs results
echo "threads,n,time" > results/hull_bench.csv

for n in $NS; do
  python3 - "$n" > "bench_inputs/n_${n}.txt" <<'PY'
import random, sys
n = int(sys.argv[1])
random.seed(n)
print(n)
for _ in range(n):
    print(f"{random.random()*1000:.6f} {random.random()*1000:.6f}")
PY
  for p in $THREADS; do
    best=""
    for r in $(seq 1 "$REPEATS"); do
      ./hull "$p" < "bench_inputs/n_${n}.txt" >/dev/null 2> /tmp/hull_bench.err
      t=$(sed -n 's/.*time=\([0-9.]*\).*/\1/p' /tmp/hull_bench.err | head -1)
      if [ -n "$t" ]; then
        if [ -z "$best" ] || awk -v a="$t" -v b="$best" 'BEGIN{exit !(a < b)}'; then
          best="$t"
        fi
      fi
    done
    echo "$p,$n,$best" >> results/hull_bench.csv
    echo "threads=$p n=$n time=$best"
  done
done

python3 - <<'PY'
import random
random.seed(1)
n = 300
with open("bench_inputs/vis.txt", "w") as f:
    f.write(f"{n}\n")
    for _ in range(n):
        f.write(f"{random.uniform(-10,10):.6f} {random.uniform(-10,10):.6f}\n")
PY
./hull 2 < bench_inputs/vis.txt > /tmp/hull_vis_out.txt 2>/dev/null
python3 visualize.py bench_inputs/vis.txt /tmp/hull_vis_out.txt results/hull_vis.png
python3 plots.py
echo "done: results/hull_bench.csv results/hull_scaling.png results/hull_vis.png"
