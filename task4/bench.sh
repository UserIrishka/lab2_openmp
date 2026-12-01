#!/bin/bash
# Замеры для задания 4.
# Сборка:  gcc -O2 -fopenmp option.c -o option -lm
# Запуск:  THREADS="1 2 4 8" ./bench.sh   
THREADS=${THREADS:-"1 2 4"}
echo "gen,threads,n,time" > opt_bench.csv
for n in 1000 10000 100000 1000000 10000000; do
  for p in $THREADS; do ./option bench $p $n 3 >> opt_bench.csv; done
done
echo "gen,k,seed,price,abs_err" > opt_acc.csv
./option acc 2 4 22 30 >> opt_acc.csv
