#!/bin/bash
# Замеры для задания 1.
# Сборка:  gcc -O2 -fopenmp pi.c my_rand.c -o pi -lm
# Запуск:  THREADS="1 2 4 8" ./bench.sh      (список потоков - под ваш процессор, 1 обязательна)
# Для каждой пары (N, потоки) программа запускается 5 раз, сохраняется запуск с минимальным временем.
# N не больше 10^8: период генератора my_rand ~4.3*10^9, а на одну точку нужно 2 числа.
THREADS=${THREADS:-"1 2 4"}
echo "threads,n,pi,abs_err,time" > pi_bench.csv
for n in 10000 100000 1000000 10000000 100000000; do
  for p in $THREADS; do
    best=""
    for r in 1 2 3 4 5; do
      line=$(./pi $p $n $r); t=$(echo $line | cut -d' ' -f5)
      if [ -z "$best" ] || (( $(echo "$t < $(echo $best | cut -d' ' -f5)" | bc -l) )); then best="$line"; fi
    done
    echo $best | tr ' ' ',' >> pi_bench.csv
  done
done
