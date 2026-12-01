/* Задание 1. Число pi методом Монте-Карло, OpenMP.
 *
 * Выбираем случайную точку (x, y) в квадрате [-1,1] x [-1,1] (сторона 2, площадь 4).
 * Доля точек, попавших в единичный круг (площадь pi), стремится к pi/4,
 * поэтому pi ~ 4 * hits / N.
 *
 * Используется то, что было на занятиях:
 *   - my_rand / my_drand (my_rand.c) - генератор, состояние (seed) у каждого потока своё;
 *     seed = номер потока + 1, как в pth_ll_rwl.c;
 *   - GET_TIME (timer.h) - замер времени;
 *   - parallel + for + reduction - как в семинаре 6.
 *
 * Сборка:  gcc -O2 -fopenmp pi.c my_rand.c -o pi -lm
 * Запуск:  ./pi <число потоков> <N точек> [номер запуска]
 * Вывод:   потоки  N  pi  |pi - pi_точное|  время, с
 */
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "my_rand.h"
#include "timer.h"

int main(int argc, char **argv) {
    if (argc < 3) {
        printf("Usage: %s <thread_count> <n> [run]\n", argv[0]);
        return 1;
    }
    int thread_count = strtol(argv[1], NULL, 10);
    long long n = strtoll(argv[2], NULL, 10);
    /* номер запуска нужен только для повторных запусков: другой номер -> другие seed */
    unsigned run = argc > 3 ? strtoul(argv[3], NULL, 10) : 1;

    long long hits = 0;
    double start, finish;

    GET_TIME(start);
#pragma omp parallel num_threads(thread_count) reduction(+ : hits)
    {
        /* seed объявлен внутри parallel -> у каждого потока своя копия (private):
           нет гонки данных, потоки не ждут друг друга */
        unsigned seed = run * 1000 + omp_get_thread_num() + 1;

#pragma omp for schedule(static)
        for (long long i = 0; i < n; ++i) {
            double x = 2.0 * my_drand(&seed) - 1.0; /* число из [0,1) -> [-1,1) */
            double y = 2.0 * my_drand(&seed) - 1.0;
            if (x * x + y * y <= 1.0) ++hits;
        }
    }
    GET_TIME(finish);

    double pi = 4.0 * hits / n;
    printf("%d %lld %.10f %.3e %.6f\n", thread_count, n, pi, fabs(pi - M_PI), finish - start);
    return 0;
}
