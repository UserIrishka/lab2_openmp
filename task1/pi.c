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
    unsigned run = argc > 3 ? strtoul(argv[3], NULL, 10) : 1;

    long long hits = 0;
    double start, finish;

    GET_TIME(start);
#pragma omp parallel num_threads(thread_count) reduction(+ : hits)
    {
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
