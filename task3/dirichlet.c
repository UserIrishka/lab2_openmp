#include <math.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include "timer.h"

static double f_src(double x, double y) {
    (void)x;
    (void)y;
    return 0.0;
}

static double gauss_seidel_block_wave(double *u, int N, double h, double c,
                                      double eps, int block, int thread_count,
                                      int *iters_out) {
    int n_int = N - 1;
    int nb = (n_int + block - 1) / block;
    double max_diff;
    int iter = 0;

    for (int i = 0; i <= N; i++) {
        u[i * (N + 1) + 0] = c;
        u[i * (N + 1) + N] = c;
        u[0 * (N + 1) + i] = c;
        u[N * (N + 1) + i] = c;
    }

    do {
        max_diff = 0.0;
        for (int wave = 0; wave <= 2 * (nb - 1); wave++) {
            #pragma omp parallel for num_threads(thread_count) reduction(max:max_diff)
            for (int t = 0; t <= wave; t++) {
                int bi = t;
                int bj = wave - t;
                if (bi >= nb || bj < 0 || bj >= nb)
                    continue;

                int i0 = 1 + bi * block;
                int j0 = 1 + bj * block;
                int i1 = i0 + block;
                int j1 = j0 + block;
                if (i1 > N) i1 = N;
                if (j1 > N) j1 = N;

                for (int i = i0; i < i1; i++) {
                    for (int j = j0; j < j1; j++) {
                        double x = i * h;
                        double y = j * h;
                        int idx = i * (N + 1) + j;
                        double old = u[idx];
                        double neu = 0.25 * (
                            u[(i - 1) * (N + 1) + j] +
                            u[(i + 1) * (N + 1) + j] +
                            u[i * (N + 1) + (j - 1)] +
                            u[i * (N + 1) + (j + 1)] -
                            h * h * f_src(x, y)
                        );
                        u[idx] = neu;
                        double d = fabs(neu - old);
                        if (d > max_diff)
                            max_diff = d;
                    }
                }
            }
        }
        iter++;
    } while (max_diff > eps);

    *iters_out = iter;
    return max_diff;
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s <nthreads> <N> <eps> <block> [c]\n", argv[0]);
        return 1;
    }

    int thread_count = (int)strtol(argv[1], NULL, 10);
    int N = (int)strtol(argv[2], NULL, 10);
    double eps = strtod(argv[3], NULL);
    int block = (int)strtol(argv[4], NULL, 10);
    double c = (argc >= 6) ? strtod(argv[5], NULL) : 0.0;

    if (thread_count < 1 || N < 2 || eps <= 0.0 || block < 1) {
        fprintf(stderr, "bad arguments\n");
        return 1;
    }

    double h = 1.0 / N;
    double *u = (double *)calloc((size_t)(N + 1) * (size_t)(N + 1), sizeof(double));
    if (!u) {
        fprintf(stderr, "malloc failed\n");
        return 1;
    }

    int iters = 0;
    double t0, t1;
    GET_TIME(t0);
    double last_diff = gauss_seidel_block_wave(u, N, h, c, eps, block, thread_count, &iters);
    GET_TIME(t1);

    double center = u[(N / 2) * (N + 1) + (N / 2)];
    double max_err = 0.0;
    for (int i = 0; i <= N; i++) {
        for (int j = 0; j <= N; j++) {
            double e = fabs(u[i * (N + 1) + j] - c);
            if (e > max_err) max_err = e;
        }
    }

    printf("iters=%d last_diff=%.6e center=%.10g max_err_to_c=%.6e\n",
           iters, last_diff, center, max_err);
    fprintf(stderr, "time=%.6f threads=%d N=%d block=%d\n",
            t1 - t0, thread_count, N, block);

    free(u);
    return 0;
}
