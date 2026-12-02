#include <math.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include "timer.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static double f_src(double x, double y) {
    return -2.0 * M_PI * M_PI * sin(M_PI * x) * sin(M_PI * y);
}

static double u_exact(double x, double y) {
    return sin(M_PI * x) * sin(M_PI * y);
}

static double discrete_residual(const double *u, int N, double h) {
    double max_res = 0.0;
    double h2 = h * h;
    for (int i = 1; i < N; i++) {
        for (int j = 1; j < N; j++) {
            size_t idx = (size_t)i * (size_t)(N + 1) + (size_t)j;
            double x = i * h;
            double y = j * h;
            double lap =
                (u[(size_t)(i - 1) * (size_t)(N + 1) + (size_t)j] +
                 u[(size_t)(i + 1) * (size_t)(N + 1) + (size_t)j] +
                 u[(size_t)i * (size_t)(N + 1) + (size_t)(j - 1)] +
                 u[(size_t)i * (size_t)(N + 1) + (size_t)(j + 1)] -
                 4.0 * u[idx]) / h2;
            double r = fabs(lap - f_src(x, y));
            if (r > max_res)
                max_res = r;
        }
    }
    return max_res;
}

static double max_error_to_exact(const double *u, int N, double h) {
    double max_err = 0.0;
    for (int i = 0; i <= N; i++) {
        for (int j = 0; j <= N; j++) {
            size_t idx = (size_t)i * (size_t)(N + 1) + (size_t)j;
            double e = fabs(u[idx] - u_exact(i * h, j * h));
            if (e > max_err)
                max_err = e;
        }
    }
    return max_err;
}

static double gauss_seidel_block_wave(double *u, int N, double h, double eps,
                                      int block, int thread_count,
                                      int *iters_out, double *res_out) {
    int n_int = N - 1;
    int nb = (n_int + block - 1) / block;
    double residual = 0.0;
    int iter = 0;

    for (int i = 0; i <= N; i++) {
        u[(size_t)i * (size_t)(N + 1) + 0] = 0.0;
        u[(size_t)i * (size_t)(N + 1) + (size_t)N] = 0.0;
        u[0 * (size_t)(N + 1) + (size_t)i] = 0.0;
        u[(size_t)N * (size_t)(N + 1) + (size_t)i] = 0.0;
    }

    do {
        for (int wave = 0; wave <= 2 * (nb - 1); wave++) {
            int bi_lo = wave - (nb - 1);
            if (bi_lo < 0) bi_lo = 0;
            int bi_hi = wave;
            if (bi_hi > nb - 1) bi_hi = nb - 1;

            #pragma omp parallel for num_threads(thread_count) schedule(static)
            for (int bi = bi_lo; bi <= bi_hi; bi++) {
                int bj = wave - bi;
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
                        size_t idx = (size_t)i * (size_t)(N + 1) + (size_t)j;
                        u[idx] = 0.25 * (
                            u[(size_t)(i - 1) * (size_t)(N + 1) + (size_t)j] +
                            u[(size_t)(i + 1) * (size_t)(N + 1) + (size_t)j] +
                            u[(size_t)i * (size_t)(N + 1) + (size_t)(j - 1)] +
                            u[(size_t)i * (size_t)(N + 1) + (size_t)(j + 1)] -
                            h * h * f_src(x, y)
                        );
                    }
                }
            }
        }
        residual = discrete_residual(u, N, h);
        iter++;
    } while (residual > eps);

    *iters_out = iter;
    *res_out = residual;
    return residual;
}

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr, "Usage: %s <nthreads> <N> <eps> <block>\n", argv[0]);
        return 1;
    }

    int thread_count = (int)strtol(argv[1], NULL, 10);
    int N = (int)strtol(argv[2], NULL, 10);
    double eps = strtod(argv[3], NULL);
    int block = (int)strtol(argv[4], NULL, 10);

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
    double residual = 0.0;
    double t0, t1;
    GET_TIME(t0);
    gauss_seidel_block_wave(u, N, h, eps, block, thread_count, &iters, &residual);
    GET_TIME(t1);

    double center = u[(size_t)(N / 2) * (size_t)(N + 1) + (size_t)(N / 2)];
    double max_err = max_error_to_exact(u, N, h);

    printf("iters=%d residual=%.6e center=%.10g max_err=%.6e\n",
           iters, residual, center, max_err);
    fprintf(stderr, "time=%.6f threads=%d N=%d block=%d\n",
            t1 - t0, thread_count, N, block);

    free(u);
    return 0;
}
