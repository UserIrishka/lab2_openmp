/* Задание 4. Цена европейского колл-опциона*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <omp.h>
#include "timer.h"

/* Параметры рынка */
#define S0 100.0       
#define STRIKE 100.0   
#define RATE 0.05      
#define SIGMA 0.2     
#define MATURITY 1.0   

#define MCG_MASK ((1ULL << 59) - 1)        
#define MCG_DIVISOR ((double) (1ULL << 59)) 
uint64_t mcg_a;                             

#define SOBOL_DIVISOR 4294967296.0

#define MCG59 0
#define SOBOL 1


double Phi(double x) {
   return 0.5 * erfc(-x / M_SQRT2);
}

double black_scholes(void) {
   double d1 = (log(S0 / STRIKE) + (RATE + 0.5 * SIGMA * SIGMA) * MATURITY)
               / (SIGMA * sqrt(MATURITY));
   double d2 = d1 - SIGMA * sqrt(MATURITY);
   return S0 * Phi(d1) - STRIKE * exp(-RATE * MATURITY) * Phi(d2);
}

double inv_phi(double p) {
   int upper = 0;
   double q = p;
   if (p > 0.5) {
      upper = 1;
      q = 1.0 - p;
   }
   double log_q = log(q);
   double x = -sqrt(-2.0 * log_q);      
   for (int it = 0; it < 100; it++) {
      double P = Phi(x);
      double density = exp(-0.5 * x * x) / sqrt(2.0 * M_PI);
      double dx = (log(P) - log_q) / (density / P);
      x = x - dx;
      if (fabs(dx) < 1e-9) break;      
   }
   if (upper) return -x;
   return x;
}


uint64_t mcg_rand(uint64_t* x_p) {
   *x_p = (*x_p * mcg_a) & MCG_MASK;
   return *x_p;
}


double mcg_drand(uint64_t* x_p) {
   uint64_t x = mcg_rand(x_p);
   return x / MCG_DIVISOR;
}


uint64_t mcg_skip(uint64_t x, uint64_t m) {
   uint64_t power = 1;
   uint64_t a = mcg_a;
   while (m > 0) {
      if (m % 2 == 1)
         power = (power * a) & MCG_MASK;
      a = (a * a) & MCG_MASK;
      m = m / 2;
   }
   return (power * x) & MCG_MASK;
}


uint32_t sobol_point(uint64_t i) {
   uint64_t gray = i ^ (i >> 1);
   uint32_t x = 0;
   int k = 0;
   while (gray > 0) {
      if (gray % 2 == 1)
         x = x ^ (1u << (31 - k));
      gray = gray / 2;
      k++;
   }
   return x;
}


int trailing_zeros(uint64_t i) {
   int count = 0;
   while (i % 2 == 0) {
      i = i / 2;
      count++;
   }
   return count;
}

double payoff(double z) {
   double s = S0 * exp((RATE - 0.5 * SIGMA * SIGMA) * MATURITY
                       + SIGMA * sqrt(MATURITY) * z);
   if (s > STRIKE) return s - STRIKE;
   return 0.0;
}

double mc_price(int gen, long long n, unsigned seed, int thread_count) {
   double sum = 0.0;
   uint64_t start = mcg_skip(1, (uint64_t) seed << 40);

#pragma omp parallel num_threads(thread_count) reduction(+ : sum)
   {
      int my_rank = omp_get_thread_num();
      int p = omp_get_num_threads();
      long long my_first = my_rank * n / p;
      long long my_last = (my_rank + 1) * n / p;
      long long i;

      if (gen == MCG59) {
         uint64_t x = mcg_skip(start, my_first);
         for (i = my_first; i < my_last; i++) {
            double u = mcg_drand(&x);
            sum += payoff(inv_phi(u));
         }
      } else {
         uint64_t idx = my_first + 1;   
         uint32_t x = sobol_point(idx);
         for (i = my_first; i < my_last; i++) {
            double u = x / SOBOL_DIVISOR;
            sum += payoff(inv_phi(u));
            x = x ^ (1u << (31 - trailing_zeros(idx + 1)));
            idx++;
         }
      }
   }
   return exp(-RATE * MATURITY) * sum / n;
}

int main(int argc, char **argv) {
   if (argc < 4) {
      printf("Usage: see the header of option.c\n");
      return 1;
   }

   mcg_a = 1;
   for (int i = 0; i < 13; i++)
      mcg_a = mcg_a * 13;               

   char *mode = argv[1];
   int thread_count = strtol(argv[2], NULL, 10);
   double exact = black_scholes();
   char *name[] = {"mcg59", "sobol"};
   double start, finish;

   if (strcmp(mode, "run") == 0) {
      long long n = strtoll(argv[3], NULL, 10);
      printf("Black-Scholes: %.8f\n", exact);
      for (int g = 0; g < 2; g++) {
         GET_TIME(start);
         double c = mc_price(g, n, 0, thread_count);
         GET_TIME(finish);
         printf("%-6s N=%lld  C=%.8f  |err|=%.3e  time=%.3f s\n",
                name[g], n, c, fabs(c - exact), finish - start);
      }
   } else if (strcmp(mode, "bench") == 0) {
      long long n = strtoll(argv[3], NULL, 10);
      int reps = strtol(argv[4], NULL, 10);
      for (int g = 0; g < 2; g++) {
         double best = 1e30;
         for (int r = 0; r < reps; r++) {
            GET_TIME(start);
            volatile double c = mc_price(g, n, 0, thread_count);
            GET_TIME(finish);
            (void) c;
            if (finish - start < best) best = finish - start;
         }
         printf("%s,%d,%lld,%.6f\n", name[g], thread_count, n, best);
      }
   } else if (strcmp(mode, "acc") == 0) {
      int kmin = strtol(argv[3], NULL, 10);
      int kmax = strtol(argv[4], NULL, 10);
      int seeds = strtol(argv[5], NULL, 10);
      for (int k = kmin; k <= kmax; k++) {
         long long n = 1LL << k;       
         double c = mc_price(SOBOL, n, 0, thread_count);
         printf("sobol,%d,0,%.10f,%.4e\n", k, c, fabs(c - exact));
         for (int s = 1; s <= seeds; s++) {
            c = mc_price(MCG59, n, s, thread_count);
            printf("mcg59,%d,%d,%.10f,%.4e\n", k, s, c, fabs(c - exact));
         }
      }
   }
   return 0;
}
