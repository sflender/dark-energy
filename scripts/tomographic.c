/* chi2 of the tomographic redshift-dipole estimator for many trial dipoles (see 39_tomographic_2024.py).
   Objects are de-boosted with the trial dipole and then binned: mode 0 = equal-number bins, 1 = equal-width bins over the de-boosted range,
   2 = fixed edges lo..hi. cc -O3 -march=native -fopenmp -shared -fPIC */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static void radix(uint32_t *k, uint32_t *i, uint32_t *k2, uint32_t *i2, int n) {
    for (int p = 0; p < 3; p++) { int s = 11 * p; uint32_t c[2049] = {0}; for (int j = 0; j < n; j++) c[((k[j] >> s) & 2047) + 1]++; for (int b = 0; b < 2048; b++) c[b + 1] += c[b];
        for (int j = 0; j < n; j++) { uint32_t q = c[(k[j] >> s) & 2047]++; k2[q] = k[j]; i2[q] = i[j]; } uint32_t *t = k; k = k2; k2 = t; t = i; i = i2; i2 = t; }
}
void chi2(const double *z, const double *h, const double *w, int n, const double *b, int m, int nb, int mode, double lo, double hi, double *out) {
#pragma omp parallel
    { double *u = malloc(8 * n), *d2 = malloc(8 * n), *S = malloc(40 * nb); int *g = malloc(4 * n); uint32_t *K = malloc(16 * (size_t)n);
#pragma omp for schedule(dynamic)
      for (int t = 0; t < m; t++) { const double *B = b + 3 * t; double g2 = 1 - B[0]*B[0] - B[1]*B[1] - B[2]*B[2], G = sqrt(g2), mn = 1e9, mx = -1e9;
        for (int j = 0; j < n; j++) { double q = 1 + B[0]*h[3*j] + B[1]*h[3*j+1] + B[2]*h[3*j+2]; u[j] = z[j] * q / G; d2[j] = g2 / (q * q); if (u[j] < mn) mn = u[j]; if (u[j] > mx) mx = u[j]; }
        if (mode == 0) { uint32_t *k = K, *i = K + n; for (int j = 0; j < n; j++) { k[j] = (uint32_t)((u[j] - mn) / (mx - mn) * 4294967294.0); i[j] = j; } radix(k, i, K + 2 * (size_t)n, K + 3 * (size_t)n, n); i = K + 3 * (size_t)n;
            for (int r = 0; r < n; r++) g[i[r]] = r == 0 ? -1 : (int)(((int64_t)(r) * nb - 1) / (n - 1)); }
        else { double a = mode == 1 ? mn : lo, e = mode == 1 ? mx : hi; for (int j = 0; j < n; j++) { double x = (u[j] - a) / (e - a) * nb; g[j] = x < 0 || x > nb ? -1 : (x >= nb ? nb - 1 : (int)x); } }
        memset(S, 0, 40 * nb); for (int j = 0; j < n; j++) if (g[j] >= 0) { double *s = S + 5 * g[j], a = w[j] * d2[j]; s[0] += w[j]; s[1] += w[j] * u[j]; s[2] += a; s[3] += a * u[j]; s[4] += a * u[j] * u[j]; }
        double c = 0; for (int q = 0; q < nb; q++) { double *s = S + 5 * q; if (s[0] > 0) { double A = s[1] / s[0]; c += (s[4] - 2 * A * s[3] + A * A * s[2]) / s[0]; } } out[t] = c; }
      free(u); free(d2); free(S); free(g); free(K); } }
