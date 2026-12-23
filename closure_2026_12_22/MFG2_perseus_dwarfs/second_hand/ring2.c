/* MFG2 second hand: the paper's three-step radius (Saifollahi et al. 2025, sect. 4.2) on made-up skies. Exponential of half-number radius h with the background held: scan in ln h, best height each time.
   mock(): nr true distances on the sky (kpc) to draw from; mean number of clusters above the turnover lam; background bg per kpc^2. out[4 * k]: radius, lower error, upper error, share of repeats that gave a fit (radius 0: none). */
#include <math.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define NH 48
typedef struct { uint64_t s; } Rng;
static inline uint64_t nx(Rng *r) { uint64_t z = (r->s += 0x9E3779B97F4A7C15ull); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; return z ^ (z >> 31); }
static inline double un(Rng *r) { return (nx(r) >> 11) * 1.1102230246251565e-16; }
static int poi(Rng *r, double l) { int k = 0; while (l > 30) { double u = un(r), v = un(r); double z = sqrt(-2 * log(u + 1e-300)) * cos(6.283185307179586 * v); (void)z; int a = 0; double p = exp(-15.0), q = un(r); double c = p; while (q > c && a < 200) { a++; p *= 15.0 / a; c += p; } k += a; l -= 15; } double p = exp(-l), c = p, q = un(r); int a = 0; while (q > c && a < 200) { a++; p *= l / a; c += p; } return k + a; }
int WT = 0; /* 0: errors from the counts; 2: weight by ring area only; 1: all rings alike */
static float T[11][10][NH], T2[11][10][NH]; static int init = 0; static double lh0 = -3.6888794541139363, dlh; /* h over the outer edge from 0.025 to 2.5 */
static void setup(void) { dlh = log(100.0) / (NH - 1); for (int nb = 6; nb <= 10; nb++) for (int k = 0; k < NH; k++) { double b = 1.6783469900166605 / exp(lh0 + k * dlh); for (int i = 0; i < nb; i++) { double x0 = (double)i / nb, x1 = (i + 1.0) / nb; /* mean of the exponential over the ring */ double t = 2 * ((1 + b * x0) * exp(-b * x0) - (1 + b * x1) * exp(-b * x1)) / (b * b * (x1 * x1 - x0 * x0)); T[nb][i][k] = t; T2[nb][i][k] = t * t; } } init = 1; }
/* counts c in nb rings out to E, background b per area: half-number radius, 0 if none (no light above the background, or the best value at an end of the range) */
static double fit(const int *c, int nb, double E, double bg) {
  float a[NH] = {0}, b[NH] = {0}, v[NH], best = 0; double A0 = M_PI * E * E / (nb * nb);
  for (int i = 0; i < nb; i++) { double A = A0 * (2 * i + 1), y = c[i] / A - bg, w = WT == 1 ? 1 : WT == 2 ? A : A * A / (c[i] > 0 ? c[i] : 1); float wy = w * y, ww = w; const float *t = T[nb][i], *u = T2[nb][i]; for (int k = 0; k < NH; k++) { a[k] += wy * t[k]; b[k] += ww * u[k]; } }
  for (int k = 0; k < NH; k++) { float p = a[k] > 0 ? a[k] : 0; v[k] = p * p / b[k]; } int kb = -1; for (int k = 0; k < NH; k++) if (v[k] > best) { best = v[k]; kb = k; }
  if (kb <= 0 || kb == NH - 1) return 0; double d = (double)v[kb - 1] - 2.0 * v[kb] + v[kb + 1], s = d < 0 ? 0.5 * ((double)v[kb - 1] - v[kb + 1]) / d : 0; if (s > 0.5) s = 0.5; if (s < -0.5) s = -0.5; return E * exp(lh0 + (kb + s) * dlh); }
static int cmp(const void *a, const void *b) { double x = *(const double *)a, y = *(const double *)b; return (x > y) - (x < y); }
void mock(const double *rad, int nr, double lam, double bg, double cen, int nboot, int nmock, uint64_t seed, double *out) {
  if (!init) setup(); Rng g = {seed * 7919 + 13}; double x[4000]; static __thread double h[2000]; const double RO = 20.9;
  for (int q = 0; q < nmock; q++) { double *o = out + 4 * q; o[0] = o[1] = o[2] = o[3] = 0; int n = poi(&g, lam), nb = poi(&g, bg * M_PI * RO * RO), nt = 0;
    for (int i = 0; i < n && nt < 4000; i++) { double r = rad[(int)(un(&g) * nr)]; if (cen > 0) { double a = cen * sqrt(-2 * log(un(&g) + 1e-300)), f = 6.283185307179586 * un(&g); r = sqrt(r * r + a * a + 2 * r * a * cos(f)); } x[nt++] = r; }
    for (int i = 0; i < nb && nt < 4000; i++) x[nt++] = RO * sqrt(un(&g));
    int far = 0, c[10]; for (int i = 0; i < nt; i++) far += x[i] > 10 && x[i] < RO; double b = far / (M_PI * (RO * RO - 100)); memset(c, 0, sizeof c); for (int i = 0; i < nt; i++) if (x[i] < 10) c[(int)x[i]]++;
    double r0 = fit(c, 10, 10.0, b); if (r0 <= 0) continue; double E = 3 * r0; if (E > RO) E = RO; int m = 0; for (int i = 0; i < nt; i++) if (x[i] < E) { double t = x[i]; x[i] = x[m]; x[m++] = t; } if (m < 3) continue; int k = (int)(0.95 * m + 0.5), ok = 0;
    for (int t = 0; t < nboot; t++) { int nn = 6 + (int)(un(&g) * 5); memset(c, 0, sizeof c); for (int i = 0; i < k; i++) c[(int)(x[(int)(un(&g) * m)] / E * nn)]++; double z = fit(c, nn, E, b); if (z > 0) h[ok++] = z; }
    o[3] = (double)ok / nboot; if (ok < 0.1 * nboot || ok < 5) { o[3] = -o[3]; continue; } qsort(h, ok, sizeof(double), cmp); o[0] = h[ok / 2]; o[1] = o[0] - h[(int)(0.16 * ok)]; o[2] = h[(int)(0.84 * ok)] - o[0]; } }
