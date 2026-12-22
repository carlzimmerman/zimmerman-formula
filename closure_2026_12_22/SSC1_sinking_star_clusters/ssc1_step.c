/* SSC1 fast model, stepping only: leapfrog orbits of nc clusters in nrun galaxies. Tables come from ssc1_fast.py.
   tab: g and g_N on nq points in ln d (q0, dq); R: ln friction rate on (nd, nv, nm) points. law = 1: pull between clusters strengthened by nu. */
#include <math.h>
#define G 4.30091e-6
typedef struct { double q0, dq; int nq; const double *g, *gn; double lo[3], st[3]; int n[3]; const double *R; double C, stop, a0, eps2; int law, pair; } P;
static double rate(const P *p, double d, double v2, double lm) {
  if (d <= p->stop) return 0; double y[3] = {log(d), 0.5 * log(v2 + 1e-9), lm}, f[3]; int i[3];
  for (int k = 0; k < 3; k++) { double q = (y[k] - p->lo[k]) / p->st[k]; if (q < 0) q = 0; if (q > p->n[k] - 1.001) q = p->n[k] - 1.001; i[k] = (int)q; f[k] = q - i[k]; }
  double t = 0; for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) for (int c = 0; c < 2; c++)
    t += (a ? f[0] : 1 - f[0]) * (b ? f[1] : 1 - f[1]) * (c ? f[2] : 1 - f[2]) * p->R[((i[0] + a) * p->n[1] + i[1] + b) * p->n[2] + i[2] + c];
  return exp(t) * p->C; }
static void force(const P *p, int nc, const double *x, const double *v, const double *m, const double *lm, double *a, double *k) {
  double gb2[512];
  for (int i = 0; i < nc; i++) { const double *X = x + 3 * i, *V = v + 3 * i; double d = sqrt(X[0] * X[0] + X[1] * X[1] + X[2] * X[2]); if (d < 5e-3) d = 5e-3; double q = (log(d) - p->q0) / p->dq; if (q < 0) q = 0; if (q > p->nq - 1.001) q = p->nq - 1.001; int j = (int)q; double f = q - j;
    double g = p->g[j] * (1 - f) + p->g[j + 1] * f, gn = p->gn[j] * (1 - f) + p->gn[j + 1] * f; gb2[i] = gn * gn; for (int c = 0; c < 3; c++) a[3 * i + c] = -g / d * X[c]; k[i] = rate(p, d, V[0] * V[0] + V[1] * V[1] + V[2] * V[2], lm[i]); }
  if (p->pair) for (int i = 0; i < nc; i++) for (int j = i + 1; j < nc; j++) { double D[3] = {x[3 * j] - x[3 * i], x[3 * j + 1] - x[3 * i + 1], x[3 * j + 2] - x[3 * i + 2]}, d2 = D[0] * D[0] + D[1] * D[1] + D[2] * D[2] + p->eps2, w = G / (d2 * sqrt(d2)), wi = w * m[j], wj = w * m[i];
    if (p->law) { double a1 = G * m[j] / d2, a2 = G * m[i] / d2; wi *= 0.5 + sqrt(0.25 + p->a0 / sqrt(gb2[i] + a1 * a1)); wj *= 0.5 + sqrt(0.25 + p->a0 / sqrt(gb2[j] + a2 * a2)); }
    for (int c = 0; c < 3; c++) { a[3 * i + c] += wi * D[c]; a[3 * j + c] -= wj * D[c]; } } }
void go(const P *p, int nrun, int nc, double *x, double *v, const double *m, double dt, long n, int keep, double *out) {
  for (int r = 0; r < nrun; r++) { double *X = x + 3L * nc * r, *V = v + 3L * nc * r, a[1536], k[512], lm[512]; const double *M = m + (long)nc * r; long o = 0; for (int i = 0; i < nc; i++) lm[i] = log(M[i]); force(p, nc, X, V, M, lm, a, k);
    for (long s = 0; s < n; s++) { for (int i = 0; i < nc; i++) { double e = exp(-0.5 * dt * k[i]); for (int c = 0; c < 3; c++) { double *w = V + 3 * i + c; *w = (*w + 0.5 * dt * a[3 * i + c]) * e; X[3 * i + c] += dt * *w; } }
      force(p, nc, X, V, M, lm, a, k); for (int i = 0; i < nc; i++) { double e = exp(-0.5 * dt * k[i]); for (int c = 0; c < 3; c++) V[3 * i + c] = V[3 * i + c] * e + 0.5 * dt * a[3 * i + c]; }
      if (keep && s % keep == 0) { double *q = out + (o * nrun + r) * 6L * nc; for (int i = 0; i < nc; i++) for (int c = 0; c < 3; c++) { q[6 * i + c] = X[3 * i + c]; q[6 * i + 3 + c] = V[3 * i + c]; } o++; } } } }
