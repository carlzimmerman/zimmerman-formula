/* MFG2: the two slow loops of mfg2_emulate.py and mfg2_words.py in C; mfg2_fast.py checks them against the Python versions. Adopts nothing. */
#include <math.h>
#include <string.h>
#define B1 1.67835
static double lin(const double *x, const double *y, int n, double q) {                  /* np.interp on a rising x, 0 left of it */
  if (q < x[0]) return 0; if (q >= x[n - 1]) return y[n - 1]; int a = 0, b = n - 1; while (b - a > 1) { int c = (a + b) / 2; if (x[c] <= q) a = c; else b = c; } return y[a] + (y[b] - y[a]) * (q - x[a]) / (x[b] - x[a]); }
static double cost(double lq, const double *e, const double *n, double ns, int k) { double q = exp(lq), E[16], s = 0, c = 0, m[16]; for (int i = 0; i <= k; i++) E[i] = 1 - (1 + B1 * e[i] / q) * exp(-B1 * e[i] / q); for (int i = 0; i < k; i++) { m[i] = E[i + 1] - E[i] + 1e-9; s += m[i]; } for (int i = 0; i < k; i++) { double z = m[i] * ns / s; c += z - n[i] * log(z); } return c; }
double published(const double *r0, const double *w, int n, double Re, double centre) {
  enum { NX = 260 }; double X[NX], P[NX], W = 0, soft = 3 * centre * Re * centre * Re; for (int i = 0; i < n; i++) W += w[i]; memset(P, 0, sizeof P);
  for (int j = 0; j < NX; j++) X[j] = exp(log(0.02) + (log(30.0) - log(0.02)) * j / (NX - 1));
  for (int j = 0; j < NX; j++) { double x2 = X[j] * X[j], s = 0; for (int i = 0; i < n; i++) { double r = r0[i] > 1e-4 ? r0[i] : 1e-4, q = 1 - x2 / (r * r + soft); s += w[i] * (1 - sqrt(q > 0 ? q : 0)); } P[j] = s / W; }
  double h = 0.5 * lin(X, P, NX, 10.0), R; { int j = 0; while (j < NX - 1 && P[j + 1] < h) j++; R = h <= P[0] ? X[0] : X[j] + (X[j + 1] - X[j]) * (h - P[j]) / (P[j + 1] - P[j]); }
  for (int t = 0; t < 2; t++) { double sum = 0; for (int k = 6; k < 11; k++) { double e[16], c[16], m[16], ns = 0, top = 3 * R < 10 ? 3 * R : 10; for (int i = 0; i <= k; i++) { e[i] = top * i / k; c[i] = lin(X, P, NX, e[i]); } for (int i = 0; i < k; i++) { m[i] = c[i + 1] - c[i] + 1e-9; ns += m[i]; }
      double a = log(0.05), b = log(20.0), best = 1e300, x0 = a, st = (b - a) / 24; for (int i = 0; i <= 24; i++) { double f = cost(a + st * i, e, m, ns, k); if (f < best) { best = f; x0 = a + st * i; } }   /* a coarse look, then golden section */
      double lo = x0 - st > a ? x0 - st : a, hi = x0 + st < b ? x0 + st : b, g = 0.6180339887498949, u = hi - g * (hi - lo), v = lo + g * (hi - lo), fu = cost(u, e, m, ns, k), fv = cost(v, e, m, ns, k);
      while (hi - lo > 1e-5) { if (fu < fv) { hi = v; v = u; fv = fu; u = hi - g * (hi - lo); fu = cost(u, e, m, ns, k); } else { lo = u; u = v; fu = fv; v = lo + g * (hi - lo); fv = cost(v, e, m, ns, k); } } sum += exp(0.5 * (lo + hi)); }
    R = sum / 5; }
  return R; }
/* fit of the start rule: T[scatter][galaxy][start size] in float, X[4][galaxy]; lt marks the light galaxies when they have a scatter of their own (two = 1) */
typedef struct { int n, nq, nt, two; const float *T; const double *X; const int *lt; double q0, dq; const double *lo, *hi; } F;
static double value(const F *f, const double *th, int *kh, int *kl) {
  float a[2][8]; memset(a, 0, sizeof a); for (int i = 0; i < f->n; i++) { double q = th[0] * f->X[i] + th[1] * f->X[f->n + i] + th[2] * f->X[2 * f->n + i] + th[3] * f->X[3 * f->n + i]; q = (q - f->q0) / f->dq; q = q < 0 ? 0 : q > f->nq - 1 ? f->nq - 1 : q; int j = (int)(q + 0.5); const float *t = f->T + (long)i * f->nq * f->nt + (long)j * f->nt; float *b = a[f->two && f->lt[i]]; for (int k = 0; k < f->nt; k++) b[k] += t[k]; }
  int h = 0, l = 0; for (int k = 1; k < f->nt; k++) { if (a[0][k] < a[0][h]) h = k; if (a[1][k] < a[1][l]) l = k; } *kh = h; *kl = f->two ? l : h; return (double)a[0][h] + (f->two ? a[1][l] : 0); }
double fit(const F *f, const double *TH, int ng, double *out) {                         /* TH: ng rules of 4 numbers; the five best places apart are refined by halving steps */
  enum { K = 40 }; double v[K]; int id[K], m = 0, kh, kl; for (int g = 0; g < ng; g++) { double c = value(f, TH + 4 * g, &kh, &kl); if (m < K || c < v[m - 1]) { int j = m < K ? m++ : K - 1; while (j > 0 && v[j - 1] > c) { v[j] = v[j - 1]; id[j] = id[j - 1]; j--; } v[j] = c; id[j] = g; } }
  int keep[5], nk = 0; double top = 1e300; for (int j = 0; j < m && nk < 5; j++) { int ok = 1; for (int z = 0; z < nk; z++) { double d = 0; for (int c = 0; c < 4; c++) { double e = fabs(TH[4 * id[j] + c] - TH[4 * keep[z] + c]); if (e > d) d = e; } if (d <= 0.3) ok = 0; } if (ok) keep[nk++] = id[j]; }
  static const double D[16][4] = {{-1, 0, 0, 0}, {1, 0, 0, 0}, {0, -1, 0, 0}, {0, 1, 0, 0}, {0, 0, -1, 0}, {0, 0, 1, 0}, {0, 0, 0, -1}, {0, 0, 0, 1}, {-1, 0, -1, 0}, {-1, 0, 1, 0}, {1, 0, -1, 0}, {1, 0, 1, 0}, {0, 0, -1, -1}, {0, 0, 1, -1}, {0, 0, -1, 1}, {0, 0, 1, 1}};
  for (int z = 0; z < nk; z++) { double th[4], st[4] = {0.08, 0.25, 0.12, 0.15}; memcpy(th, TH + 4 * keep[z], sizeof th); int bh, bl; double w = value(f, th, &bh, &bl);
    for (int it = 0; it < 24; it++) { double bv = 1e300, bt[4]; int h = 0, l = 0; for (int d = 0; d < 16; d++) { double q[4]; for (int c = 0; c < 4; c++) { q[c] = th[c] + D[d][c] * st[c]; q[c] = q[c] < f->lo[c] ? f->lo[c] : q[c] > f->hi[c] ? f->hi[c] : q[c]; } double c = value(f, q, &kh, &kl); if (c < bv) { bv = c; memcpy(bt, q, sizeof q); h = kh; l = kl; } }
      if (bv < w - 1e-3) { w = bv; memcpy(th, bt, sizeof th); bh = h; bl = l; } else for (int c = 0; c < 4; c++) st[c] /= 2; if (st[0] < 0.01) break; }
    if (w < top) { top = w; memcpy(out, th, sizeof th); out[4] = bh; out[5] = bl; } }
  return top; }
