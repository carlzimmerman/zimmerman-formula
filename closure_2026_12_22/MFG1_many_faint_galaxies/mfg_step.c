/* MFG1: orbits of single clusters with friction, step length set by the orbit (eta times the shorter of r/v and sqrt(r/g)). A cluster inside rstop with a friction time under 0.3 is left there.
   g on nq points in ln d (q0, dq); R: ln friction rate on (nd, nv, nm) points in ln d, ln v, ln m. out: radius at the marks. */
#include <math.h>
typedef struct { double q0, dq, eta, rstop, C; int nq, off; int n[3]; double lo[3], st[3]; } P;
static double gof(const P *p, const double *g, double ld) { double q = (ld - p->q0) / p->dq; if (q < 0) q = 0; if (q > p->nq - 1.001) q = p->nq - 1.001; int j = (int)q; double f = q - j; return g[j] * (1 - f) + g[j + 1] * f; }
static double rate(const P *p, const double *R, double ld, double v2, int im, double fm) {
  if (p->off) return 0; double y[2] = {ld, 0.5 * log(v2 + 1e-9)}, f[2]; int i[2];
  for (int k = 0; k < 2; k++) { double q = (y[k] - p->lo[k]) / p->st[k]; if (q < 0) q = 0; if (q > p->n[k] - 1.001) q = p->n[k] - 1.001; i[k] = (int)q; f[k] = q - i[k]; }
  const double *a = R + ((long)i[0] * p->n[1] + i[1]) * p->n[2] + im, *b = a + p->n[2], *c = a + (long)p->n[1] * p->n[2], *d = c + p->n[2];
  return p->C * exp((1 - f[0]) * ((1 - f[1]) * ((1 - fm) * a[0] + fm * a[1]) + f[1] * ((1 - fm) * b[0] + fm * b[1])) + f[0] * ((1 - f[1]) * ((1 - fm) * c[0] + fm * c[1]) + f[1] * ((1 - fm) * d[0] + fm * d[1]))); }
long go(const P *p, const double *g, const double *R, long n, double *x, double *v, const double *lm, int nmark, const double *mark, double *out) {
  long steps = 0;
  for (long o = 0; o < n; o++) { double *X = x + 3 * o, *V = v + 3 * o, t = 0; double q = (lm[o] - p->lo[2]) / p->st[2]; if (q < 0) q = 0; if (q > p->n[2] - 1.001) q = p->n[2] - 1.001; int im = (int)q; double fm = q - im;
    double d = sqrt(X[0] * X[0] + X[1] * X[1] + X[2] * X[2]); if (d < 5e-3) d = 5e-3; double v2 = V[0] * V[0] + V[1] * V[1] + V[2] * V[2], ld = log(d), G = gof(p, g, ld), k = rate(p, R, ld, v2, im, fm); int done = 0;
    for (int m = 0; m < nmark; m++) { while (t < mark[m] && !done) {
        double a = d / sqrt(v2 + 1e-9), b = sqrt(d / G), dt = p->eta * (a < b ? a : b); if (dt < 2e-4) dt = 2e-4; if (dt > 0.05) dt = 0.05; if (dt > mark[m] - t) dt = mark[m] - t + 1e-12;
        double e = exp(-0.5 * dt * k), w = -0.5 * dt * G / d; for (int c = 0; c < 3; c++) { V[c] = (V[c] + w * X[c]) * e; X[c] += dt * V[c]; }
        d = sqrt(X[0] * X[0] + X[1] * X[1] + X[2] * X[2]); if (d < 5e-3) d = 5e-3; v2 = V[0] * V[0] + V[1] * V[1] + V[2] * V[2]; ld = log(d); G = gof(p, g, ld); k = rate(p, R, ld, v2, im, fm);
        e = exp(-0.5 * dt * k); w = -0.5 * dt * G / d; v2 = 0; for (int c = 0; c < 3; c++) { V[c] = V[c] * e + w * X[c]; v2 += V[c] * V[c]; } t += dt; steps++;
        if (!p->off && d < p->rstop && k > 3.0 && 0.5 * v2 < G * d) done = 1; }
      out[o * nmark + m] = d; } }
  return steps; }
