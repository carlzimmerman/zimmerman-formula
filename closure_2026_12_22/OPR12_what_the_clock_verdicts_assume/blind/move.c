/* OPR12 A1 blind: own integrator. One pair at a time, kick-drift-kick, each pair with its own step inside blocks of DT (so that a clock that follows the redshift is read at the right time). */
#include <math.h>
#define G 4.30091727e-6
static double GYR;
static double nf(double x) { return log1p(x) - x / (1 + x); }
static double menc(double M, double Rv, double d) { double y = d / Rv; if (y > 6) y = 6; return M * nf(y * 9) / nf(9); }
static double tab(const double *T, int nm, int nl, const double *lm, double m, double y) {
  double a = log(m), b = (log(y) + 9.5) / 12.5 * (nl - 1); int i = 0, j;
  if (a <= lm[0]) a = 0; else if (a >= lm[nm - 1]) a = nm - 1; else { while (lm[i + 1] < a) i++; a = i + (a - lm[i]) / (lm[i + 1] - lm[i]); }
  if (a > nm - 1.001) a = nm - 1.001;
  if (b < 0) b = 0;
  if (b > nl - 1.001) b = nl - 1.001;
  i = (int)a; j = (int)b; double u = a - i, v = b - j;
  return (1 - u) * ((1 - v) * T[i * nl + j] + v * T[i * nl + j + 1]) + u * ((1 - v) * T[(i + 1) * nl + j] + v * T[(i + 1) * nl + j + 1]);
}
typedef struct { double M1, M2, R1, R2, b1, b2, h1, h2, rm1, rm2, a0, mu, held, lam, eta; int kind, nm, nl; const double *T, *lm; } P_;
/* acceleration factor on x, and the pair's own step in Gyr; k: stiffness now, on: the push acts */
static double acc(const P_ *p, const double *x, double k, int on, double *h, double *dm) {
  double d2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2], d = sqrt(d2); if (d < *dm) *dm = d;
  double m1 = menc(p->M1, p->R1, d), m2 = menc(p->M2, p->R2, d), q, l1, l2, q1, q2; if (m1 < p->b1) m1 = p->b1; if (m2 < p->b2) m2 = p->b2; q = m1 + m2;
  if (p->kind && on) {
    double Q1 = m1 - p->b1, Q2 = m2 - p->b2;
    if (p->held > 0) q1 = q2 = p->held;
    else { q1 = d * sqrt(p->a0 / (G * (Q2 > 1e6 ? Q2 : 1e6))); if (q1 > p->h1) q1 = p->h1; q2 = d * sqrt(p->a0 / (G * (Q1 > 1e6 ? Q1 : 1e6))); if (q2 > p->h2) q2 = p->h2; }
    if (p->kind == 1) l1 = l2 = (1 + k * d) * exp(-k * d);
    else { l1 = tab(p->T, p->nm, p->nl, p->lm, k * p->rm1, k * d); l2 = tab(p->T, p->nm, p->nl, p->lm, k * p->rm2, k * d); }
    q -= l1 * Q1 * q2 / (1 + q2) + l2 * Q2 * q1 / (1 + q1);
  }
  *h = p->eta * sqrt((d2 + 25) * sqrt(d2 + 25) / (G * (m1 + m2))) / GYR;
  return -G * q / (d2 + 25) / d + p->lam;
}
/* kind 0 no clock, 1 one stiffness, 2 table. zt: (1+z)^1.5 at block edges */
void move(int n, double *r, double *v, const double *M1, const double *M2, const double *R1, const double *R2, const double *b1, const double *b2, const double *h1, const double *h2, const double *rm1, const double *rm2, double a0, double mu, int kind, double held, double ton, int nb, double DT, const double *zt, const double *T, int nm, int nl, const double *lm, double lam, double eta, double gyr, double *mind) {
  GYR = gyr;
  for (int p = 0; p < n; p++) {
    P_ q = {M1[p], M2[p], R1[p], R2[p], b1[p], b2[p], h1[p], h2[p], rm1[p], rm2[p], a0, mu, held, lam, eta, kind, nm, nl, T, lm}; double *x = r + 3 * p, *w = v + 3 * p, dm = 1e30;
    for (int b = 0; b < nb; b++) {
      double s = 0; int on = b * DT >= ton - 1e-9;
      while (s < DT * (1 - 1e-12)) {
        double h, h2_; double k = kind == 1 ? mu : mu * (zt[b] + (zt[b + 1] - zt[b]) * s / DT), a = acc(&q, x, k, on, &h, &dm); if (h > DT - s) h = DT - s; double H = h * GYR;
        for (int c = 0; c < 3; c++) { w[c] += .5 * H * a * x[c]; } for (int c = 0; c < 3; c++) x[c] += H * w[c];
        s += h; k = kind == 1 ? mu : mu * (zt[b] + (zt[b + 1] - zt[b]) * s / DT); a = acc(&q, x, k, on, &h2_, &dm); for (int c = 0; c < 3; c++) w[c] += .5 * H * a * x[c];
      }
    }
    mind[p] = dm;
  }
}
