/* GWP1, galaxies: HEQ4's core (copied) with a push that gives way: never above Ec (rule A), or times 1/(1+(s/sc)^8), s the random speed at the place (rule B). HEQ4 core: round shells of cold charge under the threshold clock. kpc, km/s, Msun, time kpc/(km/s).
   In a round body the flux follows from the charge inside, so the push is local: flux(E) = max(D0, E/(1+E)) + eps E.
   Borders R[i] with charge q[i] inside; b[i] is the charge that moves with border i. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define NM 20000
typedef struct {
  double G, a0, Mb, ah, lam, ratio, X, rmin, cdt, dtmax, tab0, dtab, push, eps, Om, H0, rhoc0, rhob0, xR;
  int n, nreg, ntab, expand, spread, pad;
  double Ec, sc, form;
} Par;
static double FAC = 1; /* rule B's factor at the place being asked */
static double tab(const double *T, const Par *P, double t) {
  double q = (t - P->tab0) / P->dtab;
  if (q < 0) q = 0;
  if (q > P->ntab - 1.001) q = P->ntab - 1.001;
  int i = (int)q;
  return T[i] + (q - i) * (T[i + 1] - T[i]);
}
/* push for a flux D; dE = dE/dD */
double push_of(double D, double D0, double eps, double *dE) {
  if (D <= D0) { *dE = 0; return 0; }
  double E = (D - D0) / eps;
  *dE = 1 / eps;
  if (D0 >= 1 || E <= D0 / (1 - D0)) return E;
  /* E/(1+E) + eps E = D */
  double b = 1 + eps - D;
  E = (-b + sqrt(b * b + 4 * eps * D)) / (2 * eps);
  if (b > 0) E = 2 * D / (b + sqrt(b * b + 4 * eps * D));
  *dE = 1 / (1 / ((1 + E) * (1 + E)) + eps);
  return E;
}
static double a3_of(const Par *P, double t) { /* scale factor cubed */
  double s = sinh(1.5 * sqrt(1 - P->Om) * P->H0 * t);
  return P->Om / (1 - P->Om) * s * s;
}
static double mean_c(const Par *P, double t) { /* mean density of the cold charge */
  if (!P->expand) return 0;
  return P->rhoc0 / a3_of(P, t);
}
/* acceleration of a border or sheet at r with charge q inside, qr of it from the region */
static inline double acc(const Par *P, double r, double q, double qr, double D0, double w, double rho, double at, double *E, double *om2) {
  double f = r / (r + P->ah), B = w * P->Mb * f * f, dE, D;
  if (P->spread) { /* ordinary matter that does not gather stays at the mean density (HSF1); the gathered share is taken evenly from its region */
    double c = r / at, e = c / P->xR;
    if (P->spread == 1) B += 4 * M_PI / 3 * P->rhob0 * c * c * c - w * P->Mb * (e < 1 ? e * e * e : 1);
    else B += (1 - w) * q / P->ratio + w * (4 * M_PI / 3 * P->rhob0 * c * c * c - P->Mb * (e < 1 ? e * e * e : 1)); /* addendum A1: rides until the galaxy gathers, then blown out */
  } else if (P->ratio < 1e29) B += (q - w / P->X * qr) / P->ratio; /* or it rides with the cold charge (HSF1B) */
  D = P->G * (q - 4 * M_PI / 3 * rho * r * r * r) / (P->a0 * r * r);
  double e0 = push_of(D, D0, P->eps, &dE);
  if (e0 > P->Ec) { e0 = P->Ec; dE = 0; }
  *E = P->push * e0 * FAC; dE *= FAC;
  *om2 = P->a0 * dE * 2 * fabs(D) / r + 2 * P->G * (q + B) / (r * r * r);
  return P->a0 * *E - P->G * (q + B) / (r * r) + P->lam * r;
}
/* S: what meets sticks. lost: energy lost per border. returns steps */
long stick(const Par *P, double ta, double tb, double *R, double *v, const double *m, const double *q, const double *TD, const double *Tw, double *E, double *lost, double *vin, double *first) {
  static __thread double ac[NM], o2[NM], b[NM], yy[NM], ww[NM], vv[NM];
  static __thread int cnt[NM];
  int i, k, n = P->n;
  double t = ta;
  long st = 0;
  for (i = 0; i < n; i++) b[i] = .5 * (m[i] + (i < n - 1 ? m[i + 1] : 0));
  double qreg = P->nreg ? q[P->nreg - 1] : 0;
#define ACC { double D0 = tab(TD, P, t), w = tab(Tw, P, t), rho = mean_c(P, t), at = P->spread ? cbrt(a3_of(P, t)) : 1; for (i = 0; i < n; i++) ac[i] = acc(P, R[i], q[i], q[i] < qreg ? q[i] : qreg, D0, w, rho, at, E + i, o2 + i); }
  ACC;
  while (t < tb - 1e-12) {
    double h = P->dtmax;
    for (i = 0; i < n; i++) {
      double z = P->cdt / sqrt(o2[i]);
      if (z < h) h = z;
      z = .5 * P->cdt * (R[i] + .05) / (fabs(v[i]) + 1e-9);
      if (z < h) h = z;
    }
    if (P->expand && .004 * t < h) h = .004 * t;
    if (t + h > tb) h = tb - t;
    for (i = 0; i < n; i++) {
      v[i] += .5 * h * ac[i];
      R[i] += h * v[i];
      if (v[i] < -vin[i]) vin[i] = -v[i];
      if (R[i] < P->rmin) { R[i] = P->rmin; if (v[i] < 0) { lost[i] += .5 * b[i] * v[i] * v[i]; v[i] = 0; } }
    }
    k = 0;
    for (i = 0; i < n; i++) {
      yy[k] = R[i]; ww[k] = b[i]; vv[k] = v[i]; cnt[k] = 1; k++;
      while (k > 1 && yy[k - 1] < yy[k - 2]) {
        double W = ww[k - 2] + ww[k - 1];
        yy[k - 2] = (yy[k - 2] * ww[k - 2] + yy[k - 1] * ww[k - 1]) / W;
        vv[k - 2] = (vv[k - 2] * ww[k - 2] + vv[k - 1] * ww[k - 1]) / W;
        ww[k - 2] = W; cnt[k - 2] += cnt[k - 1]; k--;
      }
    }
    for (int a = 0, j = 0; j < k; a += cnt[j], j++)
      if (cnt[j] > 1) {
        for (int l = a; l < a + cnt[j]; l++) {
          double z = v[l] - vv[j];
          lost[l] += .5 * b[l] * z * z + b[l] * ac[l] * (yy[j] - R[l]);
          v[l] = vv[j]; R[l] = yy[j];
        }
        if (a < P->nreg && *first < 0) *first = t + h;
      }
    t += h; st++;
    ACC;
    for (i = 0; i < n; i++) v[i] += .5 * h * ac[i];
  }
  return st;
}
/* M: streams pass through each other; sheets of charge m on straight orbits, turned round at rmin */
static const double *KEY;
static double SG[NM];
static void stir(const Par *P, const int *id, const double *R, const double *v, const double *m, const double *L2) { /* random speed in one direction, neighbours within 5 per cent */
  static double S[NM + 1], A[NM + 1], B[NM + 1], T2[NM + 1]; int n = P->n;
  for (int k = 0; k < n; k++) { int i = id[k]; S[k + 1] = S[k] + m[i]; A[k + 1] = A[k] + m[i] * v[i]; B[k + 1] = B[k] + m[i] * v[i] * v[i]; T2[k + 1] = T2[k] + (L2[i] > 0 ? m[i] * L2[i] / (R[i] * R[i]) : 0); }
  for (int k = 0, a = 0, b = 0; k < n; k++) { double r = R[id[k]]; while (R[id[a]] < r * .95) a++; while (b < n && R[id[b]] <= r * 1.05) b++; double w = S[b] - S[a], u = (A[b] - A[a]) / w, z = (B[b] - B[a]) / w - u * u + (T2[b] - T2[a]) / w; SG[id[k]] = sqrt(z > 0 ? z / 3 : 0); }
}
static int cmp(const void *a, const void *b) { double x = KEY[*(const int *)a], y = KEY[*(const int *)b]; return x < y ? -1 : x > y; }
long pass(const Par *P, double ta, double tb, double *R, double *v, const double *m, const int *reg, const double *TD, const double *Tw, double *E, double *L2, double jj) { /* L2 below 0: has not turned round yet */
  static double ac[NM]; static int id[NM];
  int i, n = P->n; double t = ta; long st = 0;
  for (i = 0; i < n; i++) id[i] = i;
#define AC2 { KEY = R; for (i = 1; i < n; i++) { int z = id[i], j = i; while (j > 0 && R[id[j - 1]] > R[z]) { id[j] = id[j - 1]; j--; } id[j] = z; } if (P->sc < 1e8) stir(P, id, R, v, m, L2); \
    double D0 = tab(TD, P, t), w = tab(Tw, P, t), rho = mean_c(P, t), at = P->spread ? cbrt(a3_of(P, t)) : 1, c = 0, cr = 0, om = 0; \
    for (int j = 0; j < n; j++) { i = id[j]; double o; if (P->sc < 1e8) FAC = 1 / (1 + pow(SG[i] / P->sc, 8)); ac[i] = acc(P, R[i], c + .5 * m[i], cr + (reg[i] ? .5 * m[i] : 0), D0, w, rho, at, E + i, &o); \
      if (L2[i] < 0 && v[i] <= 0) { L2[i] = jj * jj * R[i] * R[i] * R[i] * (P->a0 * E[i] + P->lam * R[i] - ac[i]); } \
      if (L2[i] > 0) { ac[i] += L2[i] / (R[i] * R[i] * R[i]); o += 3 * L2[i] / (R[i] * R[i] * R[i] * R[i]); } c += m[i]; if (reg[i]) cr += m[i]; o = sqrt(o); if (o > om) om = o; double s = fabs(v[i]) / (R[i] + .05) * 2; if (s > om) om = s; } hn = P->cdt / om; }
  double hn; qsort(id, n, sizeof(int), (KEY = R, cmp)); AC2;
  while (t < tb - 1e-12) {
    double h = hn < P->dtmax ? hn : P->dtmax;
    if (P->expand && .004 * t < h) h = .004 * t;
    if (t + h > tb) h = tb - t;
    for (i = 0; i < n; i++) { v[i] += .5 * h * ac[i]; R[i] += h * v[i]; if (R[i] < P->rmin) { R[i] = 2 * P->rmin - R[i]; if (R[i] < P->rmin) R[i] = P->rmin; v[i] = fabs(v[i]); } }
    t += h; st++;
    AC2;
    for (i = 0; i < n; i++) v[i] += .5 * h * ac[i];
  }
  return st;
}
/* energy of the push field per 4 pi: a0^2/G int H(D) r^2 dr, H = int E dD, for shells with uniform charge between borders, no mean */
double field_energy(const Par *P, const double *R, const double *q, double D0, int sub) {
  double s = 0, dE; int n = P->n;
  for (int i = 0; i < n; i++) {
    double r0 = i ? R[i - 1] : 0, r1 = R[i], q0 = i ? q[i - 1] : 0, q1 = q[i], v0 = r0 * r0 * r0, v1 = r1 * r1 * r1;
    if (r1 <= r0) continue;
    for (int k = 0; k < sub; k++) {
      double r = r0 + (r1 - r0) * (k + .5) / sub, D = P->G * (q0 + (q1 - q0) * (r * r * r - v0) / (v1 - v0)) / (P->a0 * r * r), E = push_of(D, D0, P->eps, &dE), L;
      if (E <= 0) continue;
      double y0 = D0 < 1 ? D0 / (1 - D0) : 1e300;
      L = E <= y0 ? D0 * E : D0 * y0 + (E - log1p(E)) - (y0 - log1p(y0));
      L += P->eps * E * E / 2;
      s += (D * E - L) * r * r * (r1 - r0) / sub;
    }
  }
  double Rn = R[n - 1], Q = q[n - 1];  /* outside the last border */
  for (int k = 0; k < 4000; k++) { double x0 = Rn * exp(k * .002), x1 = Rn * exp((k + 1) * .002), r = .5 * (x0 + x1), D = P->G * Q / (P->a0 * r * r), E = push_of(D, D0, P->eps, &dE); if (E <= 0) break; double y0 = D0 < 1 ? D0 / (1 - D0) : 1e300, L = E <= y0 ? D0 * E : D0 * y0 + (E - log1p(E)) - (y0 - log1p(y0)); L += P->eps * E * E / 2; s += (D * E - L) * r * r * (x1 - x0); }
  return P->a0 * P->a0 / P->G * s;
}
