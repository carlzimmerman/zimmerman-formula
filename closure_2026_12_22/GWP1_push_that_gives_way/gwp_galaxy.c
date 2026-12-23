/* GWP1, galaxies: HEQ5's loss (copied); form 1: everywhere, form 2: only where the push holds. HEQ5 side F: HEQ4's passing streams plus a slow loss: every sheet loses its motion against the common motion of its place with time tau.
   Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. */
#include "gwp_heq4.c"
long slow(const Par *P, double ta, double tb, double *R, double *v, const double *m, const int *reg, const double *TD, const double *Tw, double *E, double *L2, double jj, double tau, double win, double *met, double *lost) {
  static double ac[NM], sm[NM + 1], sv[NM + 1], sr[NM + 1], srr[NM + 1], srv[NM + 1], V[NM]; static int id[NM];
  int i, n = P->n; double t = ta; long st = 0;
  for (i = 0; i < n; i++) id[i] = i;
  double hn; qsort(id, n, sizeof(int), (KEY = R, cmp)); AC2;
  while (t < tb - 1e-12) {
    double h = hn < P->dtmax ? hn : P->dtmax;
    if (P->expand && .004 * t < h) h = .004 * t;
    if (t + h > tb) h = tb - t;
    for (i = 0; i < n; i++) { v[i] += .5 * h * ac[i]; R[i] += h * v[i]; if (R[i] < P->rmin) { R[i] = 2 * P->rmin - R[i]; if (R[i] < P->rmin) R[i] = P->rmin; v[i] = fabs(v[i]); } }
    t += h; st++;
    AC2;
    for (i = 0; i < n; i++) v[i] += .5 * h * ac[i];
    if (tau > 1e8) continue; /* no loss: exactly HEQ4's program (departure E3) */
    sm[0] = sv[0] = sr[0] = srr[0] = srv[0] = 0;
    for (int k = 0; k < n; k++) { i = id[k]; sm[k + 1] = sm[k] + m[i]; sv[k + 1] = sv[k] + m[i] * v[i]; sr[k + 1] = sr[k] + m[i] * R[i]; srr[k + 1] = srr[k] + m[i] * R[i] * R[i]; srv[k + 1] = srv[k] + m[i] * R[i] * v[i]; }
    double f = exp(-h / tau);
    for (int k = 0, a = 0, b = 0; k < n; k++) {
      double r = R[id[k]];
      while (R[id[a]] < r * (1 - win)) a++;
      while (b < n && R[id[b]] <= r * (1 + win)) b++;
      double M = sm[b] - sm[a], x = (sr[b] - sr[a]) / M, u = (sv[b] - sv[a]) / M, xx = (srr[b] - srr[a]) / M - x * x, xu = (srv[b] - srv[a]) / M - x * u;
      V[k] = u + (b - a > 2 && xx > 1e-9 * r * r ? xu / xx * (r - x) : 0); /* straight line through the neighbours, so that a stream that spreads is not slowed (departure E1) */
    }
    for (int k = 0; k < n; k++) {
      i = id[k];
      int hold = P->form < 1.5 || (E[i] > 0 && E[i] < P->Ec * (1 - 1e-9) && (P->sc > 1e8 || SG[i] < P->sc));
      double u = hold ? V[k] + (v[i] - V[k]) * f : v[i];
      *lost += .5 * m[i] * (v[i] * v[i] - u * u);
      if (L2[i] >= 0 && v[i] > 0) met[i] = 1;
      if (hold && met[i] && L2[i] > 0) { *lost += .5 * m[i] * L2[i] * (1 - f * f) / (R[i] * R[i]); L2[i] *= f * f; }
      v[i] = u;
    }
  }
  return st;
}
