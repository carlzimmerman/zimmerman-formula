/* UNL3, galaxies: GWP1's program for galaxies (gwp_galaxy.c, its text as it stands) with one thing added: the loss may take the rate of the
   touches of sets J and P in the mean, 0.075 beta rho at each place, in place of one time tau for all places. GWP1's core (gwp_heq4.c) is
   included unchanged from its own folder. With rate = 0 this file is GWP1's program line for line.
   form 1: loss everywhere; form 2: only where the push holds (the clause).
   Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. */
#include "gwp_heq4.c"
/* cold density in the window r (1 - win) .. r (1 + win) that holds the mass M */
static double dens_of(double M, double r, double win) {
  double a = 1 + win, b = 1 - win;
  return M / (4.1887902047863905 * r * r * r * (a * a * a - b * b * b));
}
long slow(const Par *P, double ta, double tb, double *R, double *v, const double *m, const int *reg, const double *TD, const double *Tw, double *E, double *L2, double jj, double tau, double win, double *met, double *lost, double rate) {
  static double ac[NM], sm[NM + 1], sv[NM + 1], sr[NM + 1], srr[NM + 1], srv[NM + 1], V[NM], RHO[NM]; static int id[NM];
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
    if (tau > 1e8 && rate <= 0) continue; /* no loss: exactly HEQ4's program (GWP1's departure E3) */
    sm[0] = sv[0] = sr[0] = srr[0] = srv[0] = 0;
    for (int k = 0; k < n; k++) { i = id[k]; sm[k + 1] = sm[k] + m[i]; sv[k + 1] = sv[k] + m[i] * v[i]; sr[k + 1] = sr[k] + m[i] * R[i]; srr[k + 1] = srr[k] + m[i] * R[i] * R[i]; srv[k + 1] = srv[k] + m[i] * R[i] * v[i]; }
    double f = exp(-h / tau);
    for (int k = 0, a = 0, b = 0; k < n; k++) {
      double r = R[id[k]];
      while (R[id[a]] < r * (1 - win)) a++;
      while (b < n && R[id[b]] <= r * (1 + win)) b++;
      double M = sm[b] - sm[a], x = (sr[b] - sr[a]) / M, u = (sv[b] - sv[a]) / M, xx = (srr[b] - srr[a]) / M - x * x, xu = (srv[b] - srv[a]) / M - x * u;
      V[k] = u + (b - a > 2 && xx > 1e-9 * r * r ? xu / xx * (r - x) : 0); /* straight line through the neighbours, so that a stream that spreads is not slowed (HEQ5's departure E1) */
      if (rate > 0) RHO[k] = dens_of(M, r, win);
    }
    for (int k = 0; k < n; k++) {
      i = id[k];
      int hold = P->form < 1.5 || (E[i] > 0 && E[i] < P->Ec * (1 - 1e-9) && (P->sc > 1e8 || SG[i] < P->sc));
      double fi = rate > 0 ? exp(-h * rate * RHO[k]) : f; /* UNL3: the touches' rate at this place */
      double u = hold ? V[k] + (v[i] - V[k]) * fi : v[i];
      *lost += .5 * m[i] * (v[i] * v[i] - u * u);
      if (L2[i] >= 0 && v[i] > 0) met[i] = 1;
      if (hold && met[i] && L2[i] > 0) { *lost += .5 * m[i] * L2[i] * (1 - fi * fi) / (R[i] * R[i]); L2[i] *= fi * fi; }
      v[i] = u;
    }
  }
  return st;
}
/* known answer 3: the density the loss reads, for sheets at radii R (any order) with masses m. The window search is the one above, written once more;
   the density line is the same function. */
void unl3_dens(int n, const double *R, const double *m, double win, double *rho) {
  static double sm[NM + 1]; static int id[NM];
  for (int i = 0; i < n; i++) id[i] = i;
  qsort(id, n, sizeof(int), (KEY = R, cmp));
  sm[0] = 0;
  for (int k = 0; k < n; k++) sm[k + 1] = sm[k] + m[id[k]];
  for (int k = 0, a = 0, b = 0; k < n; k++) {
    double r = R[id[k]];
    while (R[id[a]] < r * (1 - win)) a++;
    while (b < n && R[id[b]] <= r * (1 + win)) b++;
    rho[id[k]] = dens_of(sm[b] - sm[a], r, win);
  }
}
