/* ENV3: for each lens the sum over halos of the tabulated ring-mean excess surface density of a halo seen off-centre. Periodic box, halos sorted by square cells. */
#include <math.h>
#include <stdint.h>
#define NR 15
#define RS 16
int run(long n, const double *X, const double *Z, const double *lr, const int64_t *own, const double *hx, const double *hy, const double *hz, const double *m, const int32_t *mi, const int64_t *id,
        double L, long nc, const int64_t *cell, double reach, double win, const float *T, double lnr0, double st, double ld0, double sd, long nlr, long nld, double *out) {
  double hc = L / nc;
  for (long i = 0; i < n; i++) {
    double rr = exp(lnr0 + st * (lr[i] + RS * (NR - 1) + RS / 2)) + reach; long k = (long)(rr / hc) + 1; int all = 2 * k + 1 >= nc;        /* this lens's own outermost ring edge plus the halo's reach */
    double x = X[2 * i], y = X[2 * i + 1], *o = out + i * NR; long cx = (long)(x / hc), cy = (long)(y / hc), l0 = (long)lr[i]; double fr = lr[i] - l0;
    for (long a = all ? 0 : cx - k; a <= (all ? nc - 1 : cx + k); a++) for (long b = all ? 0 : cy - k; b <= (all ? nc - 1 : cy + k); b++) {
      long q = ((a % nc + nc) % nc) * nc + (b % nc + nc) % nc;
      for (long j = cell[q]; j < cell[q + 1]; j++) {
        double dx = hx[j] - x, dy = hy[j] - y; dx -= L * nearbyint(dx / L); dy -= L * nearbyint(dy / L); double d2 = dx * dx + dy * dy; if (d2 > rr * rr || id[j] == own[i]) continue;
        if (win > 0) { double dz = hz[j] - Z[i]; dz -= L * nearbyint(dz / L); if (fabs(dz) > win) continue; }
        double ld = (.5 * log(d2 + 1e-12) - ld0) / sd; if (ld < 0) ld = 0; if (ld > nld - 1.001) ld = nld - 1.001; long e = (long)ld; double f = ld - e, w = m[j], c00 = w * (1 - f) * (1 - fr), c01 = w * f * (1 - fr), c10 = w * (1 - f) * fr, c11 = w * f * fr;
        const float *t = T + (mi[j] * nlr + l0) * nld + e;
        for (int r = 0; r < NR; r++) { const float *u = t + RS * r * nld; o[r] += c00 * u[0] + c01 * u[1] + c10 * u[nld] + c11 * u[nld + 1]; } } } }
  return 0; }
