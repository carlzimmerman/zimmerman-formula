/* ENV2: per-lens ring sums. Sources sorted by square cells of side h in (ra shifted, dec), radians. For each lens and ring: w e_t, w e_x, w, w^2, w e_t(rotated), sources.
   e_t = -(e1 cos2p + s2 e2 sin2p), e_x = e1 sin2p - s2 e2 cos2p, p = angle of (dRA cosDec, dDec). Lens sums are multiplied by k(z_lens) and k^2 by the caller. */
#include <math.h>
#include <stdint.h>
#include <string.h>
#define NR 15
#define NQ 6
int rings(long i0, long i1, const double *lra, const double *ldec, const double *zcut, const double *mpc, const double *edge,
          const double *ra, const double *dec, const float *e1, const float *e2, const float *r1, const float *r2, const float *w, const float *zb, double s2,
          double a0, double d0, double h, long na, long nd, const int64_t *cell, double *out) {
  for (long i = i0; i < i1; i++) {
    double t1 = mpc[i], th = t1 * edge[NR], cd = cos(ldec[i]), e[NR + 1]; for (int q = 0; q <= NR; q++) e[q] = t1 * t1 * edge[q] * edge[q];
    double dr = th / cos(fabs(ldec[i]) + th) * 1.001; double *o = out + i * NR * NQ;
    long y0 = (long)floor((ldec[i] - th - d0) / h), y1 = (long)floor((ldec[i] + th - d0) / h), x0 = (long)floor((lra[i] - dr - a0) / h), x1 = (long)floor((lra[i] + dr - a0) / h);
    if (y0 < 0) y0 = 0; if (x0 < 0) x0 = 0; if (y1 >= nd) y1 = nd - 1; if (x1 >= na) x1 = na - 1; if (x1 < x0) continue;
    for (long y = y0; y <= y1; y++) for (long j = cell[y * na + x0]; j < cell[y * na + x1 + 1]; j++) {
      if (!(zb[j] > zcut[i])) continue;
      double dy = dec[j] - ldec[i], dx = (ra[j] - lra[i]) * cos(.5 * (dec[j] + ldec[i])), q = dx * dx + dy * dy; if (q < e[0] || q >= e[NR]) continue;
      int r = (int)(log(q / e[0]) * .5 / log(edge[1] / edge[0])); if (r > NR - 1) r = NR - 1; while (q < e[r]) r--; while (q >= e[r + 1]) r++;
      double c = (dx * dx - dy * dy) / q, s = 2 * dx * dy / q, W = w[j]; double *u = o + r * NQ; (void)cd;
      u[0] -= W * (e1[j] * c + s2 * e2[j] * s); u[1] += W * (e1[j] * s - s2 * e2[j] * c); u[2] += W; u[3] += W * W; u[4] -= W * (r1[j] * c + s2 * r2[j] * s); u[5] += 1; } }
  return 0; }
