/* NWT32 pair counter. Sources sorted by cells (rows of constant Dec, cells in shifted RA). All angles in radians.
   e_t = -(e1 cos2phi + s2 e2 sin2phi), e_x = e1 sin2phi - s2 e2 cos2phi (s2 is folded into e2 by the caller). */
#include <math.h>
#include <string.h>
#include <stdint.h>
#define NR 15
#define NB 5
#define NQ 13
static void range(double ra, double dec, double th, double ra0, double dec0, double h, int nrow, const double *wrow, const int *ncol, int r, int *c0, int *c1) {
  double d = fabs(dec) + th, c = cos(d); double dr = th / (c > 0.05 ? c : 0.05) * 1.0005;
  int a = (int)floor((ra - dr - ra0) / wrow[r]), b = (int)floor((ra + dr - ra0) / wrow[r]);
  if (a < 0) a = 0; if (b >= ncol[r]) b = ncol[r] - 1; *c0 = a; *c1 = b;
}
/* e: ns x (2*nv) floats: raw, mean-corrected, rotated, PSF (the last two may be missing) */
int run(long np, const double *pra, const double *pdec, const float *zcut, const double *th30 /* angle of 1 Mpc */, const double *k,
        int nsch, const int32_t *grp, const long *goff, double *acc,
        const double *sra, const double *sdec, const float *scd, const float *e, const float *w, const float *zb, const uint8_t *tb,
        double ra0, double dec0, double h, int nrow, const double *wrow, const int *ncol, const long *rowoff, const long *cell, const double *edge, float *pp, int nv) {
  double ed2[NR + 1], buf[NR][NB][NQ];
  for (long i = 0; i < np; i++) {
    double t1 = th30[i], th = t1 * edge[NR], cd = cos(pdec[i]); for (int q = 0; q <= NR; q++) ed2[q] = t1 * t1 * edge[q] * edge[q];
    memset(buf, 0, sizeof buf); float zc = zcut[i]; double rmax = ed2[NR], rmin = ed2[0];
    int r0 = (int)floor((pdec[i] - th - dec0) / h), r1 = (int)floor((pdec[i] + th - dec0) / h); if (r0 < 0) r0 = 0; if (r1 >= nrow) r1 = nrow - 1;
    for (int r = r0; r <= r1; r++) {
      int c0, c1; range(pra[i], pdec[i], th, ra0, dec0, h, nrow, wrow, ncol, r, &c0, &c1); if (c1 < c0) continue;
      long a = cell[rowoff[r] + c0], b = cell[rowoff[r] + c1 + 1];
      for (long j = a; j < b; j++) {
        if (zb[j] <= zc) continue;
        double dy = sdec[j] - pdec[i], dx = (sra[j] - pra[i]) * 0.5 * (cd + scd[j]), r2 = dx * dx + dy * dy;
        if (r2 >= rmax || r2 < rmin) continue;
        int q = NR - 1; while (r2 < ed2[q]) q--;
        double ir = w[j] / r2, c2 = (dx * dx - dy * dy) * ir, s2 = 2 * dx * dy * ir; double *u = buf[q][tb[j]]; const float *ee = e + 2 * nv * j;
        u[0] += w[j]; u[1] += (double)w[j] * w[j]; u[2] += 1;
        u[3] -= c2; u[4] -= s2;
        for (int v = 0; v < nv; v++) { u[5 + 2 * v] -= ee[2 * v] * c2 + ee[2 * v + 1] * s2; u[6 + 2 * v] += ee[2 * v] * s2 - ee[2 * v + 1] * c2; }
      }
    }
    double k1 = k[i], k2 = k1 * k1;
    for (int q = 0; q < NR; q++) for (int t = 0; t < NB; t++) { double *u = buf[q][t]; if (u[2] == 0) continue; u[0] *= k2; u[1] *= k2; for (int m = 3; m < NQ; m++) u[m] *= k1;
        for (int s = 0; s < nsch; s++) { int32_t g = grp[(long)s * np + i]; if (g < 0) continue; double *A = acc + (goff[s] + g) * NR * NB * NQ + (q * NB + t) * NQ; for (int m = 0; m < NQ; m++) A[m] += u[m]; } }
    if (pp) for (int q = NR - 3; q < NR; q++) for (int t = 0; t < NB; t++) { double *u = buf[q][t]; float *o = pp + 6 * i; o[0] += u[0]; o[1] += u[3]; o[2] += u[4]; o[3] += u[5]; o[4] += u[6]; o[5] += u[7]; }
  }
  return 0;
}
/* counts of all sources between two radii (Mpc) */
int count(long np, const double *pra, const double *pdec, const double *th30, double rin, double rout, const double *sra, const double *sdec, const float *scd,
          double ra0, double dec0, double h, int nrow, const double *wrow, const int *ncol, const long *rowoff, const long *cell, int32_t *out) {
  for (long i = 0; i < np; i++) { double th = th30[i] * rout, hi = th * th, lo = th30[i] * rin, cd = cos(pdec[i]); lo *= lo; int n = 0;
    int r0 = (int)floor((pdec[i] - th - dec0) / h), r1 = (int)floor((pdec[i] + th - dec0) / h); if (r0 < 0) r0 = 0; if (r1 >= nrow) r1 = nrow - 1;
    for (int r = r0; r <= r1; r++) { int c0, c1; range(pra[i], pdec[i], th, ra0, dec0, h, nrow, wrow, ncol, r, &c0, &c1); if (c1 < c0) continue;
      for (long j = cell[rowoff[r] + c0], b = cell[rowoff[r] + c1 + 1]; j < b; j++) { double dy = sdec[j] - pdec[i], dx = (sra[j] - pra[i]) * 0.5 * (cd + scd[j]), r2 = dx * dx + dy * dy; n += (r2 < hi) & (r2 >= lo); } }
    out[i] = n; }
  return 0;
}
/* paint a tangential shear gamma = amp k (R/Mpc)^-1 around every lens on the sources behind it (control C2) */
int paint(long np, const double *pra, const double *pdec, const float *zcut, const double *th30, const double *k, double amp, double rmaxMpc, const double *sra, const double *sdec, const float *scd, float *e, const float *zb,
          double ra0, double dec0, double h, int nrow, const double *wrow, const int *ncol, const long *rowoff, const long *cell) {
  for (long i = 0; i < np; i++) { double t1 = th30[i], th = t1 * rmaxMpc, cd = cos(pdec[i]);
    int r0 = (int)floor((pdec[i] - th - dec0) / h), r1 = (int)floor((pdec[i] + th - dec0) / h); if (r0 < 0) r0 = 0; if (r1 >= nrow) r1 = nrow - 1;
    for (int r = r0; r <= r1; r++) { int c0, c1; range(pra[i], pdec[i], th, ra0, dec0, h, nrow, wrow, ncol, r, &c0, &c1); if (c1 < c0) continue;
      for (long j = cell[rowoff[r] + c0], b = cell[rowoff[r] + c1 + 1]; j < b; j++) { if (zb[j] <= zcut[i]) continue; double dy = sdec[j] - pdec[i], dx = (sra[j] - pra[i]) * 0.5 * (cd + scd[j]), r2 = dx * dx + dy * dy;
        if (r2 >= th * th || r2 < 1e-14) continue; double g = amp * k[i] / (sqrt(r2) / t1); e[8 * j] -= g * (dx * dx - dy * dy) / r2; e[8 * j + 1] -= g * 2 * dx * dy / r2; } } }
  return 0;
}
