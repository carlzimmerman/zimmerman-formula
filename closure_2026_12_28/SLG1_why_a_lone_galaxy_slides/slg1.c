/* SLG1: the pull of a galaxy as shells with smooth angular shapes, l up to LM. dep: puts points on shells; ev: value and slope of up to two fields at the points. Schmidt's real harmonics: P_l(cos of the angle between a and b) = sum over m of S_lm(a) S_lm(b) */
#include <math.h>
#define LM 8
static void leg(int L, double z, double q[LM + 2][LM + 2]) { /* q[l][m]: m-th slope of P_l at z */
  for (int l = 0; l <= L; l++) for (int m = 0; m <= L + 1; m++) q[l][m] = 0;
  q[0][0] = 1; if (L) { q[1][0] = z; q[1][1] = 1; }
  for (int l = 2; l <= L; l++) { q[l][0] = ((2 * l - 1) * z * q[l - 1][0] - (l - 1) * q[l - 2][0]) / l; for (int m = 1; m <= l; m++) q[l][m] = q[l - 2][m] + (2 * l - 1) * q[l - 1][m - 1]; } }
static void nrm(int L, double c[LM + 1][LM + 1]) { for (int l = 0; l <= L; l++) for (int m = 0; m <= l; m++) { double f = m ? 2. : 1.; for (int k = l - m + 1; k <= l + m; k++) f /= k; c[l][m] = sqrt(f); } }
/* the (L+1)^2 shapes at a unit vector and, if g, their slopes along the sphere */
static void shp(int L, double c[LM + 1][LM + 1], const double *n, double *s, double (*g)[3]) {
  double q[LM + 2][LM + 2], C[LM + 2], D[LM + 2]; leg(L, n[2], q); C[0] = 1; D[0] = 0;
  for (int m = 1; m <= L; m++) { C[m] = C[m - 1] * n[0] - D[m - 1] * n[1]; D[m] = D[m - 1] * n[0] + C[m - 1] * n[1]; }
  int k = 0; for (int l = 0; l <= L; l++) for (int m = 0; m <= l; m++) for (int b = 0; b < (m ? 2 : 1); b++, k++) {
    double e = b ? D[m] : C[m], a = c[l][m]; s[k] = a * q[l][m] * e;
    if (g) { double gx = 0, gy = 0, gz = a * q[l][m + 1] * e; if (m) { double u = b ? D[m - 1] : C[m - 1], w = b ? C[m - 1] : -D[m - 1]; gx = a * q[l][m] * m * u; gy = a * q[l][m] * m * w; }
      double d = gx * n[0] + gy * n[1] + gz * n[2]; g[k][0] = gx - d * n[0]; g[k][1] = gy - d * n[1]; g[k][2] = gz - d * n[2]; } } }
void shapes(long n, const double *u, int L, double *s, double *g) { double c[LM + 1][LM + 1]; nrm(L, c); int K = (L + 1) * (L + 1); for (long i = 0; i < n; i++) shp(L, c, u + 3 * i, s + K * i, (double(*)[3])(g + 3 * K * i)); }
void dep(long n, const double *x, const double *m, int L, double l0, double dl, int nr, double *out) {
  double c[LM + 1][LM + 1], s[(LM + 1) * (LM + 1)]; nrm(L, c); int K = (L + 1) * (L + 1);
  for (long i = 0; i < n; i++) { if (m[i] == 0) continue; const double *p = x + 3 * i; double r = sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) + 1e-12, u[3] = {p[0] / r, p[1] / r, p[2] / r}, t = (log(r) - l0) / dl;
    if (t < 0) t = 0; if (t > nr - 1.000001) t = nr - 1.000001; int k = (int)t; t -= k; shp(L, c, u, s, 0); double a = m[i] * (1 - t), b = m[i] * t; for (int j = 0; j < K; j++) { out[k * K + j] += a * s[j]; out[(k + 1) * K + j] += b * s[j]; } } }
/* f, d: value and radial slope of field a at shell k, shape j: f[(a*nr+k)*K+j]; out: slope of field a at the points, 3 numbers each */
void ev(long n, const double *x, int L, double l0, double dl, int nr, int na, const double *f, const double *d, double *out) {
  double c[LM + 1][LM + 1], s[(LM + 1) * (LM + 1)], g[(LM + 1) * (LM + 1)][3]; nrm(L, c); int K = (L + 1) * (L + 1); double r0 = exp(l0);
  for (long i = 0; i < n; i++) { const double *p = x + 3 * i; double r = sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) + 1e-12, u[3] = {p[0] / r, p[1] / r, p[2] / r}, t = (log(r) - l0) / dl, sc = 1;
    if (t < 0) { t = 0; sc = r / r0; } if (t > nr - 1.000001) t = nr - 1.000001; int k = (int)t; t -= k; shp(L, c, u, s, g); double ri = 1 / (r > r0 ? r : r0);
    for (int a = 0; a < na; a++) { const double *f0 = f + (a * nr + k) * K, *f1 = f0 + K, *d0 = d + (a * nr + k) * K, *d1 = d0 + K; double R = 0, T[3] = {0, 0, 0};
      for (int j = 0; j < K; j++) { double ff = (1 - t) * f0[j] + t * f1[j]; R += ((1 - t) * d0[j] + t * d1[j]) * s[j]; T[0] += ff * g[j][0]; T[1] += ff * g[j][1]; T[2] += ff * g[j][2]; }
      for (int q = 0; q < 3; q++) out[(i * na + a) * 3 + q] = sc * R * u[q] + T[q] * ri; } } }
