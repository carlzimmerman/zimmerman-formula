/* LTS1. First part, unchanged: slg1.c of lane SLG1 (as on 28 December 2026), smooth shells. Second part: charge by kind, and the meetings of GRH6, section 3. */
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

/* ==== kinds: 0 stars and broken, 1 settled in this galaxy, 2 settled in the cluster */
void depk(long n, const double *x, const double *m, const long *kd, int L, double l0, double dl, int nr, double *out) {
  double c[LM + 1][LM + 1], s[(LM + 1) * (LM + 1)]; nrm(L, c); int K = (L + 1) * (L + 1);
  for (long i = 0; i < n; i++) { const double *p = x + 3 * i; double r = sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) + 1e-12, u[3] = {p[0] / r, p[1] / r, p[2] / r}, t = (log(r) - l0) / dl;
    if (t < 0) t = 0; if (t > nr - 1.000001) t = nr - 1.000001; int k = (int)t; t -= k; shp(L, c, u, s, 0); double a = m[i] * (1 - t), b = m[i] * t, *o = out + (kd[i] * nr + k) * K; for (int j = 0; j < K; j++) { o[j] += a * s[j]; o[K + j] += b * s[j]; } } }
/* fields 0: pull of all (potential over G), 1 and 2: y of the two pushes; out: -G slope of 0, and for kinds 1, 2 the slope of their y */
void acck(long n, const double *x, const long *kd, int L, double l0, double dl, int nr, const double *f, const double *d, double G, double *out) {
  double c[LM + 1][LM + 1], s[(LM + 1) * (LM + 1)], g[(LM + 1) * (LM + 1)][3]; nrm(L, c); int K = (L + 1) * (L + 1); double r0 = exp(l0);
  for (long i = 0; i < n; i++) { const double *p = x + 3 * i; double r = sqrt(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]) + 1e-12, u[3] = {p[0] / r, p[1] / r, p[2] / r}, t = (log(r) - l0) / dl, sc = 1;
    if (t < 0) { t = 0; sc = r / r0; } if (t > nr - 1.000001) t = nr - 1.000001; int k = (int)t; t -= k; shp(L, c, u, s, g); double ri = 1 / (r > r0 ? r : r0); for (int q = 0; q < 3; q++) out[3 * i + q] = 0;
    for (int h = 0; h < 2; h++) { int a = h ? (int)kd[i] : 0; if (h && !a) break; const double *f0 = f + (a * nr + k) * K, *f1 = f0 + K, *d0 = d + (a * nr + k) * K, *d1 = d0 + K; double R = 0, T[3] = {0, 0, 0}, w = h ? 1 : -G;
      for (int j = 0; j < K; j++) { double ff = (1 - t) * f0[j] + t * f1[j]; R += (h && sc == 1 ? (f1[j] - f0[j]) * ri / dl : (1 - t) * d0[j] + t * d1[j]) * s[j]; T[0] += ff * g[j][0]; T[1] += ff * g[j][1]; T[2] += ff * g[j][2]; }      /* the push: exact slope of the energy as the shells have it */
      for (int q = 0; q < 3; q++) out[3 * i + q] += w * (sc * R * u[q] + T[q] * ri); } } }

/* ==== meetings. st: 0 broken, 1, 2 as above. Per bit: rg, rc at rest as seen from the galaxy and from the cluster; Hg, Hc height of its place in the two; yg, yc depth of the two pushes (speed limit).
   All bits weigh the same, so a pair has w^2/4 per mass to pay with. o: wb, share lost at a touch, speed limit, heal (0 no, 1 pays, 2 free), pay for a break, old (GIC3's meetings), over (bits change halo at a slow touch) */
static unsigned long long S_ = 88172645463325252ULL;
static double U(void) { S_ ^= S_ << 13; S_ ^= S_ >> 7; S_ ^= S_ << 17; return (S_ >> 11) * 0x1p-53; }
static double Z(void) { double a = U(), b = U(); return sqrt(-2 * log(a + 1e-300)) * cos(6.283185307179586 * b); }
void seed(long s) { S_ = 88172645463325252ULL ^ ((unsigned long long)(s + 1) * 0x9E3779B97F4A7C15ULL); for (int k = 0; k < 50; k++) U(); }
#define HT(i, k) ((k) == 1 ? Hg[i] : Hc[i])
#define RS(i, k) (((k) == 1 ? rg[i] : rc[i]) > .5)
#define DP(i, k) ((k) == 1 ? yg[i] : yc[i])
void own(long n, const long *ord, int nb, const long *nbr, const double *odds, double *v, long *st, const double *rg, const double *rc, const double *Hg, const double *Hc, const double *yg, const double *yc, const double *o, double *cnt) {
  double wb2 = o[0] * o[0], q = o[1], lam = o[2]; int heal = (int)o[3], pay = (int)o[4], over = (int)o[6];
  for (long k = 0; k < n; k++) { long i = ord[k]; if (U() >= .5 * odds[i]) continue; long j = nbr[i * nb + (long)(U() * nb)]; double *a = v + 3 * i, *b = v + 3 * j, d[3], w2 = 0; for (int c = 0; c < 3; c++) { d[c] = a[c] - b[c]; w2 += d[c] * d[c]; }
    long si = st[i], sj = st[j]; double s = 1;
    if (!si && !sj) { cnt[0]++; continue; }                                                                                      /* N2 */
    if (!si || !sj) { if (!heal || w2 >= wb2 / 4) { cnt[1]++; continue; }                                                          /* N3 */
      long z = si ? j : i, to = si ? si : sj; double f = (1 - q) * (1 - q) * w2, h = HT(z, to); if (heal == 1 && h > 0) { if (f < 4 * h) { cnt[2]++; continue; } f -= 4 * h; } s = sqrt(f / (w2 + 1e-300)); st[z] = to; cnt[3]++; }   /* T1, T3 */
    else if (w2 < wb2) { if (si != sj && (RS(i, si) || RS(j, sj))) { cnt[4]++; continue; }                                          /* N4 */
      if (lam > 0 && w2 < lam * .5 * (DP(i, si) + DP(j, sj))) { cnt[5]++; continue; } s = 1 - q; cnt[6]++;                            /* speed limit; T1 */
      if (si != sj && over) { double di = HT(i, sj) - HT(i, si), dj = HT(j, si) - HT(j, sj); if (di <= dj && di < 0) { st[i] = sj; cnt[7 + (sj == 1)]++; } else if (dj < di && dj < 0) { st[j] = si; cnt[7 + (si == 1)]++; } } }   /* T4 */
    else { int mi = !RS(i, si), mj = !RS(j, sj); if (!mi && !mj) continue; double hi = HT(i, si), hj = HT(j, sj), cost = pay ? (mi && hi < 0 ? -hi : 0) + (mj && hj < 0 ? -hj : 0) : 0;
      if (w2 < 4 * cost) { cnt[9]++; continue; } s = sqrt(1 - 4 * cost / w2); if (mi) { st[i] = 0; cnt[10]++; } if (mj) { st[j] = 0; cnt[10]++; } }                                /* B1, B2 */
    for (int c = 0; c < 3; c++) { a[c] -= .5 * (1 - s) * d[c]; b[c] += .5 * (1 - s) * d[c]; } } }
/* the cluster's charge: lo, se, ga: shares that are loose, settled in the cluster, settled in other galaxies, the rest broken; sg its random speed (loose times hot; settled times still); ln line of rest there; yl depth of the cluster's push; mov: odds that charge in another galaxy moves. ev[i]: what became of bit i (for the known answers) */
void sea(long n, const double *odds, double *v, long *st, const double *rg, const double *rc, const double *Hg, const double *Hc, const double *yg, const double *yc, const double *lo, const double *se, const double *ga, const double *sg, const double *ln, const double *yl, double mov, double hot, double still, const double *o, double *cnt) {
  double wb2 = o[0] * o[0], q = o[1], lam = o[2]; int heal = (int)o[3], pay = (int)o[4], old = (int)o[5], over = (int)o[6];
  for (long i = 0; i < n; i++) { if (U() >= odds[i]) continue; cnt[11]++; double t = U(); int k = t < lo[i] ? 0 : t < lo[i] + se[i] ? 1 : t < lo[i] + se[i] + ga[i] ? 2 : 3; long si = st[i];
    double *a = v + 3 * i, d[3], w2 = 0, u2 = 0, f = sg[i] * (k == 0 ? hot : k == 1 ? still : 1), e = 0; for (int c = 0; c < 3; c++) { double u = f * Z(); u2 += u * u; d[c] = a[c] - u; w2 += d[c] * d[c]; }
    if (!si) { if (heal && over && k < 2 && w2 < wb2 / 4) { long to = k == 1 || Hc[i] < Hg[i] ? 2 : 1; double g = (1 - q) * (1 - q) * w2, h = HT(i, to); if (heal == 1 && h > 0) { if (g < 4 * h) continue; g -= 4 * h; } e = .5 * (1 - sqrt(g / (w2 + 1e-300))); st[i] = to; cnt[12]++; } }
    else if (k == 3) { if (!old && w2 < wb2 / 4) { e = .5 * q; cnt[13]++; } }
    else { int im = !RS(i, si), pm = k == 2 ? U() < mov : (k == 0 && !old) ? 1 : u2 > ln[i] * ln[i], same = si == 2 && k == 1;
      if (w2 < wb2) { int go = (k == 0 && !old) || same || (im && pm); if (go && !(lam > 0 && w2 < lam * .5 * (DP(i, si) + (k == 2 ? DP(i, si) : yl[i])))) { e = .5 * q; cnt[14]++; if (over && si == 1 && k == 1 && Hc[i] < Hg[i]) { st[i] = 2; cnt[15]++; } } }
      else if (im) { double h = HT(i, si), c0 = pay && h < 0 ? -h : 0, c1 = !pay || k == 0 || !pm ? 0 : k == 1 ? 1e30 : c0; if (w2 >= 4 * (c0 + c1)) { st[i] = 0; e = .5 * (1 - sqrt(1 - 4 * (c0 + c1) / w2)); cnt[16 + k]++; } else cnt[19]++; }
      else cnt[20]++; }
    for (int c = 0; c < 3; c++) a[c] -= e * d[c]; } }
