/* lbl2b.c : two halos of a cold field that fall on each other head on.
   Fields on a grid in (R, z) with quadratic splines (Galerkin); the force on every bit is the exact
   slope of one discrete energy: gravity + F_1 + F_2.  Touches by the written rules.
   Built as a library; lbl2b.py drives it.  Units kpc, km/s, Msun.
   information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED */
#define ACCELERATE_NEW_LAPACK
#include <Accelerate/Accelerate.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.14159265358979323846
static const double G = 4.30197e-6, A0 = 3490.54, D0 = 0.0740741, EPS = 0.003, BW = 0.0752;
static double E1, D1, U1, GE1;

/* ------------------------------------------------------------------ the law */
static inline double Eroot(double D) {
  double B = 1.0 + EPS - D;
  return (sqrt(B * B + 4 * EPS * D) - B) / (2 * EPS);
}
static inline double Epush(double D) {
  if (D <= D0) return 0.0;
  double a = (D - D0) / EPS, r = Eroot(D);
  return a < r ? a : r;
}
static inline double dSwall(double D) {
  double t = 2 * D / D0 - 1;
  if (t <= 0 || t >= 1) return 0.0;
  return 6 * t * (1 - t) * 2 / D0;
}
static inline double Swall(double D) {
  double t = 2 * D / D0 - 1;
  if (t <= 0) return 0.0;
  if (t >= 1) return 1.0;
  return t * t * (3 - 2 * t);
}
static inline double Gfun(double E) { return log1p(E) + 1 / (1 + E) + 0.5 * EPS * E * E; }
static inline double Upush(double D) {
  if (D <= D0) return 0.0;
  if (D <= D1) return 0.5 * (D - D0) * (D - D0) / EPS;
  return U1 + Gfun(Eroot(D)) - GE1;
}
double law_E(double D) { return Epush(D); }
double law_U(double D) { return Upush(D); }
double law_S(double D) { return Swall(D); }
double law_dS(double D) { return dSwall(D); }

/* ------------------------------------------------------------------ the grid */
static int ner, nez, NR, NZ, nr, nz;     /* cells, functions, free functions */
static int nra, eza0, eza1, nza;         /* cells in the active part (where a push or wall may stand) */
static double *rt_, *zt_, *rt, *zt;      /* knots, rt[-2..ner+2] */
static double *ria, *ric, *zia, *zic;
static double *VR, *VZ, *lR, *lZ;        /* VR: NR x nr, VZ: NZ x nz */
static double *T1, *T2, *T3;
static double boxoff;                    /* phi_box - phi_free per unit mass, near the middle */
#define MAXRHS 4

static int build_side(double h, double f, double q1, double dmax, double act, double q2, double far, double *out, int *nact) {
  int n = 0;
  double x = 0, d = h;
  out[n++] = 0;
  while (x < act) {
    if (x >= f - 1e-9 && d < dmax) { d *= q1; if (d > dmax) d = dmax; }
    x += d;
    out[n++] = x;
  }
  *nact = n - 1;
  while (x < far) { d *= q2; x += d; out[n++] = x; }
  return n - 1;
}

static void eig(int n, double *K, double *M, double *w) {
  __LAPACK_int itype = 1, nn = n, lwork = -1, info, liwork = -1, iq;
  double q;
  char j = 'V', u = 'U';
  dsygvd_(&itype, &j, &u, &nn, K, &nn, M, &nn, w, &q, &lwork, &iq, &liwork, &info);
  lwork = (__LAPACK_int)q; liwork = iq;
  double *wk = malloc(sizeof(double) * lwork);
  __LAPACK_int *iwk = malloc(sizeof(__LAPACK_int) * liwork);
  dsygvd_(&itype, &j, &u, &nn, K, &nn, M, &nn, w, wk, &lwork, iwk, &liwork, &info);
  if (info) { fprintf(stderr, "eigen problem failed %d\n", (int)info); exit(1); }
  free(wk); free(iwk);
}

static inline void spl(const double *t, const double *ia, const double *ic, int e, double x, double *n, double *d) {
  double a = t[e + 1] - x, c = x - t[e];
  n[0] = a * a * ia[e]; d[0] = -2 * a * ia[e];
  n[2] = c * c * ic[e]; d[2] = 2 * c * ic[e];
  n[1] = 1 - n[0] - n[2]; d[1] = -d[0] - d[2];
}
static inline int ri(int e, int a) { int i = e - 1 + a; return i < 0 ? 0 : i; }

static double *nq[2][3], *dq[2][3], *wq;           /* splines at the z points of the active cells; weights */
static double *rn[2][3], *rd[2][3], *rw[2];        /* the same in R, merged at the axis */
static double *bufA, *bufB, *accA, *accB;

static void solve(int nrhs, const double *b, double *out, double fac);

int setup(double h, double Rf, double Ract, double Zf, double Zact, double q1, double dmax, double far) {
  E1 = D0 / (1 - D0); D1 = D0 + EPS * E1; U1 = 0.5 * EPS * E1 * E1; GE1 = Gfun(E1);
  double *tmp = malloc(sizeof(double) * 200000);
  ner = build_side(h, Rf, q1, dmax, Ract, 1.25, far, tmp, &nra);
  rt_ = calloc(ner + 6, sizeof(double)); rt = rt_ + 2;
  for (int i = 0; i <= ner; i++) rt[i] = tmp[i];
  rt[-1] = -rt[1]; rt[-2] = -rt[2]; rt[ner + 1] = rt[ner]; rt[ner + 2] = rt[ner];
  int na, nh = build_side(h, Zf, q1, dmax, Zact, 1.25, far, tmp, &na);
  nez = 2 * nh;
  zt_ = calloc(nez + 6, sizeof(double)); zt = zt_ + 2;
  for (int i = 0; i <= nh; i++) { zt[nh + i] = tmp[i]; zt[nh - i] = -tmp[i]; }
  zt[-1] = zt[-2] = zt[0]; zt[nez + 1] = zt[nez + 2] = zt[nez];
  eza0 = nh - na; eza1 = nh + na; nza = eza1 - eza0;
  free(tmp);
  NR = ner + 1; NZ = nez + 2; nr = NR - 1; nz = NZ - 2;
  ria = malloc(sizeof(double) * ner); ric = malloc(sizeof(double) * ner);
  zia = malloc(sizeof(double) * nez); zic = malloc(sizeof(double) * nez);
  for (int e = 0; e < ner; e++) { ria[e] = 1 / ((rt[e + 1] - rt[e - 1]) * (rt[e + 1] - rt[e])); ric[e] = 1 / ((rt[e + 2] - rt[e]) * (rt[e + 1] - rt[e])); }
  for (int e = 0; e < nez; e++) { zia[e] = 1 / ((zt[e + 1] - zt[e - 1]) * (zt[e + 1] - zt[e])); zic[e] = 1 / ((zt[e + 2] - zt[e]) * (zt[e + 1] - zt[e])); }
  /* one-dimensional matrices, five-point Gauss */
  static const double gx[5] = {-0.9061798459386640, -0.5384693101056831, 0, 0.5384693101056831, 0.9061798459386640};
  static const double gw[5] = {0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891};
  double *KR = calloc((size_t)NR * NR, 8), *MR = calloc((size_t)NR * NR, 8), *KZ = calloc((size_t)NZ * NZ, 8), *MZ = calloc((size_t)NZ * NZ, 8);
  for (int e = 0; e < ner; e++) for (int q = 0; q < 5; q++) {
    double L = rt[e + 1] - rt[e], x = rt[e] + 0.5 * L * (1 + gx[q]), w = 0.5 * L * gw[q] * 2 * PI * x, n[3], d[3];
    spl(rt, ria, ric, e, x, n, d);
    for (int a = 0; a < 3; a++) for (int c = 0; c < 3; c++) { int i = ri(e, a), k = ri(e, c); MR[i * NR + k] += w * n[a] * n[c]; KR[i * NR + k] += w * d[a] * d[c]; }
  }
  for (int e = 0; e < nez; e++) for (int q = 0; q < 5; q++) {
    double L = zt[e + 1] - zt[e], x = zt[e] + 0.5 * L * (1 + gx[q]), w = 0.5 * L * gw[q], n[3], d[3];
    spl(zt, zia, zic, e, x, n, d);
    for (int a = 0; a < 3; a++) for (int c = 0; c < 3; c++) { int i = e + a, k = e + c; MZ[i * NZ + k] += w * n[a] * n[c]; KZ[i * NZ + k] += w * d[a] * d[c]; }
  }
  double *K = malloc(sizeof(double) * nr * nr), *M = malloc(sizeof(double) * nr * nr);
  lR = malloc(sizeof(double) * nr); lZ = malloc(sizeof(double) * nz);
  for (int i = 0; i < nr; i++) for (int j = 0; j < nr; j++) { K[i * nr + j] = KR[i * NR + j]; M[i * nr + j] = MR[i * NR + j]; }
  eig(nr, K, M, lR);
  VR = calloc((size_t)NR * nr, 8);
  for (int j = 0; j < nr; j++) for (int i = 0; i < nr; i++) VR[i * nr + j] = K[j * nr + i];
  free(K); free(M);
  K = malloc(sizeof(double) * nz * nz); M = malloc(sizeof(double) * nz * nz);
  for (int i = 0; i < nz; i++) for (int j = 0; j < nz; j++) { K[i * nz + j] = KZ[(i + 1) * NZ + j + 1]; M[i * nz + j] = MZ[(i + 1) * NZ + j + 1]; }
  eig(nz, K, M, lZ);
  VZ = calloc((size_t)NZ * nz, 8);
  for (int j = 0; j < nz; j++) for (int i = 0; i < nz; i++) VZ[(i + 1) * nz + j] = K[j * nz + i];
  free(K); free(M); free(KR); free(MR); free(KZ); free(MZ);
  T1 = malloc(sizeof(double) * MAXRHS * NR * nz); T2 = malloc(sizeof(double) * nr * nz); T3 = malloc(sizeof(double) * MAXRHS * NR * nz);
  /* two-point Gauss in each direction for the push and the wall */
  const double g2 = 0.5773502691896258;
  for (int q = 0; q < 2; q++) for (int a = 0; a < 3; a++) {
    nq[q][a] = malloc(sizeof(double) * nza); dq[q][a] = malloc(sizeof(double) * nza);
    rn[q][a] = calloc(nra, 8); rd[q][a] = calloc(nra, 8);
  }
  wq = malloc(sizeof(double) * 2 * nza);
  for (int q = 0; q < 2; q++) rw[q] = malloc(sizeof(double) * nra);
  for (int q = 0; q < 2; q++) {
    for (int i = 0; i < nza; i++) {
      int e = eza0 + i; double L = zt[e + 1] - zt[e], n[3], d[3];
      spl(zt, zia, zic, e, zt[e] + 0.5 * L * (1 + (q ? g2 : -g2)), n, d);
      for (int a = 0; a < 3; a++) { nq[q][a][i] = n[a]; dq[q][a][i] = d[a]; }
      wq[q * nza + i] = 0.5 * L;
    }
    for (int e = 0; e < nra; e++) {
      double L = rt[e + 1] - rt[e], n[3], d[3], x = rt[e] + 0.5 * L * (1 + (q ? g2 : -g2));
      spl(rt, ria, ric, e, x, n, d);
      if (e == 0) { n[1] += n[0]; d[1] += d[0]; n[0] = d[0] = 0; }
      for (int a = 0; a < 3; a++) { rn[q][a][e] = n[a]; rd[q][a][e] = d[a]; }
      rw[q][e] = 0.5 * L * 2 * PI * x;
    }
  }
  size_t sz = sizeof(double) * (nra + 2) * 2 * nza;
  bufA = malloc(sz); bufB = malloc(sz); accA = malloc(sz); accB = malloc(sz);
  /* the offset of the far box */
  double *b = calloc((size_t)NR * NZ, 8), *f = calloc((size_t)NR * NZ, 8), n[3], d[3], n2[3], d2[3];
  int e0 = nh;
  spl(rt, ria, ric, 0, 0.0, n, d); spl(zt, zia, zic, e0, 0.0, n2, d2);
  for (int a = 0; a < 3; a++) for (int c = 0; c < 3; c++) b[ri(0, a) * NZ + e0 + c] += n[a] * n2[c];
  solve(1, b, f, -4 * PI * G);
  double s = 0; int cnt = 0;
  for (int e = 0; e < nez; e++) if (fabs(zt[e]) > 25 && fabs(zt[e]) < 40) {
    spl(zt, zia, zic, e, zt[e], n2, d2);
    double v = 0;
    for (int c = 0; c < 3; c++) v += n2[c] * f[e + c];   /* at R = 0 the value is that of function 0 */
    s += v + G / fabs(zt[e]); cnt++;
  }
  boxoff = s / cnt;
  free(b); free(f);
  return 0;
}
void grid_info(double *o) { o[0] = ner; o[1] = nez; o[2] = nra; o[3] = nza; o[4] = rt[nra]; o[5] = zt[eza1]; o[6] = rt[ner]; o[7] = zt[nez]; o[8] = boxoff; o[9] = rt[1]; }

/* out = fac * (K_R x M_z + M_R x K_z)^-1 b, for nrhs right-hand sides one after the other */
static void solve(int nrhs, const double *b, double *out, double fac) {
  cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, nrhs * NR, nz, NZ, 1.0, b, NZ, VZ, nz, 0.0, T1, nz);
  for (int r = 0; r < nrhs; r++) {
    cblas_dgemm(CblasRowMajor, CblasTrans, CblasNoTrans, nr, nz, NR, 1.0, VR, nr, T1 + (size_t)r * NR * nz, nz, 0.0, T2, nz);
    for (int i = 0; i < nr; i++) for (int j = 0; j < nz; j++) T2[i * nz + j] *= fac / (lR[i] + lZ[j]);
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, NR, nz, nr, 1.0, VR, nr, T2, nz, 0.0, T3 + (size_t)r * NR * nz, nz);
  }
  cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, nrhs * NR, NZ, nz, 1.0, T3, nz, VZ, nz, 0.0, out, NZ);
}

/* ------------------------------------------------------------------ push and wall of one halo */
static void contract(const double *ph) {
  for (int i = 0; i <= nra; i++) {
    const double *f = ph + (size_t)i * NZ + eza0;
    for (int q = 0; q < 2; q++) {
      double *restrict a = bufA + (size_t)i * 2 * nza + q * nza, *restrict b = bufB + (size_t)i * 2 * nza + q * nza;
      const double *n0 = nq[q][0], *n1 = nq[q][1], *n2 = nq[q][2], *d0 = dq[q][0], *d1 = dq[q][1], *d2 = dq[q][2];
      for (int j = 0; j < nza; j++) { a[j] = n0[j] * f[j] + n1[j] * f[j + 1] + n2[j] * f[j + 2]; b[j] = d0[j] * f[j] + d1[j] * f[j + 1] + d2[j] * f[j + 2]; }
    }
  }
}
/* right-hand side for y: integral of a0 W' n . grad N ; W' = E - wall * b S' */
static void push_rhs(const double *ph, double *rh, double wall) {
  contract(ph);
  const int n2z = 2 * nza;
  memset(accA, 0, sizeof(double) * (nra + 2) * n2z); memset(accB, 0, sizeof(double) * (nra + 2) * n2z);
  const double id0 = 2 / D0, wb = wall * BW * 6 * id0, i2e = 1 / (2 * EPS), ieps = 1 / EPS, ia0 = 1 / A0;
  for (int e = 0; e < nra; e++) {
    int i0 = e ? e - 1 : nra + 1, i1 = e, i2 = e + 1;       /* at the axis the first weight is zero: a dummy row */
    for (int q = 0; q < 2; q++) {
      const double n0 = rn[q][0][e], n1 = rn[q][1][e], n2 = rn[q][2][e], d0 = rd[q][0][e], d1 = rd[q][1][e], d2 = rd[q][2][e], w = rw[q][e];
      const double *restrict A0_ = bufA + (size_t)(e ? i0 : 0) * n2z, *restrict A1_ = bufA + (size_t)i1 * n2z, *restrict A2_ = bufA + (size_t)i2 * n2z;
      const double *restrict B0_ = bufB + (size_t)(e ? i0 : 0) * n2z, *restrict B1_ = bufB + (size_t)i1 * n2z, *restrict B2_ = bufB + (size_t)i2 * n2z;
      double *restrict a0_ = accA + (size_t)i0 * n2z, *restrict a1_ = accA + (size_t)i1 * n2z, *restrict a2_ = accA + (size_t)i2 * n2z;
      double *restrict b0_ = accB + (size_t)i0 * n2z, *restrict b1_ = accB + (size_t)i1 * n2z, *restrict b2_ = accB + (size_t)i2 * n2z;
      for (int j = 0; j < n2z; j++) {
        double gR = d0 * A0_[j] + d1 * A1_[j] + d2 * A2_[j], gz = n0 * B0_[j] + n1 * B1_[j] + n2 * B2_[j];
        double D = sqrt(gR * gR + gz * gz + 1e-30) * ia0;
        double B = 1.0 + EPS - D, r = (sqrt(B * B + 4 * EPS * D) - B) * i2e, l = (D - D0) * ieps;
        double E = l < r ? l : r; E = E > 0 ? E : 0;
        double t = D * id0 - 1; t = t > 0 ? t : 0; t = t < 1 ? t : 1;
        double c = w * wq[j] * (E - wb * t * (1 - t)) / D, cR = c * gR, cz = c * gz;
        a0_[j] += d0 * cR; a1_[j] += d1 * cR; a2_[j] += d2 * cR;
        b0_[j] += n0 * cz; b1_[j] += n1 * cz; b2_[j] += n2 * cz;
      }
    }
  }
  memset(rh, 0, sizeof(double) * (size_t)NR * NZ);
  for (int i = 0; i <= nra; i++) {
    double *restrict f = rh + (size_t)i * NZ + eza0;
    for (int q = 0; q < 2; q++) {
      const double *a = accA + (size_t)i * n2z + q * nza, *b = accB + (size_t)i * n2z + q * nza;
      for (int k = 0; k < 3; k++) { const double *n = nq[q][k], *d = dq[q][k]; for (int j = 0; j < nza; j++) f[j + k] += n[j] * a[j] + d[j] * b[j]; }
    }
  }
}
static double edgeD;   /* largest D met on the rim of the active part */
static double push_energy(const double *ph, double *parts) {
  contract(ph);
  const int n2z = 2 * nza;
  double su = 0, sw = 0;
  for (int e = 0; e < nra; e++) for (int q = 0; q < 2; q++) {
    int i0 = e ? e - 1 : 0;
    double n0 = rn[q][0][e], n1 = rn[q][1][e], n2 = rn[q][2][e], d0 = rd[q][0][e], d1 = rd[q][1][e], d2 = rd[q][2][e];
    const double *a = bufA + (size_t)i0 * n2z, *b = bufA + (size_t)e * n2z, *c = bufA + (size_t)(e + 1) * n2z;
    const double *p = bufB + (size_t)i0 * n2z, *r = bufB + (size_t)e * n2z, *s = bufB + (size_t)(e + 1) * n2z;
    for (int j = 0; j < n2z; j++) {
      double gR = d0 * a[j] + d1 * b[j] + d2 * c[j], gz = n0 * p[j] + n1 * r[j] + n2 * s[j], D = sqrt(gR * gR + gz * gz) / A0;
      if (e == nra - 1 || j % nza == 0 || j % nza == nza - 1) if (D > edgeD) edgeD = D;
      if (D <= 0.5 * D0) continue;
      double w = rw[q][e] * wq[j];
      su += w * Upush(D); sw += w * Swall(D);
    }
  }
  double f = A0 * A0 / (4 * PI * G);
  if (parts) { parts[0] = f * su; parts[1] = -f * BW * sw; }
  return f * (su - BW * sw);
}

/* ------------------------------------------------------------------ the bits */
static int N;
static double *X, *V, *A, *Ms;
static int *Lab;                                   /* 0 star, 1 and 2 calm, 3 broken */
typedef struct { int er, ez; double n[3], d[3], p[3], s[3], c, si; } Wt;
static Wt *wt;
static double *dep, *phi, *rhs, *ysol, *yE;
static double Mlab[4];
static uint64_t rs[4];

static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rnext(void) {
  uint64_t r = rotl(rs[1] * 5, 7) * 9, t = rs[1] << 17;
  rs[2] ^= rs[0]; rs[3] ^= rs[1]; rs[1] ^= rs[2]; rs[0] ^= rs[3]; rs[2] ^= t; rs[3] = rotl(rs[3], 45);
  return r;
}
static inline double rnd(void) { return (rnext() >> 11) * 0x1.0p-53; }
void seed_rng(uint64_t s) { for (int i = 0; i < 4; i++) { s += 0x9E3779B97F4A7C15ull; uint64_t z = s; z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; rs[i] = z ^ (z >> 31); } }

static int find(const double *t, int ne, double x) {
  if (x <= t[0]) return 0;
  if (x >= t[ne]) return ne - 1;
  int lo = 0, hi = ne;
  while (hi - lo > 1) { int m = (lo + hi) >> 1; if (t[m] <= x) lo = m; else hi = m; }
  return lo;
}
static void weigh(const double *x, Wt *w) {
  double R = sqrt(x[0] * x[0] + x[1] * x[1]);
  if (R > 1e-12) { w->c = x[0] / R; w->si = x[1] / R; } else { w->c = 1; w->si = 0; }
  w->er = find(rt, ner, R); w->ez = find(zt, nez, x[2]);
  spl(rt, ria, ric, w->er, R, w->n, w->d); spl(zt, zia, zic, w->ez, x[2], w->p, w->s);
}
static inline double val(const double *f, const Wt *w) {
  double v = 0;
  for (int a = 0; a < 3; a++) { const double *g = f + (size_t)ri(w->er, a) * NZ + w->ez; v += w->n[a] * (w->p[0] * g[0] + w->p[1] * g[1] + w->p[2] * g[2]); }
  return v;
}
static inline void grad(const double *f, const Wt *w, double *gR, double *gz) {
  double r = 0, z = 0;
  for (int a = 0; a < 3; a++) {
    const double *g = f + (size_t)ri(w->er, a) * NZ + w->ez;
    r += w->d[a] * (w->p[0] * g[0] + w->p[1] * g[1] + w->p[2] * g[2]);
    z += w->n[a] * (w->s[0] * g[0] + w->s[1] * g[1] + w->s[2] * g[2]);
  }
  *gR = r; *gz = z;
}
#define FLD(a, k) ((a) + (size_t)(k) * NR * NZ)

int load(int n, const double *x, const double *v, const double *m, const int *lab) {
  if (X) { free(X); free(V); free(A); free(Ms); free(Lab); free(wt); free(dep); free(phi); free(rhs); free(ysol); free(yE); }
  N = n;
  X = malloc(24 * (size_t)n); V = malloc(24 * (size_t)n); A = calloc(3 * (size_t)n, 8); Ms = malloc(8 * (size_t)n); Lab = malloc(sizeof(int) * n); wt = malloc(sizeof(Wt) * n);
  memcpy(X, x, 24 * (size_t)n); memcpy(V, v, 24 * (size_t)n); memcpy(Ms, m, 8 * (size_t)n); memcpy(Lab, lab, sizeof(int) * n);
  size_t g = (size_t)NR * NZ;
  dep = calloc(3 * g, 8); phi = calloc(3 * g, 8); rhs = calloc(2 * g, 8); ysol = calloc(2 * g, 8); yE = calloc(2 * g, 8);
  return 0;
}
void store(double *x, double *v, double *a, int *lab) { if (x) memcpy(x, X, 24 * (size_t)N); if (v) memcpy(v, V, 24 * (size_t)N); if (a) memcpy(a, A, 24 * (size_t)N); if (lab) memcpy(lab, Lab, sizeof(int) * N); }

/* all fields and the pull on every bit */
void forces(void) {
  size_t g = (size_t)NR * NZ;
  memset(dep, 0, 3 * g * 8);
  for (int k = 0; k < 4; k++) Mlab[k] = 0;
  for (int i = 0; i < N; i++) {
    weigh(X + 3 * i, wt + i);
    const Wt *w = wt + i;
    int l = Lab[i];
    Mlab[l] += Ms[i];
    double *f = FLD(dep, l == 1 ? 0 : l == 2 ? 1 : 2);
    for (int a = 0; a < 3; a++) { double *q = f + (size_t)ri(w->er, a) * NZ + w->ez, s = Ms[i] * w->n[a]; q[0] += s * w->p[0]; q[1] += s * w->p[1]; q[2] += s * w->p[2]; }
  }
  solve(3, dep, phi, -4 * PI * G);
  push_rhs(FLD(phi, 0), FLD(rhs, 0), 1.0);
  push_rhs(FLD(phi, 1), FLD(rhs, 1), 1.0);
  solve(2, rhs, ysol, 1.0);
  for (int i = 0; i < N; i++) {
    const Wt *w = wt + i;
    double sR = 0, sz = 0, a, b;
    for (int k = 0; k < 3; k++) { grad(FLD(phi, k), w, &a, &b); sR -= a; sz -= b; }
    int l = Lab[i];
    if (l == 1 || l == 2) { grad(FLD(ysol, l - 1), w, &a, &b); sR += a; sz += b; }
    A[3 * i] = sR * w->c; A[3 * i + 1] = sR * w->si; A[3 * i + 2] = sz;
  }
}
/* motion, gravity, F1, F2, (push and wall parts), rim */
void energies(double *o) {
  double k = 0, w = 0;
  for (int i = 0; i < N; i++) {
    const double *v = V + 3 * i;
    k += 0.5 * Ms[i] * (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    w += 0.5 * Ms[i] * (val(FLD(phi, 0), wt + i) + val(FLD(phi, 1), wt + i) + val(FLD(phi, 2), wt + i));
  }
  edgeD = 0;
  double p[2], q[2];
  o[0] = k; o[1] = w; o[2] = push_energy(FLD(phi, 0), p); o[3] = push_energy(FLD(phi, 1), q);
  o[4] = p[0]; o[5] = p[1]; o[6] = q[0]; o[7] = q[1]; o[8] = edgeD;
}
/* any field at any place: 0,1,2 gravity of halo 1, halo 2, the rest; 3,4 y of halo 1, 2; 5,6 y of the push alone */
void eval_at(int np, const double *x, int field, double *v, double *gR, double *gz) {
  const double *f = field < 3 ? FLD(phi, field) : field < 5 ? FLD(ysol, field - 3) : FLD(yE, field - 5);
  for (int i = 0; i < np; i++) { Wt w; weigh(x + 3 * i, &w); v[i] = val(f, &w); grad(f, &w, gR + i, gz + i); }
}
double box_offset(void) { return boxoff; }

/* ------------------------------------------------------------------ touches */
static int *cold, nc, *nb;            /* list of cold bits; 16 neighbours of each (places in the list) */
static double *rho;
#define KN 16
typedef struct { double z; int i; } ZI;
static int cmpz(const void *a, const void *b) { double x = ((const ZI *)a)->z, y = ((const ZI *)b)->z; return x < y ? -1 : x > y; }

static void neighbours(void) {
  static ZI *s; static double *px; static int cap;
  if (cap < N) { cap = N; cold = realloc(cold, sizeof(int) * N); nb = realloc(nb, sizeof(int) * N * KN); rho = realloc(rho, 8 * (size_t)N); s = realloc(s, sizeof(ZI) * N); px = realloc(px, 24 * (size_t)N); }
  nc = 0;
  for (int i = 0; i < N; i++) if (Lab[i]) cold[nc++] = i;
  for (int a = 0; a < nc; a++) { s[a].z = X[3 * cold[a] + 2]; s[a].i = a; }
  qsort(s, nc, sizeof(ZI), cmpz);
  for (int a = 0; a < nc; a++) { const double *x = X + 3 * cold[s[a].i]; px[3 * a] = x[0]; px[3 * a + 1] = x[1]; px[3 * a + 2] = x[2]; }
  for (int a = 0; a < nc; a++) {
    double hd[KN]; int hi[KN], n = 0, lo = a - 1, up = a + 1;
    const double x = px[3 * a], y = px[3 * a + 1], z = px[3 * a + 2];
    double far2 = 1e300;
    while (lo >= 0 || up < nc) {
      double dl = lo >= 0 ? z - px[3 * lo + 2] : 1e150, du = up < nc ? px[3 * up + 2] - z : 1e150;
      int j; double dz;
      if (dl < du) { j = lo--; dz = dl; } else { j = up++; dz = du; }
      if (dz * dz > far2) break;
      double ex = px[3 * j] - x, ey = px[3 * j + 1] - y, r2 = ex * ex + ey * ey + dz * dz;
      if (n < KN) { int k = n++; while (k > 0 && hd[k - 1] > r2) { hd[k] = hd[k - 1]; hi[k] = hi[k - 1]; k--; } hd[k] = r2; hi[k] = s[j].i; if (n == KN) far2 = hd[KN - 1]; }
      else if (r2 < far2) { int k = KN - 1; while (k > 0 && hd[k - 1] > r2) { hd[k] = hd[k - 1]; hi[k] = hi[k - 1]; k--; } hd[k] = r2; hi[k] = s[j].i; far2 = hd[KN - 1]; }
    }
    int me = s[a].i;
    for (int k = 0; k < KN; k++) nb[me * KN + k] = k < n ? hi[k] : -1;
    double r = sqrt(hd[n - 1]); if (r < 0.3) r = 0.3;
    rho[me] = n * Ms[cold[me]] / (4.0 / 3 * PI * r * r * r);
  }
}

typedef struct { double P[2], H[2], D[2], rk[2], Y; } Rd;
static Rd *rd_; static int rdcap;
static double mid[2];                  /* middles of the two halos on the axis */
static int hasY[2];
static double SOFTF = 0.3;
static int RULE_NOGO = 0, RULE_HSIGN = 1;
void set_rules(int nogo, int hsign) { RULE_NOGO = nogo; RULE_HSIGN = hsign; }
/* departures and other readings, all off (0) in the runs of the frozen page:
   SEQ 1: the fields are read anew after every single change of label or state (D1)
   OPEN 1: a place counts as open for a touch if it is open at the place of either bit
   MIDDLE 1: the middle of a halo is the mean place of its calm bits
   NEAR 1: the partner is the nearest free neighbour, not a random one of the 16 */
static int RULE_SEQ = 0, RULE_OPEN = 0, RULE_MID = 0, RULE_NEAR = 0;
void set_readings(int seq, int open, int middle, int near) { RULE_SEQ = seq; RULE_OPEN = open; RULE_MID = middle; RULE_NEAR = near; }

/* read P, H, D, the distance from the middle, and Y for the frame, at every calm bit */
void read_fields(void) {
  size_t g = (size_t)NR * NZ;
  if (rdcap < N) { rdcap = N; rd_ = realloc(rd_, sizeof(Rd) * N); }
  push_rhs(FLD(phi, 0), FLD(yE, 0), 0.0); push_rhs(FLD(phi, 1), FLD(yE, 1), 0.0);
  double *tmp = malloc(2 * g * 8); memcpy(tmp, yE, 2 * g * 8);
  solve(2, tmp, yE, 1.0);
  free(tmp);
  for (int k = 0; k < 2; k++) {
    double best = 1e300; mid[k] = 0;
    const double *f = FLD(phi, k);
    for (int e = eza0; e < eza1; e++) for (int q = 0; q < 4; q++) {
      double z = zt[e] + 0.25 * q * (zt[e + 1] - zt[e]), n[3], d[3];
      spl(zt, zia, zic, e, z, n, d);
      double v = n[0] * f[e] + n[1] * f[e + 1] + n[2] * f[e + 2];
      if (v < best) { best = v; mid[k] = z; }
    }
    hasY[k] = 0;
    if (RULE_MID) { double a = 0, b = 0; for (int i = 0; i < N; i++) if (Lab[i] == k + 1) { a += X[3 * i + 2]; b++; } mid[k] = b ? a / b : 0; }
  }
  for (int i = 0; i < N; i++) if (Lab[i] == 1 || Lab[i] == 2) {
    Rd *r = rd_ + i; const double *x = X + 3 * i; double a, b;
    for (int k = 0; k < 2; k++) {
      r->P[k] = -val(FLD(phi, k), wt + i) + boxoff * Mlab[k + 1];
      r->H[k] = -RULE_HSIGN * val(FLD(ysol, k), wt + i);
      grad(FLD(phi, k), wt + i, &a, &b); r->D[k] = sqrt(a * a + b * b) / A0;
      double dz = x[2] - mid[k]; r->rk[k] = sqrt(x[0] * x[0] + x[1] * x[1] + dz * dz);
    }
    r->Y = -val(FLD(yE, Lab[i] - 1), wt + i);
    if (r->Y > 1e-6) hasY[Lab[i] - 1] = 1; else if (r->Y < 0) r->Y = 0;
  }
}
void get_mid(double *o) { o[0] = mid[0]; o[1] = mid[1]; }
void get_read(double *o) { for (int i = 0; i < N; i++) for (int k = 0; k < 9; k++) o[9 * i + k] = (Lab[i] == 1 || Lab[i] == 2) ? ((double *)(rd_ + i))[k] : 0; }

/* the frame of halo k at a place, the bit "skip" left out */
int frame(const double *x, int k, int skip, double *u) {
  double s = 0, a = 0, b = 0, c = 0; int n = 0;
  for (int j = 0; j < N; j++) if (Lab[j] == k + 1 && j != skip) {
    double dx = X[3 * j] - x[0], dy = X[3 * j + 1] - x[1], dz = X[3 * j + 2] - x[2];
    double w = Ms[j] * (hasY[k] ? rd_[j].Y : 1.0) / sqrt(dx * dx + dy * dy + dz * dz + SOFTF * SOFTF);
    s += w; a += w * V[3 * j]; b += w * V[3 * j + 1]; c += w * V[3 * j + 2]; n++;
  }
  if (n == 0 || s <= 0) { u[0] = u[1] = u[2] = 0; return 0; }
  u[0] = a / s; u[1] = b / s; u[2] = c / s;
  return n;
}

/* counters: 0 pairs, 1 odds summed, 2 p(1-p) summed, 3 touches, 4 same label, 5 different blocked, 6 different done,
   7 over 1->2, 8 over 2->1, 9 over by the deeper P, 10 let go, 11 broken by rule 7 (bits), 12 fast but not enough,
   13 broken slowed, 14 broken too fast, 15 blocked at rest but place open for one only, 16 heat short (events) ,
   17 touches in open places, 18 heat debt (sum of what was not covered) */
static double cnt[24];
static double heat, heatx;             /* by the letter; by the exact change of F1 + F2 */
void get_counts(double *o) { memcpy(o, cnt, sizeof cnt); o[22] = heat; o[23] = heatx; }
void reset_counts(void) { memset(cnt, 0, sizeof cnt); heat = heatx = 0; }

static inline double d2(const double *a, const double *b) { double x = a[0] - b[0], y = a[1] - b[1], z = a[2] - b[2]; return x * x + y * y + z * z; }

/* one round of touches over a time h; returns the number of labels that changed */
int touches(double h) {
  static int *ord, *tak; static int cap;
  static double *vn;
  if (cap < N) { cap = N; ord = realloc(ord, sizeof(int) * N); tak = realloc(tak, sizeof(int) * N); vn = realloc(vn, 24 * (size_t)N); }
  const double KT = 2.0889e-5;
  neighbours();
  read_fields();
  memcpy(vn, V, 24 * (size_t)N);       /* frames are read from V, held through the step; new speeds go to vn */
  int changed = 0, before = 0;
  double f0 = 0;
#define RENEW() do { if (RULE_SEQ && changed > before) { \
    if (!before) f0 = push_energy(FLD(phi, 0), NULL) + push_energy(FLD(phi, 1), NULL); \
    before = changed; memcpy(Lab, ln, sizeof(int) * N); forces(); read_fields(); } } while (0)
  static int *ln; static int lcap; if (lcap < N) { lcap = N; ln = realloc(ln, sizeof(int) * N); }
  memcpy(ln, Lab, sizeof(int) * N);
  for (int a = 0; a < nc; a++) { ord[a] = a; tak[a] = 0; }
  for (int a = nc - 1; a > 0; a--) { int b = (int)(rnd() * (a + 1)); int t = ord[a]; ord[a] = ord[b]; ord[b] = t; }
  for (int q = 0; q < nc; q++) {
    int a = ord[q]; if (tak[a]) continue;
    int fr[KN], n = 0;
    for (int k = 0; k < KN; k++) { int b = nb[a * KN + k]; if (b >= 0 && !tak[b]) fr[n++] = b; }
    if (!n) continue;
    int b = RULE_NEAR ? fr[0] : fr[(int)(rnd() * n)];
    tak[a] = tak[b] = 1;
    double p = -expm1(-KT * 0.5 * (rho[a] + rho[b]) * h);
    cnt[0]++; cnt[1] += p; cnt[2] += p * (1 - p);
    if (rnd() >= p) continue;
    cnt[3]++;
    int id[2] = {cold[a], cold[b]};
    double *v0 = vn + 3 * id[0], *v1 = vn + 3 * id[1], m = Ms[id[0]];
    double dv[3] = {v0[0] - v1[0], v0[1] - v1[1], v0[2] - v1[2]}, w2 = dv[0] * dv[0] + dv[1] * dv[1] + dv[2] * dv[2], w = sqrt(w2);
#define SLOW(f) do { double s_ = 0.5 * (1 - (f)); for (int c_ = 0; c_ < 3; c_++) { v0[c_] -= s_ * dv[c_]; v1[c_] += s_ * dv[c_]; } } while (0)
    int l0 = Lab[id[0]], l1 = Lab[id[1]];
    if (l0 == 3 || l1 == 3) {
      if (w < 375) { SLOW(0.85); double e = 0.25 * m * w2 * (1 - 0.85 * 0.85); heat += e; heatx += e; cnt[13]++; } else cnt[14]++;
      continue;
    }
    if (w >= 750) {
      double H0 = rd_[id[0]].H[l0 - 1], H1 = rd_[id[1]].H[l1 - 1], cost = fmax(-H0, 0) + fmax(-H1, 0);
      if (0.25 * w2 >= cost) {
        double f = sqrt(fmax(w2 - 4 * cost, 0)) / w;
        SLOW(f); ln[id[0]] = ln[id[1]] = 3; changed += 2; cnt[11] += 2;
        heat += m * (cost + H0 + H1); heatx += m * cost;
        RENEW();
      } else cnt[12]++;
      continue;
    }
    if (l0 == l1) { SLOW(0.85); double e = 0.25 * m * w2 * (1 - 0.85 * 0.85); heat += e; heatx += e; cnt[4]++; continue; }
    /* two calm bits with different labels */
    double u[2][2][3], vc[2][2]; int rest[2], open[2];
    for (int s = 0; s < 2; s++) {
      int i = id[s], own = Lab[i] - 1;
      for (int k = 0; k < 2; k++) { int n_ = frame(X + 3 * i, k, i, u[s][k]); if (!n_ && k == own) for (int c = 0; c < 3; c++) u[s][k][c] = V[3 * i + c]; vc[s][k] = sqrt(rd_[i].rk[k] * A0 * Epush(rd_[i].D[k])); }
      rest[s] = sqrt(d2(V + 3 * i, u[s][own])) <= vc[s][own] / 6;
      open[s] = sqrt(d2(u[s][0], u[s][1])) <= fmin(vc[s][0], vc[s][1]) / 6;
    }
    int opn = RULE_OPEN ? (open[0] || open[1]) : (open[0] && open[1]);
    if ((rest[0] || rest[1]) && !opn) { cnt[5]++; if (open[0] || open[1]) cnt[15]++; continue; }
    SLOW(0.85); { double e = 0.25 * m * w2 * (1 - 0.85 * 0.85); heat += e; heatx += e; }
    cnt[6]++; if (opn) cnt[17]++;
    int may[2], own_holds[2], go = -1; double fall[2], dP[2];
    for (int s = 0; s < 2; s++) {
      int i = id[s], o = Lab[i] - 1, t = 1 - o; const Rd *r = rd_ + i;
      own_holds[s] = 0.5 * d2(vn + 3 * i, u[s][o]) + r->H[o] < r->P[o];
      int oth = 0.5 * d2(vn + 3 * i, u[s][t]) < r->P[t];
      may[s] = !RULE_NOGO && oth && (!own_holds[s] || open[s]);
      fall[s] = r->H[o] - r->H[t]; dP[s] = r->P[t] - r->P[o];
    }
    for (int s = 0; s < 2; s++) if (may[s] && fall[s] >= 1 && (go < 0 || fall[s] > fall[go])) go = s;
    if (go < 0) { for (int s = 0; s < 2; s++) if (may[s] && fabs(fall[s]) < 1 && dP[s] > 0 && (go < 0 || dP[s] > dP[go])) go = s; if (go >= 0) cnt[9]++; }
    if (go >= 0) { int i = id[go]; ln[i] = 3 - Lab[i]; cnt[Lab[i] == 1 ? 7 : 8]++; heat += m * fall[go]; changed++; }
    for (int s = 0; s < 2; s++) if (s != go) {
      int i = id[s], o = Lab[i] - 1; const Rd *r = rd_ + i;
      if (!own_holds[s] && r->D[o] < 0.5 * D0) {
        double pay = m * r->H[o];               /* negative: a cost; positive: set free */
        if (pay < 0 && heat + pay < 0) { cnt[16]++; cnt[18] += -pay - fmax(heat, 0); }
        heat += pay; ln[i] = 3; changed++; cnt[10]++;
      }
    }
    RENEW();
  }
  memcpy(V, vn, 24 * (size_t)N);
  if (changed) {
    if (!RULE_SEQ) {
      f0 = push_energy(FLD(phi, 0), NULL) + push_energy(FLD(phi, 1), NULL);
      memcpy(Lab, ln, sizeof(int) * N);
      forces();
    }
    heatx += f0 - push_energy(FLD(phi, 0), NULL) - push_energy(FLD(phi, 1), NULL);
  }
  return changed;
}

/* leapfrog; touches every nt steps (0: never) */
void advance(int nsteps, double dt, int nt) {
  for (int s = 0; s < nsteps; s++) {
    for (int i = 0; i < 3 * N; i++) { V[i] += 0.5 * dt * A[i]; X[i] += dt * V[i]; }
    forces();
    for (int i = 0; i < 3 * N; i++) V[i] += 0.5 * dt * A[i];
    if (nt && (s + 1) % nt == 0) touches(nt * dt);
  }
}
