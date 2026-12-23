/* Ring sums of source shapes round points, and planting of a known signal.
   Sources are sorted by declination band, then by right ascension (radians).
   Written from scratch for the blind second program. */
#include <math.h>
#include <stdint.h>
#include <string.h>
#define NR 5
#define NB 4
#define NO 7   /* n, W, V, T1, T2, X1, X2 */
#define TWOPI 6.283185307179586

typedef struct {
  double h, dec0; int64_t nband; const int64_t *start;
  const double *ra, *sd, *cd; const int8_t *bin;
} sky;

static int64_t lower(const double *a, int64_t lo, int64_t hi, double v) {
  while (lo < hi) { int64_t m = (lo + hi) >> 1; if (a[m] < v) lo = m + 1; else hi = m; }
  return lo;
}

/* visit every source within rmax of (ra,dec); CODE sees k (index), x (east), y (north), r2 */
#define VISIT(...)                                                               \
  { double sl = sin(dec), cl = cos(dec);                                         \
    double cmin = fmin(cos(dec - rmax), cos(dec + rmax));                         \
    double dra = 1.0001 * rmax / cmin, r2max = 4 * sin(rmax / 2) * sin(rmax / 2);  \
    int64_t b0 = (int64_t)floor((dec - rmax - S.dec0) / S.h), b1 = (int64_t)floor((dec + rmax - S.dec0) / S.h); \
    if (b0 < 0) b0 = 0; if (b1 >= S.nband) b1 = S.nband - 1;                      \
    for (int64_t b = b0; b <= b1; b++) for (int t = -1; t <= 1; t++) {            \
      double a0 = ra + t * TWOPI - dra, a1 = ra + t * TWOPI + dra;                \
      if (a1 < 0 || a0 > TWOPI) continue;                                         \
      int64_t hi = S.start[b + 1];                                                \
      for (int64_t k = lower(S.ra, S.start[b], hi, a0); k < hi && S.ra[k] <= a1; k++) { \
        double da = S.ra[k] - ra - t * TWOPI, ca = 1 - da * da / 2;               \
        double x = S.cd[k] * da * (1 - da * da / 6), y = S.sd[k] * cl - S.cd[k] * sl * ca; \
        double r2 = x * x + y * y;                                                \
        if (r2 > r2max || r2 == 0) continue;                                      \
        __VA_ARGS__ } } }

/* one set of points. edges: nl x 6 radians. isc: nl x 4 inverse critical densities (0 = bin not used).
   resp: nl x 4. s2: 4 values of the shape variance per component (raw g). out: nl x NR x NO */
void ringsum(int64_t nl, const double *lra, const double *ldec, const double *edges, const double *isc,
             const double *resp, const double *s2, double h, double dec0, int64_t nband, const int64_t *start,
             const double *ra_, const double *sd, const double *cd, const int8_t *bin, const float *w,
             const float *g1, const float *g2, double *out) {
  sky S = {h, dec0, nband, start, ra_, sd, cd, bin};
  memset(out, 0, sizeof(double) * nl * NR * NO);
  for (int64_t i = 0; i < nl; i++) {
    const double *e = edges + 6 * i, *ic = isc + 4 * i, *R = resp + 4 * i;
    double ra = lra[i], dec = ldec[i], rmax = e[NR], e2[NR + 1];
    double *o = out + i * NR * NO;
    for (int j = 0; j <= NR; j++) e2[j] = 4 * sin(e[j] / 2) * sin(e[j] / 2);
    VISIT({
      int b4 = S.bin[k]; double c = ic[b4];
      if (r2 < e2[0] || c <= 0) continue;
      int j = 0; while (j < NR - 1 && r2 >= e2[j + 1]) j++;
      double c2 = (x * x - y * y) / r2, s22 = 2 * x * y / r2, a = w[k] * c / R[b4];
      double *q = o + j * NO;
      q[0] += 1; q[1] += w[k] * c * c; q[2] += a * a * s2[b4];
      q[3] -= a * g1[k] * c2;  q[4] -= a * g2[k] * s22;
      q[5] += a * g1[k] * s22; q[6] -= a * g2[k] * c2;
    })
  }
}

/* plant excess surface density amp * exp(-(r/rs)^...) : here DS(r) = amp * (100 kpc / r)^slope for r > soft,
   constant inside. amp in Msun/pc^2, kpc2rad per lens. The raw g gets response * DS / Sigma_crit. */
void plant(int64_t nl, const double *lra, const double *ldec, const double *rmax_, const double *kpc2rad,
           const double *amp, double slope, double soft, const double *isc, const double *resp, int g2sign,
           double h, double dec0, int64_t nband, const int64_t *start, const double *ra_, const double *sd,
           const double *cd, const int8_t *bin, float *g1, float *g2) {
  sky S = {h, dec0, nband, start, ra_, sd, cd, bin};
  for (int64_t i = 0; i < nl; i++) {
    const double *ic = isc + 4 * i, *R = resp + 4 * i;
    double ra = lra[i], dec = ldec[i], rmax = rmax_[i];
    VISIT({
      int b4 = S.bin[k]; double c = ic[b4];
      if (c <= 0) continue;
      double r = sqrt(r2) / kpc2rad[i]; if (r < soft) r = soft;
      double gt = amp[i] * pow(100. / r, slope) * c * R[b4];
      g1[k] -= gt * (x * x - y * y) / r2;
      g2[k] -= g2sign * gt * 2 * x * y / r2;
    })
  }
}
