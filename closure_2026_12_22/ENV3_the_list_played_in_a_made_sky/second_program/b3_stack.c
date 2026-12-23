/* ENV3 blind second program: weighted shape sums in 15 rings round lenses. Sources in declination strips of width sw, sorted in right ascension.
   out per group: 0 w k e_t, 1 w k e_x, 2 w k^2, 3 (w k)^2 e^2 / 2, 4 w k^2 m */
#include <math.h>
#include <stdint.h>
static int64_t lo_(const double *a, int64_t l, int64_t h, double x) { while (l < h) { int64_t m = (l + h) >> 1; if (a[m] < x) l = m + 1; else h = m; } return l; }
void stack(int64_t n, const double *ra, const double *dec, const double *da, const int32_t *grp, int nz, const double *k, const double *mb, const int64_t *start, double sw,
 const double *sra, const double *sdec, const float *e1, const float *e2, const float *w, const int32_t *zi, const double *redge, double *out)
{ const double r = M_PI / 180, l0 = log(redge[0]), dl = (log(redge[15]) - l0) / 15;
  for (int64_t i = 0; i < n; i++) { double th = redge[15] / da[i], td = th / r, tmin = redge[0] / da[i], cd = cos(dec[i] * r), cmin = cos((fabs(dec[i]) + td) * r), dr = td / cmin; const double *kk = k + i * nz; double *o = out + (int64_t)grp[i] * 75;
    int s0 = floor((dec[i] - td + 90) / sw), s1 = floor((dec[i] + td + 90) / sw);
    for (int s = s0; s <= s1; s++) for (int wr = -1; wr <= 1; wr++) { double a = ra[i] - dr + 360 * wr, b = ra[i] + dr + 360 * wr; if (b < 0 || a >= 360) continue; int64_t j0 = lo_(sra, start[s], start[s + 1], a), j1 = lo_(sra, j0, start[s + 1], b);
      for (int64_t j = j0; j < j1; j++) { double K = kk[zi[j]]; if (K <= 0) continue; double x = (sra[j] - ra[i] - 360 * wr) * r * cd, y = (sdec[j] - dec[i]) * r; x *= cos(sdec[j] * r) / cd > 0 ? sqrt(cos(sdec[j] * r) / cd) : 1; double q = x * x + y * y; if (q >= th * th || q < tmin * tmin) continue;
        int b_ = (int)((.5 * log(q) + log(da[i]) - l0) / dl); if (b_ < 0) b_ = 0; if (b_ > 14) b_ = 14; double c = (x * x - y * y) / q, t = 2 * x * y / q, et = -(e1[j] * c - e2[j] * t), ex = e1[j] * t + e2[j] * c, u = w[j] * K;
        o[b_] += u * et; o[15 + b_] += u * ex; o[30 + b_] += u * K; o[45 + b_] += u * u * .5 * (et * et + ex * ex); o[60 + b_] += u * K * mb[zi[j]]; } } } }
