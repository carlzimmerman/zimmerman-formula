/* ENV3 blind second program: excess surface density round each galaxy from every OTHER halo in front of and behind it (|dz| < zw), halos with their real extent through kernels.
   Hosts are sorted into nc x nc cells of the sky plane; out: ng x 5 x nr = other heavy, own host (satellites), light, (other + host) at two other concentrations */
#include <math.h>
#include <string.h>
#include <stdint.h>
#include <stdlib.h>
void env(int64_t ng, const float *gx, const float *gy, const float *gz, const int32_t *own, const float *hostw, double box, double scale, double dmax, double zw,
 int nc, const int64_t *start, const float *hx, const float *hy, const float *hz, const int32_t *hb, const float *hw, const int32_t *hid,
 int nm, int nlight, int nd, double ld0, double dld, int nr, const float *K0, const float *K1, const float *K2, float *out)
{ int nh = nm * nd; float *H = malloc(sizeof(float) * nh); double cs = box / nc; int reach = (int)ceil(dmax / cs);
  for (int64_t g = 0; g < ng; g++) { memset(H, 0, sizeof(float) * nh); float *o = out + g * 5 * nr; double x = gx[g], y = gy[g], z = gz[g]; int cx = (int)(x / cs), cy = (int)(y / cs);
    for (int i = -reach; i <= reach; i++) for (int j = -reach; j <= reach; j++) { int a = ((cx + i) % nc + nc) % nc, b = ((cy + j) % nc + nc) % nc; int64_t c = (int64_t)a * nc + b;
      for (int64_t h = start[c]; h < start[c + 1]; h++) { double dz = fabs(hz[h] - z); if (dz > .5 * box) dz = box - dz; if (dz > zw) continue;
        double dx = fabs(hx[h] - x), dy = fabs(hy[h] - y); if (dx > .5 * box) dx = box - dx; if (dy > .5 * box) dy = box - dy; double q = dx * dx + dy * dy; if (q > dmax * dmax) continue;
        int k = (int)((.5 * log(q + 1e-20) + scale - ld0) / dld); if (k < 0) k = 0; if (k >= nd) continue; int e = hb[h] * nd + k;
        if (hid[h] == own[g]) { float w = hostw[g]; if (w > 0) for (int r = 0; r < nr; r++) { o[nr + r] += w * K0[e * nr + r]; o[3 * nr + r] += w * K1[e * nr + r]; o[4 * nr + r] += w * K2[e * nr + r]; } continue; }
        H[e] += hw[h]; } }
    for (int m = 0; m < nm; m++) for (int k = 0; k < nd; k++) { float w = H[m * nd + k]; if (w == 0) continue; int e = (m * nd + k) * nr;
      if (m < nlight) for (int r = 0; r < nr; r++) o[2 * nr + r] += w * K0[e + r];
      else for (int r = 0; r < nr; r++) { o[r] += w * K0[e + r]; o[3 * nr + r] += w * K1[e + r]; o[4 * nr + r] += w * K2[e + r]; } } }
  free(H); }
