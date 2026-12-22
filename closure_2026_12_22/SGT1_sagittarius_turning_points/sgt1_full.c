/* SGT1: the best stream of a field again, every star pulling on every other (AMENDMENT_A2.md). Same Galaxy, Cloud and frame as sgt1_stream.c; the dwarf's own pull is a direct sum over all pairs, its centre is wherever its stars are.
   lag: the dwarf starts from the place on its path it had lag steps earlier, so that, losing stars, it still ends where Sagittarius is; the Cloud keeps its own clock.
   Units kpc, km/s, kpc/(km/s).      cc -O3 -ffast-math -shared -fPIC -o x.so sgt1_full.c -lm */
#include "sgt1_stream.c"
static void self(int n, const float *restrict x, const float *restrict y, const float *restrict z, float *restrict ax, float *restrict ay, float *restrict az, float gm, float e2) {
  for (int i = 0; i < n; i++) { float xi = x[i], yi = y[i], zi = z[i], a = 0, b = 0, c = 0;
    for (int j = 0; j < n; j++) { float dx = x[j] - xi, dy = y[j] - yi, dz = z[j] - zi, r2 = dx*dx + dy*dy + dz*dz + e2, w = 1.0f / (r2 * sqrtf(r2)); a += dx*w; b += dy*w; c += dz*w; }
    ax[i] = gm*a; ay[i] = gm*b; az[i] = gm*c; } }
int full(const gal *g, const double *now, double Ml, double al, double mp, double eps, int K, double dt, int n, const double *s0, const double *nz, double *out, double *cen, double *mb, int lag) {
  const int L = K + lag; double *S = malloc(sizeof(double) * 12 * (2*L + 1)), s[12], *X = malloc(sizeof(double) * 7 * n); float *f = malloc(sizeof(float) * 6 * n); int i, j, k, it; if (!S || !X || !f) return -1;
  float *x = f, *y = f + n, *z = f + 2*n, *ax = f + 3*n, *ay = f + 4*n, *az = f + 5*n;
  for (i = 0; i < 12; i++) S[24*L + i] = s[i] = now[i];
  for (k = 2*L - 1; k >= 0; k--) { rk4(g, Ml, al, s, -0.5*dt); for (i = 0; i < 12; i++) S[12*k + i] = s[i]; }
  for (j = 0; j < n; j++) { for (i = 0; i < 6; i++) X[7*j+i] = S[i] + s0[6*j+i]; X[7*j+6] = 0; }
  for (i = 0; i < 6; i++) cen[i] = S[i]; cen[6] = 0;
  for (k = 0; k < K; k++) { const double *q = S + 24*(k + lag) + 12; double fr[3]; frame(Ml, al, q + 6, fr);
    for (j = 0; j < n; j++) { double *p = X + 7*j; for (i = 0; i < 3; i++) p[i] += 0.5*dt*p[3+i]; x[j] = p[0] - cen[0]; y[j] = p[1] - cen[1]; z[j] = p[2] - cen[2]; }
    self(n, x, y, z, ax, ay, az, (float)(G*mp), (float)(eps*eps));
    for (j = 0; j < n; j++) { double *p = X + 7*j, a[3], d[3]; galaxy(g, p, a); a[0] += ax[j]; a[1] += ay[j]; a[2] += az[j]; if (Ml > 0) { d[0] = p[0]-q[6]; d[1] = p[1]-q[7]; d[2] = p[2]-q[8]; ball(Ml, al, 0, d, a); }
      for (i = 0; i < 3; i++) p[3+i] += dt*(a[i] - fr[i]);
      double q2 = p[0]*p[0]+p[1]*p[1]+p[2]*p[2]; p[6] += dt * (nz[0]*(p[1]*p[5]-p[2]*p[4]) + nz[1]*(p[2]*p[3]-p[0]*p[5]) + nz[2]*(p[0]*p[4]-p[1]*p[3])) / q2; for (i = 0; i < 3; i++) p[i] += 0.5*dt*p[3+i]; }
    { double c[7]; int w3 = 0; for (i = 0; i < 6; i++) c[i] = cen[i]; for (i = 0; i < 3; i++) c[i] += dt*c[3+i];
      for (it = 0; it < 4; it++) { double m[7] = {0,0,0,0,0,0,0}; int w = 0; w3 = 0; for (j = 0; j < n; j++) { double *p = X + 7*j, d = (p[0]-c[0])*(p[0]-c[0]) + (p[1]-c[1])*(p[1]-c[1]) + (p[2]-c[2])*(p[2]-c[2]); if (d < 9.0) w3++; if (d < 1.0) { for (i = 0; i < 7; i++) m[i] += p[i]; w++; } } if (w < 20) break; for (i = 0; i < 7; i++) c[i] = m[i] / w; cen[6] = c[6]; }
      for (i = 0; i < 6; i++) cen[i] = c[i]; if (mb && k % 10 == 0) mb[k/10] = (double)w3 / n; } }
  for (j = 0; j < n; j++) { double *o = out + 9*j, *p = X + 7*j, a = p[0]-cen[0], b = p[1]-cen[1], c = p[2]-cen[2]; for (i = 0; i < 6; i++) o[i] = p[i]; o[6] = p[6] - cen[6]; o[7] = (a*a + b*b + c*c < 25.0); o[8] = 0; }
  free(S); free(X); free(f); return n; }
