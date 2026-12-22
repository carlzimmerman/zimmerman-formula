/* SGT1 known answer: a self-gravitating dwarf (direct sum over all pairs, softened) torn apart in a fixed spherical galaxy. Units kpc, km/s, kpc/(km/s).
   nbody(T, nT, dr, n, x (n*6), mp, eps, K, dt, nz, ang (n), cen (6), every): leapfrog; x is replaced by the final state, ang by the angle swept round the galaxy's centre, cen by the dwarf's centre and velocity.      cc -O3 -ffast-math -shared -fPIC */
#include <math.h>
#include <stdlib.h>
#define G 4.30091e-6f
static void self(int n, const float *restrict x, const float *restrict y, const float *restrict z, float *restrict ax, float *restrict ay, float *restrict az, float gm, float e2) {
  for (int i = 0; i < n; i++) { float xi = x[i], yi = y[i], zi = z[i], a = 0, b = 0, c = 0;
    for (int j = 0; j < n; j++) { float dx = x[j] - xi, dy = y[j] - yi, dz = z[j] - zi, r2 = dx*dx + dy*dy + dz*dz + e2, w = 1.0f / (r2 * sqrtf(r2)); a += dx*w; b += dy*w; c += dz*w; }
    ax[i] = gm*a; ay[i] = gm*b; az[i] = gm*c; } }
static double look(const double *T, int n, double dr, double r) { double u = r / dr; int i = (int)u; if (i > n - 2) i = n - 2; double f = u - i; return T[i]*(1 - f) + T[i+1]*f; }
int nbody(const double *T, int nT, double dr, int n, double *s, double mp, double eps, int K, double dt, const double *nz, double *ang, double *cen) {
  float *f = malloc(sizeof(float) * 6 * n); if (!f) return -1; float *x = f, *y = f + n, *z = f + 2*n, *ax = f + 3*n, *ay = f + 4*n, *az = f + 5*n; int i, k, q;
  for (i = 0; i < n; i++) ang[i] = 0;
  for (k = 0; k < K; k++) {
    for (i = 0; i < n; i++) for (q = 0; q < 3; q++) s[6*i+q] += 0.5*dt*s[6*i+3+q];
    for (i = 0; i < n; i++) { x[i] = s[6*i] - cen[0]; y[i] = s[6*i+1] - cen[1]; z[i] = s[6*i+2] - cen[2]; }
    self(n, x, y, z, ax, ay, az, (float)(G*mp), (float)(eps*eps));
    for (i = 0; i < n; i++) { double *p = s + 6*i, r2 = p[0]*p[0]+p[1]*p[1]+p[2]*p[2], t = look(T, nT, dr, sqrt(r2)); p[3] += dt*(ax[i] - t*p[0]); p[4] += dt*(ay[i] - t*p[1]); p[5] += dt*(az[i] - t*p[2]);
      ang[i] += dt * (nz[0]*(p[1]*p[5]-p[2]*p[4]) + nz[1]*(p[2]*p[3]-p[0]*p[5]) + nz[2]*(p[0]*p[4]-p[1]*p[3])) / r2; }
    for (i = 0; i < n; i++) for (q = 0; q < 3; q++) s[6*i+q] += 0.5*dt*s[6*i+3+q];
    { double c[6]; for (q = 0; q < 6; q++) c[q] = cen[q]; for (q = 0; q < 3; q++) c[q] += dt*c[3+q];     /* centre: mean of the stars within 1 kpc, repeated */
      for (int it = 0; it < 4; it++) { double m[6] = {0,0,0,0,0,0}; int w = 0; for (i = 0; i < n; i++) { double *p = s + 6*i, d = (p[0]-c[0])*(p[0]-c[0]) + (p[1]-c[1])*(p[1]-c[1]) + (p[2]-c[2])*(p[2]-c[2]); if (d < 1.0) { for (q = 0; q < 6; q++) m[q] += p[q]; w++; } } if (w > 10) for (q = 0; q < 6; q++) c[q] = m[q]/w; }
      for (q = 0; q < 6; q++) cen[q] = c[q]; } }
  free(f); return 0; }
