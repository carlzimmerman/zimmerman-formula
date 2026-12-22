/* FRB1: elements of held charge, each swinging about its own place with the local frequency of the first-order theory, pulled by a star cluster on a
   prescribed orbit (blurred over eps).  Leapfrog, steps longer when the cluster is far.  x, v: 3 numbers per element; w2: swing frequency squared;
   w: mass of the element.  Writes, every 'keep' steps (keep a multiple of 128), the spin handed over by the cluster's pull so far and the energy
   (motion plus spring) of all elements.  Streams may cross. Adopts nothing. */
#include <math.h>
#include <stdlib.h>
void swing(long n, double *x, double *v, const double *x0, const double *w2, const double *w, long nt, const double *cx, const double *cy, const double *gm, double eps2, double dt, double speed, long keep, double *out) {
  for (long i = 0; i < n; i++) {
    double *p = x + 3 * i, *u = v + 3 * i; const double *q = x0 + 3 * i; double a[3], k = w2[i], m = w[i], J = 0, tq, h; long s = 0, st;
    for (;;) {
      double dx = cx[s] - p[0], dy = cy[s] - p[1], dz = -p[2], d2 = dx * dx + dy * dy + dz * dz + eps2, d = sqrt(d2), f = gm[s] / (d2 * d);
      a[0] = f * dx - k * (p[0] - q[0]); a[1] = f * dy - k * (p[1] - q[1]); a[2] = f * dz - k * (p[2] - q[2]); tq = f * (p[0] * dy - p[1] * dx);
      if (s) { for (int j = 0; j < 3; j++) u[j] += 0.5 * h * a[j]; J += 0.5 * h * tq; }
      if (s % keep == 0) { double *o = out + 2 * (s / keep), sx = p[0] - q[0], sy = p[1] - q[1], sz = p[2] - q[2];
        o[0] += m * J; o[1] += m * 0.5 * (u[0] * u[0] + u[1] * u[1] + u[2] * u[2] + k * (sx * sx + sy * sy + sz * sz)); }
      if (s >= nt) break;
      { double un = sqrt(u[0] * u[0] + u[1] * u[1] + u[2] * u[2]) + speed; long lim = (long)(0.08 * d / (un * dt)); st = 1; while (2 * st <= lim && st < 128 && s % (2 * st) == 0) st *= 2; }
      h = st * dt; for (int j = 0; j < 3; j++) { u[j] += 0.5 * h * a[j]; p[j] += h * u[j]; } J += 0.5 * h * tq; s += st;
    }
  }
}
