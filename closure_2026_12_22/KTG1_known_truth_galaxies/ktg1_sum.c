/* KTG1 addendum A: direct sum of the pull of n particles (Plummer softening) at m places. cc -O3 -ffast-math -shared -fPIC -o ktg1_sum.so ktg1_sum.c */
void pull(long n, const float *x, const float *y, const float *z, const float *w, const float *e2, long m, const float *t, double *a) {
  for (long j = 0; j < m; j++) { const float X = t[3*j], Y = t[3*j+1], Z = t[3*j+2]; double A = 0, B = 0, C = 0;
    for (long b = 0; b < n; b += 4096) { long f = b + 4096 < n ? b + 4096 : n; float p = 0, q = 0, r = 0;
      for (long i = b; i < f; i++) { float dx = x[i] - X, dy = y[i] - Y, dz = z[i] - Z, d = dx*dx + dy*dy + dz*dz + e2[i], g = w[i] / (d * __builtin_sqrtf(d)); p += g*dx; q += g*dy; r += g*dz; }
      A += p; B += q; C += r; }
    a[3*j] = A; a[3*j+1] = B; a[3*j+2] = C; } }
