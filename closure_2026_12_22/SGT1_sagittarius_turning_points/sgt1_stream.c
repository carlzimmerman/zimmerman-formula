/* SGT1: one stream. The dwarf (and the Large Magellanic Cloud) are followed back from today, then test stars are let go at the dwarf's two tidal points and followed to today.
   Units kpc, km/s, time kpc/(km/s). The Galaxy: a table T(r) = V^2/r^2 on a uniform grid (spherical), or flat discs with the law applied at every point (mode 1).
   Frame: moves with the Galaxy's centre, which the Cloud pulls. Every body carries its own pull; pulls add.      cc -O3 -shared -fPIC -o sgt1_stream.so sgt1_stream.c -lm */
#include <math.h>
#include <stdlib.h>
#define G 4.30091e-6
typedef struct { int mode, n; double dr; const double *T, *P; const double *disc; int nd; double mb, ab, a0; } gal;   /* disc: M, a, b triples; a0 in (km/s)^2/kpc */
static inline double look(const double *T, int n, double dr, double r) { double u = r / dr; int i = (int)u; if (i > n - 2) i = n - 2; double f = u - i; return T[i] * (1 - f) + T[i + 1] * f; }
static inline void galaxy(const gal *g, const double *x, double *a) {
  double r2 = x[0]*x[0] + x[1]*x[1] + x[2]*x[2], r = sqrt(r2);
  if (g->mode == 0) { double t = look(g->T, g->n, g->dr, r); a[0] = -t*x[0]; a[1] = -t*x[1]; a[2] = -t*x[2]; return; }
  double q = G * g->mb / (r * (r + g->ab) * (r + g->ab)), ax = -q*x[0], ay = -q*x[1], az = -q*x[2], R2 = x[0]*x[0] + x[1]*x[1];
  for (int k = 0; k < g->nd; k++) { double M = g->disc[3*k], A = g->disc[3*k+1], B = g->disc[3*k+2], zb = sqrt(x[2]*x[2] + B*B), s = A + zb, d = R2 + s*s, w = G*M / (d*sqrt(d)); ax -= w*x[0]; ay -= w*x[1]; az -= w*x[2]*s/zb; }
  double y = sqrt(ax*ax + ay*ay + az*az) / g->a0, nu = 1.0 / (1.0 - exp(-sqrt(y))); a[0] = nu*ax; a[1] = nu*ay; a[2] = nu*az; }
static inline void ball(double M, double c, int plummer, const double *d, double *a) { double r2 = d[0]*d[0] + d[1]*d[1] + d[2]*d[2], w; if (plummer) { double q = r2 + c*c; w = G*M / (q*sqrt(q)); } else { double r = sqrt(r2) + 1e-9; w = G*M / (r*(r+c)*(r+c)); } a[0] -= w*d[0]; a[1] -= w*d[1]; a[2] -= w*d[2]; }
static void frame(double Ml, double al, const double *xl, double *f) { double z[3] = {-xl[0], -xl[1], -xl[2]}; f[0] = f[1] = f[2] = 0; if (Ml > 0) ball(Ml, al, 0, z, f); }     /* the Galaxy's own acceleration towards the Cloud */
static void deriv(const gal *g, double Ml, double al, const double *s, double *d) {   /* s: x_sgr v_sgr x_lmc v_lmc */
  double f[3], a[3], b[3]; frame(Ml, al, s + 6, f); galaxy(g, s, a); galaxy(g, s + 6, b);
  if (Ml > 0) { double q[3] = {s[0]-s[6], s[1]-s[7], s[2]-s[8]}; ball(Ml, al, 0, q, a); }
  for (int k = 0; k < 3; k++) { d[k] = s[3+k]; d[3+k] = a[k] - f[k]; d[6+k] = s[9+k]; d[9+k] = b[k] - f[k]; } }
static void rk4(const gal *g, double Ml, double al, double *s, double h) { double k1[12], k2[12], k3[12], k4[12], t[12]; int i;
  deriv(g, Ml, al, s, k1); for (i = 0; i < 12; i++) t[i] = s[i] + 0.5*h*k1[i]; deriv(g, Ml, al, t, k2); for (i = 0; i < 12; i++) t[i] = s[i] + 0.5*h*k2[i]; deriv(g, Ml, al, t, k3);
  for (i = 0; i < 12; i++) t[i] = s[i] + h*k3[i]; deriv(g, Ml, al, t, k4); for (i = 0; i < 12; i++) s[i] += h*(k1[i] + 2*k2[i] + 2*k3[i] + k4[i]) / 6; }
/* now: 12 numbers today. K steps of dt back. nrel stars per side at steps rel[j] (counted from the start). gs: nrel*2*3 unit normals. nz: normal of the dwarf's orbit plane. out: nrel*2 rows of 9 (x v, angle ahead of the dwarf in rad, side, last step within the tidal radius of the dwarf). orb: (K+1)*4 (r, x y z of the dwarf), may be null. frt: factor on the release distance. */
int stream(const gal *g, const double *now, double Ml, double al, double m, double as, double sig, int K, double dt, int nrel, const int *rel, const double *gs, const double *nz, double *out, double *orb, double frt) {
  double *S = malloc(sizeof(double) * 12 * (2*K + 1)), s[12]; int i, j, k, n = 0; if (!S) return -1;
  for (i = 0; i < 12; i++) s[i] = now[i];
  for (i = 0; i < 12; i++) S[12*2*K + i] = s[i];
  for (k = 2*K - 1; k >= 0; k--) { rk4(g, Ml, al, s, -0.5*dt); for (i = 0; i < 12; i++) S[12*k + i] = s[i]; }
  double *X = malloc(sizeof(double) * 9 * 2 * nrel), php = 0; int *J = malloc(sizeof(int) * 2 * nrel); int jr = 0;
  if (orb) for (k = 0; k <= K; k++) { double *q = S + 24*k; orb[4*k] = sqrt(q[0]*q[0]+q[1]*q[1]+q[2]*q[2]); orb[4*k+1] = q[0]; orb[4*k+2] = q[1]; orb[4*k+3] = q[2]; }
  for (k = 0; k < K; k++) { const double *p = S + 24*k, *q = p + 12;      /* q: bodies at the middle of the step */
    while (jr < nrel && rel[jr] <= k) { double r = sqrt(p[0]*p[0]+p[1]*p[1]+p[2]*p[2]), L[3] = {p[1]*p[5]-p[2]*p[4], p[2]*p[3]-p[0]*p[5], p[0]*p[4]-p[1]*p[3]}, om2 = (L[0]*L[0]+L[1]*L[1]+L[2]*L[2]) / (r*r*r*r), pp = look(g->P, g->n, g->dr, r), rt = cbrt(G*m / (om2 - pp));
      for (int sd = 0; sd < 2; sd++) { double e = sd ? 1 + frt*rt/r : 1 - frt*rt/r, *y = X + 9*n; for (i = 0; i < 3; i++) { y[i] = p[i]*e; y[3+i] = p[3+i] + sig * gs[3*(2*jr + sd) + i]; } y[6] = php; y[7] = sd; y[8] = k; J[n] = 2*jr + sd; n++; } jr++; }
    double fr[3], rq = sqrt(q[0]*q[0]+q[1]*q[1]+q[2]*q[2]), Lq[3] = {q[1]*q[5]-q[2]*q[4], q[2]*q[3]-q[0]*q[5], q[0]*q[4]-q[1]*q[3]}, rt2 = cbrt(G*m / ((Lq[0]*Lq[0]+Lq[1]*Lq[1]+Lq[2]*Lq[2]) / (rq*rq*rq*rq) - look(g->P, g->n, g->dr, rq))); rt2 *= rt2; frame(Ml, al, q + 6, fr);
    for (j = 0; j < n; j++) { double *y = X + 9*j, a[3], d[3]; for (i = 0; i < 3; i++) y[i] += 0.5*dt*y[3+i];
      galaxy(g, y, a); d[0] = y[0]-q[0]; d[1] = y[1]-q[1]; d[2] = y[2]-q[2]; if (d[0]*d[0]+d[1]*d[1]+d[2]*d[2] < rt2) y[8] = k + 1; ball(m, as, 1, d, a); if (Ml > 0) { d[0] = y[0]-q[6]; d[1] = y[1]-q[7]; d[2] = y[2]-q[8]; ball(Ml, al, 0, d, a); }
      for (i = 0; i < 3; i++) y[3+i] += dt*(a[i] - fr[i]);
      double r2 = y[0]*y[0]+y[1]*y[1]+y[2]*y[2]; y[6] += dt * (nz[0]*(y[1]*y[5]-y[2]*y[4]) + nz[1]*(y[2]*y[3]-y[0]*y[5]) + nz[2]*(y[0]*y[4]-y[1]*y[3])) / r2;
      for (i = 0; i < 3; i++) y[i] += 0.5*dt*y[3+i]; }
    { double r2 = q[0]*q[0]+q[1]*q[1]+q[2]*q[2]; php += dt * (nz[0]*(q[1]*q[5]-q[2]*q[4]) + nz[1]*(q[2]*q[3]-q[0]*q[5]) + nz[2]*(q[0]*q[4]-q[1]*q[3])) / r2; } }
  for (j = 0; j < n; j++) { double *o = out + 9*J[j]; for (i = 0; i < 9; i++) o[i] = X[9*j + i]; o[6] -= php; }
  free(S); free(X); free(J); return n; }
/* the dwarf with living gravity (AMENDMENT_A2): n stars s0 (n*6, relative to the centre) of mass w each, whose own pull is that of the mass they have inside each radius. out: n rows of 9 (x v, angle ahead of the dwarf, 1 if within 5 kpc of it today, last step within 3 kpc). orb as above. mb (K/10+1): mass within 3 kpc */
#define NB 72
int live(const gal *g, const double *now, double Ml, double al, double w, double eps, int K, double dt, int n, const double *s0, const double *nz, double *out, double *orb, double *mb) {
  double *S = malloc(sizeof(double) * 12 * (2*K + 1)), s[12], *X = malloc(sizeof(double) * 8 * n); int i, j, k; if (!S || !X) return -1;
  for (i = 0; i < 12; i++) S[24*K + i] = s[i] = now[i];
  for (k = 2*K - 1; k >= 0; k--) { rk4(g, Ml, al, s, -0.5*dt); for (i = 0; i < 12; i++) S[12*k + i] = s[i]; }
  if (orb) for (k = 0; k <= K; k++) { double *q = S + 24*k; orb[4*k] = sqrt(q[0]*q[0]+q[1]*q[1]+q[2]*q[2]); orb[4*k+1] = q[0]; orb[4*k+2] = q[1]; orb[4*k+3] = q[2]; }
  for (j = 0; j < n; j++) { for (i = 0; i < 6; i++) X[8*j+i] = S[i] + s0[6*j+i]; X[8*j+6] = 0; X[8*j+7] = 0; }
  const double l0 = log(0.05), dl = log(60.0/0.05) / NB; double php = 0, cum[NB + 1]; float *R = malloc(sizeof(float) * n);
  for (k = 0; k < K; k++) { const double *q = S + 24*k + 12; double fr[3], cnt[NB + 1]; for (i = 0; i <= NB; i++) cnt[i] = 0; frame(Ml, al, q + 6, fr);
    for (j = 0; j < n; j++) { double *y = X + 8*j; for (i = 0; i < 3; i++) y[i] += 0.5*dt*y[3+i]; double a = y[0]-q[0], b = y[1]-q[1], c = y[2]-q[2], u = (0.5*log(a*a + b*b + c*c + 1e-12) - l0) / dl; R[j] = u; if (u < NB) cnt[u < 0 ? 0 : (int)u + 1] += w; }
    cum[0] = cnt[0]; for (i = 1; i <= NB; i++) cum[i] = cum[i-1] + cnt[i];       /* cum[i]: mass inside the outer edge of cell i, i.e. radius 0.05 exp(i dl) */
    if (mb && k % 10 == 0) { int c3 = (int)((log(3.0) - l0) / dl); mb[k/10] = cum[c3]; }
    for (j = 0; j < n; j++) { double *y = X + 8*j, a[3], d[3], u = R[j], M; galaxy(g, y, a); d[0] = y[0]-q[0]; d[1] = y[1]-q[1]; d[2] = y[2]-q[2]; double r2 = d[0]*d[0]+d[1]*d[1]+d[2]*d[2];
      if (u >= NB) M = cum[NB]; else if (u < 0) M = cum[0]*exp(3*u*dl); else { int c = (int)u; M = cum[c] + (u - c)*(cum[c+1] - cum[c]); }
      double e2 = r2 + eps*eps, f = G*M / (e2*sqrt(e2)); a[0] -= f*d[0]; a[1] -= f*d[1]; a[2] -= f*d[2]; if (r2 < 9.0) y[7] = k + 1;
      if (Ml > 0) { d[0] = y[0]-q[6]; d[1] = y[1]-q[7]; d[2] = y[2]-q[8]; ball(Ml, al, 0, d, a); }
      for (i = 0; i < 3; i++) y[3+i] += dt*(a[i] - fr[i]);
      double q2 = y[0]*y[0]+y[1]*y[1]+y[2]*y[2]; y[6] += dt * (nz[0]*(y[1]*y[5]-y[2]*y[4]) + nz[1]*(y[2]*y[3]-y[0]*y[5]) + nz[2]*(y[0]*y[4]-y[1]*y[3])) / q2; for (i = 0; i < 3; i++) y[i] += 0.5*dt*y[3+i]; }
    { double q2 = q[0]*q[0]+q[1]*q[1]+q[2]*q[2]; php += dt * (nz[0]*(q[1]*q[5]-q[2]*q[4]) + nz[1]*(q[2]*q[3]-q[0]*q[5]) + nz[2]*(q[0]*q[4]-q[1]*q[3])) / q2; } }
  for (j = 0; j < n; j++) { double *o = out + 9*j, *y = X + 8*j; for (i = 0; i < 6; i++) o[i] = y[i]; o[6] = y[6] - php; double a = y[0]-now[0], b = y[1]-now[1], c = y[2]-now[2]; o[7] = (a*a + b*b + c*c < 25.0); o[8] = y[7]; }
  free(S); free(X); free(R); return n; }
