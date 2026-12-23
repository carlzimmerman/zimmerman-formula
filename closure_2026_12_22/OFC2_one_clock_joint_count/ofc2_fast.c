/* OFC2: the three slow loops. Units kpc, Msun, km/s. src(depth) = K1 (depth/P)^n is 4 pi G times the clock's density. information only; adopts nothing; changes no gate word */
#include <math.h>
static double law(double q, double a) { return .5*q + sqrt(.25*q*q + a*q); }
typedef struct { double GM, R, a, n, P, K; int own; } S;
static double src(const S*s, double d) { return d > 0 ? s->K*pow(d/s->P, s->n) : 0; }
static double pull(const S*s, int in, double r, double F) {
  if (in && s->own) return law((F > 1e-9 ? F : 1e-9)/(r*r), s->a);
  if (in) { double g = law(s->GM/(r*r), s->a), q = F/(s->a*r*r); return s->a*(g/(s->a+g)+q)/(s->a/(s->a+g)-q); }   /* only the clock's answer F is carried */
  double y = F/(s->a*r*r); return s->a*y/(1-y); }
static void rhs(const S*s, int in, double r, double F, double d, double*u) { u[0] = (in && s->own ? 1 : -1)*src(s, d)*r*r*r; u[1] = -pull(s, in, r, F)*r; }
/* outward from R/100; +1 too deep (the clock's flux used up), -1 too shallow (depth crosses 0). keep: pull at want[] while alive */
static int go(const S*s, double D0, int nw, const double*want, double*out) {
  int NI = 160, i, j; double hi = log(100.)/NI, ho = .01, l = log(s->R/100), F = s->own ? s->GM : 0, d = D0, a[2], b[2], c[2], e[2];
  double Mt = s->R*s->R*law(s->GM/(s->R*s->R), s->a) - s->GM; if (out) for (j = 0; j < nw; j++) out[j] = 0;
  for (i = 0; i < NI + 900; i++) { int in = i < NI; double h = in ? hi : ho, r = exp(l), m = exp(l+h/2), q = exp(l+h), F1, d1;
    if (i == NI) { if (s->own) { double g = law(F/(s->R*s->R), s->a); F = s->R*s->R*s->a*g/(s->a+g); } else F += Mt; }
    rhs(s, in, r, F, d, a); rhs(s, in, m, F+h/2*a[0], d+h/2*a[1], b); rhs(s, in, m, F+h/2*b[0], d+h/2*b[1], c); rhs(s, in, q, F+h*c[0], d+h*c[1], e);
    F1 = F+h/6*(a[0]+2*b[0]+2*c[0]+e[0]); d1 = d+h/6*(a[1]+2*b[1]+2*c[1]+e[1]);
    if (out) for (j = 0; j < nw; j++) { double w = log(want[j]); if (w > l-1e-9 && w <= l+h+(i == NI-1 ? 1e-9 : -1e-9)) { double t = (w-l)/h; out[j] = (1-t)*pull(s, in, r, F)+t*pull(s, in, q, F1); } }
    if (!isfinite(F1) || !isfinite(d1) || (in && !s->own && F1 <= -(q*q*law(s->GM/(q*q), s->a)-s->GM)) || (!in && F1 <= 0)) return 1;
    if (d1 <= 0) return -1; F = F1; d = d1; l += h; }
  return 1; }
void shoot(int own, double GM, double R, int N, const double*a0, const double*n, const double*P, double K, int nw, const double*want, double*out) {
  for (int k = 0; k < N; k++) { S s = { GM, R, a0[k], n[k], P[k], K, own }; double lo = 0, hi = 100*GM/R+80*sqrt(GM*a0[k]); for (int i = 0; i < 54; i++) { double c = .5*(lo+hi); if (go(&s, c, 0, 0, 0) > 0) hi = c; else lo = c; } go(&s, .5*(lo+hi), nw, want, out+k*nw); } }
/* OFC1's planted halo. lb: ln of ordinary mass on the half grid from i30 (2N+1 values), rows per cluster; Mc: cold mass on the grid from i30 */
void planted(int N, const int*ic, const double*n, const double*P, const double*psi0, double a0, double G, double rho, double l30, double dl, int ns, const double*lb, double*Mc, double*edge) {
  for (int k = 0; k < N; k++) { const double*b = lb+(long)ic[k]*(2*ns*2+1); double r30 = exp(l30), Mb = exp(b[0]), g = law(G*Mb/(r30*r30), a0), m30 = 0, h = dl/2; int i, j;
#define DEN(p) ((p) > 0 ? rho*pow((p)/P[k], n[k]) : 0)
    for (j = 0; j < 60; j++) { double s = 0; for (i = 0; i <= 60; i++) { double x = r30*i/60; s += (i == 0 || i == 60 ? 1 : i % 2 ? 4 : 2)*x*x*DEN(psi0[k]-g*x); } m30 = 4*M_PI*s*r30/180; g = .5*(g+law(G*(Mb+m30)/(r30*r30), a0)); }
    double p = psi0[k]-g*r30, m = m30, l = l30; double*M = Mc+(long)k*(ns+1); M[0] = m; edge[k] = NAN;
    for (i = 0; i < 2*ns; i++) { double r = exp(l), q = exp(l+h/2), t = exp(l+h), B0 = exp(b[2*i]), B1 = exp(b[2*i+1]), B2 = exp(b[2*i+2]);
      double a1 = -law(G*(B0+m)/(r*r), a0)*r, b1 = 4*M_PI*r*r*r*DEN(p), x = p+h/2*a1, y = m+h/2*b1, a2 = -law(G*(B1+y)/(q*q), a0)*q, b2 = 4*M_PI*q*q*q*DEN(x); x = p+h/2*a2; y = m+h/2*b2;
      double a3 = -law(G*(B1+y)/(q*q), a0)*q, b3 = 4*M_PI*q*q*q*DEN(x); x = p+h*a3; y = m+h*b3; double a4 = -law(G*(B2+y)/(t*t), a0)*t, b4 = 4*M_PI*t*t*t*DEN(x), z = p+h/6*(a1+2*a2+2*a3+a4);
      if (p > 0 && z <= 0) edge[k] = r*exp(h*p/(p-z)); p = z; m += h/6*(b1+2*b2+2*b3+b4); l += h; if (i % 2) M[(i+1)/2] = m; } } }
/* I(R;R) and I(100;R) for every draw and edge: Ph (nd, nx) = pull summed from 0 to the grid radius; radii given as grid place and weight, negative weight = below the grid, value |w| times the first */
static double rd(const double*Y, int i, double w) { return w < 0 ? -w*Y[0] : Y[i]*(1-w)+Y[i+1]*w; }
void integ(int nd, int nx, const double*Ph, double n, int nR, const int*iR, const double*wR, int nt, const int*is, const double*ws, const double*W, int nu, const int*iu, const double*wu, const double*V, double*I, double*Ic) {
  for (int k = 0; k < nd; k++) { const double*Y = Ph+(long)k*nx; for (int j = 0; j < nR; j++) { double p = rd(Y, iR[j], wR[j]), s = 0, c = 0, x; for (int t = 0; t < nt; t++) { x = p-rd(Y, is[j*nt+t], ws[j*nt+t]); if (x > 0) s += W[j*nt+t]*pow(x, n); } for (int t = 0; t < nu; t++) { x = p-rd(Y, iu[t], wu[t]); if (x > 0) c += V[t]*pow(x, n); } I[k*nR+j] = s; Ic[k*nR+j] = c; } } }
