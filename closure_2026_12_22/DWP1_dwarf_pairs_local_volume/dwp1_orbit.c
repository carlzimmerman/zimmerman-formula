/* DWP1: relative orbit of two galaxies from redshift 20 to today, in the plane of the orbit. Units kpc, km/s; time kpc/(km/s). Pull a(r) from a table, evenly spaced in ln r, softened with 1 kpc. */
#include <math.h>
static double H0, OM, OL, L0_, DL; static const double *TA; static int NT, BG;
static double pull(double r){ double x = (log(r) - L0_) / DL; if (x < 0) x = 0; int i = (int)x; if (i > NT - 2) i = NT - 2; double q = r*r + 1.0; return exp(TA[i] + (x - i) * (TA[i+1] - TA[i])) * r*r*r / (q * sqrt(q)); }
static double bgr(double t){ if (BG < 0) return 0; double a = OL*H0*H0; if (BG == 1){ double s = sinh(1.5 * sqrt(OL) * H0 * t); a -= 0.5*OL*H0*H0/(s*s); } return a; }      /* Lambda, less mean matter */
static void acc(double b, double x, double y, double tq, double *ax, double *ay){ double r = sqrt(x*x + y*y) + 1e-9, f = -pull(r) / r + b; *ax = f*x - tq*y/(r*r); *ay = f*y + tq*x/(r*r); }
static long run(double t, double tend, double *X, double tq, double tm, double eps, int stop, double *tt){
  double x = X[0], y = X[1], u = X[2], v = X[3]; long s = 0;
  while (t < tend && s < 3000000){
    double r = sqrt(x*x + y*y), q = sqrt(r*r + 1.0), w = sqrt(u*u + v*v), a0x, a0y, a1x, a1y, a2x, a2y, a3x, a3y, T = t < tm ? tq : 0.0; acc(bgr(t), x, y, T, &a0x, &a0y);
    double d = eps * fmin(q / (w + 1e-9), sqrt(q / (sqrt(a0x*a0x + a0y*a0y) + 1e-12))); if (d > 0.2*t) d = 0.2*t*1.0; if (d > tend - t) d = tend - t; if (t < tm && d > tm - t && tm > t + 1e-12) d = tm - t; double b1 = bgr(t + 0.5*d), b2 = bgr(t + d);
    acc(b1, x + 0.5*d*u, y + 0.5*d*v, T, &a1x, &a1y); double u1 = u + 0.5*d*a0x, v1 = v + 0.5*d*a0y; acc(b1, x + 0.5*d*u1, y + 0.5*d*v1, T, &a2x, &a2y); double u2 = u + 0.5*d*a1x, v2 = v + 0.5*d*a1y;
    acc(b2, x + d*u2, y + d*v2, T, &a3x, &a3y); double u3 = u + d*a2x, v3 = v + d*a2y, xo = x, uo = u;
    x += d/6 * (u + 2*u1 + 2*u2 + u3); y += d/6 * (v + 2*v1 + 2*v2 + v3); u += d/6 * (a0x + 2*a1x + 2*a2x + a3x); v += d/6 * (a0y + 2*a1y + 2*a2y + a3y); t += d; s++;
    if (stop && u <= 0){ double z = uo / (uo - u + 1e-30); t -= d * (1 - z); x -= 0.5 * d * (1 - z) * u; (void)xo; break; } }
  X[0] = x; X[1] = y; X[2] = u; X[3] = v; *tt = t; return s; }
/* bg: 1 mean matter and Lambda, 0 Lambda only, -1 neither. Pass 1, radial, finds the largest distance rm at time tm; pass 2 has a sideways push that brings h to eta times the round value at rm by tm. */
int orbits(int n, const double *ri, const double *eta, int nt, const double *ta, double l0, double dl, int bg, double h0, double om, double ti, double tend, const double *vi, double eps, double *r_, double *vr, double *vt, double *rm_){
  H0 = h0; OM = om; OL = 1 - om; TA = ta; L0_ = l0; DL = dl; NT = nt; BG = bg; long tot = 0;
  for (int k = 0; k < n; k++){
    double A[4] = {ri[k], 0, vi[k], 0}, B[4] = {ri[k], 0, vi[k], 0}, tm, te; tot += run(ti, tend, A, 0, -1, eps, 1, &tm); double rm = A[0]; rm_[k] = rm;
    if (rm < 2.0 && bg >= 0){ r_[k] = rm; vr[k] = vt[k] = 0; continue; }                /* never reaches the closest link */
    double hc = eta[k] * sqrt(pull(rm) * rm) * rm; B[3] = hc * (ti < tm ? ti / tm : 1.0) / ri[k]; tot += run(ti, tend, B, hc / tm, tm, eps, 0, &te); double r = sqrt(B[0]*B[0] + B[1]*B[1]); r_[k] = r; vr[k] = (B[0]*B[2] + B[1]*B[3]) / r; vt[k] = fabs(B[0]*B[3] - B[1]*B[2]) / r; }
  return (int)(tot / n); }
