/* LGF1: time back to the first closest approach (or to d = 0 for a radial orbit). kpc, km/s, Msun; time in kpc/(km/s).
   d'' = L^2/d^3 - lam (GM/d^2)[1 - S h K] + kL d; h = (1+mu d)exp(-mu d); S = 1 for look-back times below tl. Runs backward; Dormand-Prince 5(4), steps stop exactly at tl. */
#include <math.h>
static double acc(double d, double L2, double GM, double K, double mu, double kL, int S) { double g = GM / (d * d); if (S) g *= 1 - K * (1 + mu * d) * exp(-mu * d); return L2 / (d * d * d) - g + kL * d; }
#define F(dd, vv, kd, kv) { kd = -(vv); kv = -acc(dd, L2, GM, K, mu, kL, S); }
static double step(double d, double v, double h, double *dn, double *vn, double L2, double GM, double K, double mu, double kL, int S, double rtol) {
  double k1d,k1v,k2d,k2v,k3d,k3v,k4d,k4v,k5d,k5v,k6d,k6v,k7d,k7v; F(d,v,k1d,k1v)
  F(d+h*k1d/5, v+h*k1v/5, k2d,k2v)
  F(d+h*(3*k1d+9*k2d)/40, v+h*(3*k1v+9*k2v)/40, k3d,k3v)
  F(d+h*(44./45*k1d-56./15*k2d+32./9*k3d), v+h*(44./45*k1v-56./15*k2v+32./9*k3v), k4d,k4v)
  F(d+h*(19372./6561*k1d-25360./2187*k2d+64448./6561*k3d-212./729*k4d), v+h*(19372./6561*k1v-25360./2187*k2v+64448./6561*k3v-212./729*k4v), k5d,k5v)
  F(d+h*(9017./3168*k1d-355./33*k2d+46732./5247*k3d+49./176*k4d-5103./18656*k5d), v+h*(9017./3168*k1v-355./33*k2v+46732./5247*k3v+49./176*k4v-5103./18656*k5v), k6d,k6v)
  *dn = d+h*(35./384*k1d+500./1113*k3d+125./192*k4d-2187./6784*k5d+11./84*k6d); *vn = v+h*(35./384*k1v+500./1113*k3v+125./192*k4v-2187./6784*k5v+11./84*k6v);
  if (!(*dn > 0)) return 1e9; F(*dn,*vn,k7d,k7v)
  double ed = h*(71./57600*k1d-71./16695*k3d+71./1920*k4d-17253./339200*k5d+22./525*k6d-1./40*k7d), ev = h*(71./57600*k1v-71./16695*k3v+71./1920*k4v-17253./339200*k5v+22./525*k6v-1./40*k7v);
  double sd = rtol*(fabs(d)+1e-6), sv = rtol*(fabs(v)+1.0); return sqrt(0.5*(ed*ed/(sd*sd)+ev*ev/(sv*sv))); }
double age(double d, double v, double vt, double GM, double K, double mu, double kL, double tl, double tmax, double rtol, double hfac) {
  double L2 = d*vt*d*vt, t = 0, h = 1e-3*d/(fabs(v)+50), dn, vn; int S = tl > 0, seen = v > 0; 
  for (long n = 0; n < 4000000 && t < tmax; n++) {
    int hit = 0; double hh = h; if (S && t + hh >= tl) { hh = tl - t; hit = 1; }
    double e = step(d, v, hh, &dn, &vn, L2, GM, K, mu, kL, S, rtol);
    if (e > 1) { h = hh * fmax(0.2, 0.9*pow(e, -0.2)); continue; }
    if (L2 > 0) { if (v > 0) seen = 1; if (seen && v > 0 && vn <= 0) { double a = 0, b = hh, m; for (int i = 0; i < 80; i++) { m = 0.5*(a+b); step(d, v, m, &dn, &vn, L2, GM, K, mu, kL, S, rtol); if (vn > 0) a = m; else b = m; } return t + b; } }
    else if (dn < 0.05) return t + hh + dn / fmax(fabs(vn), 1e-9) * 2./3;
    d = dn; v = vn; t += hh; h = (hit ? h : hh) * hfac * fmin(4, fmax(0.2, 0.9*pow(fmax(e, 1e-12), -0.2))) ; if (hit) { S = 0; h = fmin(h, 1e-2*d/(fabs(v)+50)); }
  }
  return tmax; }
