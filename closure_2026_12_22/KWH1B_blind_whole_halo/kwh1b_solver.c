/* KWH1B: halos of CLF3's term with a core, a gap and a shell; light of thin spheres; clusters. See PLAN.md.
   Lengths 1/mu, S = mu|Xi|/a0, u = |grad Xi|/a0, m = G M_b mu^2/a0, h = H_u = J' + s, f = u - h.
   Clock: (x^2 f)' = charge - x^2 eta_S. Charge at rest (u = g): (x^2 h)' = x^2 eta_S. eta_S = S W. S' = -u.
   Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define NT 6001
static double HS = 1; void seth(double s) { HS = s; }                     /* step factor, for the check of the step */
static double TH = -1, T0 = -90, DT_ = 0.03, lnu1[NT], dl[NT];
static double Jp(double u) { return u * u / (1 + u); }
static double law(double n) { return n / 2 + sqrt(n * n / 4 + n); }
/* Th(u1) = eta(0,S)/theta = (ux - ln(1+ux)) + J'(u1)(u1-ux) - (J(u1)-J(ux)), J = u^2/2 - u + ln(1+u) */
static double Thf(double u) {
  if (u < 2e-2) { double s = 0, p = u * u * u, c[9] = {2. / 3, -5. / 4, 9. / 5, -7. / 3, 20. / 7, -27. / 8, 35. / 9, -22. / 5, 54. / 11}; for (int i = 0; i < 9; i++) { s += c[i] * p; p *= u; } return s; }
  return u - log1p(u) - u * u / (2 * (1 + u) * (1 + u)); }
double thcheck(double u) { double ux = Jp(u), J1 = u * u / 2 - u + log1p(u), Jx = ux * ux / 2 - ux + log1p(ux); return (ux - log1p(ux)) + ux * (u - ux) - (J1 - Jx); }
double thseries(double u) { return Thf(u); }
static double dTh(double u) { double ux = Jp(u); return (u * u + 2 * u) / ((1 + u) * (1 + u)) * (u - ux); }
void setth(double th) {
  if (th == TH) return; TH = th; if (th == 0) return;
  double lu = (T0 - log(2. / 3)) / 3;
  for (int i = 0; i < NT; i++) { double y = T0 + i * DT_; for (int k = 0; k < 60; k++) { double u = exp(lu), g = log(Thf(u)) - y, d = dTh(u) * u / Thf(u); double st = g / d; lu -= st; if (fabs(st) < 1e-14) break; } double u = exp(lu); lnu1[i] = lu; dl[i] = Thf(u) / (u * dTh(u)); lu += dl[i] * DT_; } }
double u1of(double S) {
  if (TH == 0) return 1e300; if (S <= 1e-19) return 0;
  double y = (log(S * S / (2 * TH)) - T0) / DT_; int i = (int)y; if (i < 0) i = 0; if (i > NT - 2) i = NT - 2; double t = y - i, a = t * t * (3 - 2 * t);
  return exp(lnu1[i] * (1 - a) + lnu1[i + 1] * a + DT_ * (dl[i] * t * (1 - t) * (1 - t) - dl[i + 1] * t * t * (1 - t))); }
static double Wof(double u, double u1) { if (u >= u1) return 0; double ux = Jp(u1); return u <= ux ? 1 : (u1 - u) / (u1 - ux); }
/* pull of a clock with flux f and no condition on gravity */
double u_free(double f, double S, double *W) {
  if (TH == 0) { *W = 1; return f < 1 ? f / (1 - f) : INFINITY; }
  double u1 = u1of(S), ux = u1 / (1 + 1 / u1), u; if (u1 == 0) { *W = 0; return f < 1 ? f / (1 - f) : INFINITY; }
  double f1 = f / (1 - TH); u = f1 < 1 ? f1 / (1 - f1) : INFINITY; if (u <= ux) { *W = 1; return u; }
  double c = f + TH * ux, b = 1 - c, q = sqrt(b * b + 4 * TH * c); u = b > 0 ? 2 * c / (q + b) : (q - b) / (2 * TH); if (u < u1) { *W = Wof(u, u1); return u; }
  *W = 0; return f < 1 ? f / (1 - f) : INFINITY; }
/* pull where charge rests: h = H_u given */
double u_rest(double h, double S, double *W) {
  if (TH == 0) { *W = 1; return law(h); }
  double u1 = u1of(S), ux = u1 > 0 ? u1 / (1 + 1 / u1) : 0; double b = h - TH, q = sqrt(b * b + 4 * h), u = b < 0 ? 2 * h / (q - b) : (b + q) / 2; if (u <= ux) { *W = 1; return u; }
  double n = (h - TH * ux) / (1 - TH); if (n > 0) { u = law(n); if (u < u1) { *W = Wof(u, u1); return u; } }
  *W = 0; return law(h); }
double hu(double u, double S) { double J = Jp(u); if (TH == 0) return J; double u1 = u1of(S); if (u >= u1) return J; double a = u / (1 + u), b = Jp(u1) - J; return J + TH * (a < b ? a : b); }
double etaS(double u, double S) { return TH == 0 ? S : S * Wof(u, u1of(S)); }
/* ---- outside: one family in the amplitude, inward from x = 30 */
#define X0 30.0
static int NX = 0, NA = 0; static double LX0, HX; static double *LS = 0, *LU = 0;
void outside(double th, double h, int keep, double xmin, int na, double la0, double la1, int *nx, double *oS, double *oU) {
  setth(th); int n = (int)(log(X0 / xmin) / h / keep) + 1; *nx = n; if (!oS) return;
  for (int j = 0; j < na; j++) {
    double A = exp(la0 + (la1 - la0) * j / (na - 1)), S = A * exp(-X0) / X0, u = S * (1 + 1 / X0), P = X0 * X0 * (u - hu(u, S)), t = log(X0), W; int dead = 0;
    for (int i = 0; i < n; i++) {
      oS[(n - 1 - i) * (long)na + j] = dead ? NAN : log(S); oU[(n - 1 - i) * (long)na + j] = dead ? NAN : log(u);
      for (int k = 0; k < keep && !dead; k++) {
        double x = exp(t), y = exp(t - h / 2), z = exp(t - h), s1, p1, s2, p2, s3, p3, s4, p4, v;
        v = u_free(P / x / x, S, &W); s1 = -v * x; p1 = -x * x * x * S * W;
        v = u_free((P - h / 2 * p1) / y / y, S - h / 2 * s1, &W); s2 = -v * y; p2 = -y * y * y * (S - h / 2 * s1) * W;
        v = u_free((P - h / 2 * p2) / y / y, S - h / 2 * s2, &W); s3 = -v * y; p3 = -y * y * y * (S - h / 2 * s2) * W;
        v = u_free((P - h * p3) / z / z, S - h * s3, &W); s4 = -v * z; p4 = -z * z * z * (S - h * s3) * W;
        S -= h / 6 * (s1 + 2 * s2 + 2 * s3 + s4); P -= h / 6 * (p1 + 2 * p2 + 2 * p3 + p4); t -= h; if (!isfinite(S) || !isfinite(P) || P / z / z > .9995) { dead = 1; break; } u = u_free(P / z / z, S, &W); if (!isfinite(u)) dead = 1; } } } }
void useout(int nx, int na, double lx0, double hx, double *s, double *u) { NX = nx; NA = na; LX0 = lx0; HX = hx; LS = s; LU = u; }
static double row(int i, double lu) { double *U = LU + i * (long)NA, *S = LS + i * (long)NA; int a = 0, b = NA - 1; while (b > 0 && !isfinite(U[b])) b--; if (lu <= U[0]) return S[0] + (lu - U[0]); if (lu >= U[b]) return NAN; while (b - a > 1) { int c = (a + b) / 2; if (U[c] <= lu) a = c; else b = c; } double w = (lu - U[a]) / (U[b] - U[a]); return S[a] + w * (S[b] - S[a]); }
double lnSout(double lx, double lu) { double y = (lx - LX0) / HX; int i = (int)y; if (i < 0 || i > NX - 2) return NAN; double w = y - i; return (1 - w) * row(i, lu) + w * row(i + 1, lu); }
/* ---- the core in closed form, xi = x/sqrt(m): S = sqrt(m) (C - B(xi)) */
static double Bf(double xi) { return asinh(2 * xi) - (1 + sqrt(1 + 4 * xi * xi)) / (2 * xi); }
double Bcore(double xi) { return Bf(xi); }
static double lawpull(double xi) { return law(1 / (xi * xi)); }
static double soft(double m, double C, double xi) { double S = sqrt(m) * (C - Bf(xi)); return S <= 0 ? 1 : log(lawpull(xi) / u1of(S)); }
/* first radius where the law's pull drops to u1; 0 if the depth runs out first; -1 if stiff at the centre */
double softedge(double m, double C) {
  double a = 1e-4, d = .01; if (soft(m, C, a) < 0) return -1;
  for (int i = 1; i < 2500; i++) { double b = 1e-4 * exp(i * d); if (C - Bf(b) <= 0) return 0; if (soft(m, C, b) < 0) { for (int k = 0; k < 60; k++) { double c = sqrt(a * b); if (soft(m, C, c) < 0) b = c; else a = c; } return a; } a = b; } return 0; }
/* core alone: constant C that meets the outside at xi_c; least of ln(u/u1) inside in *ins */
double corealone(double m, double xi, double *ins) { double s = lnSout(log(xi * sqrt(m)), log(lawpull(xi))), C = Bf(xi) + exp(s) / sqrt(m); double w = 1e9; for (int i = 0; i <= 400; i++) { double v = soft(m, C, xi * exp(-6. * i / 400)); if (v < w) w = v; } *ins = w; return C; }
/* ---- steps. mode 0: no charge, state (S, P = x^2 f); mode 1: charge at rest, state (S, F = x^2 h) */
static void step1(int mode, double t, double h, double *S, double *P) {
  double x = exp(t), y = exp(t + h / 2), z = exp(t + h), W, v, a[4], b[4], q[4] = {0, h / 2, h / 2, h}, X[4] = {x, y, y, z};
  for (int k = 0; k < 4; k++) { double s = *S + (k ? q[k] * a[k - 1] : 0), p = *P + (k ? q[k] * b[k - 1] : 0), r = X[k]; v = mode ? u_rest(p / r / r, s, &W) : u_free(p / r / r, s, &W); a[k] = -v * r; b[k] = (mode ? 1 : -1) * r * r * r * s * W; }
  *S += h / 6 * (a[0] + 2 * a[1] + 2 * a[2] + a[3]); *P += h / 6 * (b[0] + 2 * b[1] + 2 * b[2] + b[3]); }
/* a step that crosses a corner of the term (u = u1 or u = ux) is cut into 16 */
static int side(int mode, double t, double S, double P) { if (TH == 0) return 0; double W, u = mode ? u_rest(P / exp(2 * t), S, &W) : u_free(P / exp(2 * t), S, &W), a = u1of(S); return (u > a) * 2 + (u > Jp(a)); }
static void step(int mode, double t, double h, double *S, double *P) {
  double s = *S, p = *P; step1(mode, t, h, &s, &p); if (s > 0 && p > 0 && side(mode, t, *S, *P) != side(mode, t + h, s, p)) { s = *S; p = *P; for (int i = 0; i < 16; i++) step1(mode, t + i * h / 16, h / 16, &s, &p); } *S = s; *P = p; }
/* d ln(x^2 u)/d ln x of resting charge that starts at (t, S, F) */
static double restslope(double t, double S, double F) { double W, e = 1e-5, s = S, f = F, u = u_rest(F / exp(2 * t), S, &W); step(1, t, e, &s, &f); double v = u_rest(f / exp(2 * (t + e)), s, &W); return 2 + log(v / u) / e; }
/* one halo for the constant C. th > 0: core to frac x the soft part's edge, gap, shell. th = 0 or full = 1: charge at rest from the centre.
   info: xi_c, xi_2 (start of the shell), slope at the soft edge, largest x^2u/M in the gap, least, code. Returns number of ends: rows (ln x3, X, sign, least slope so far, S, u).
   prof (if given): rows (ln x, S, u, mass inside / M_b, x^2 h) with *np rows; kind in prof[5]: 0 core 1 gap 2 shell */
int halo(double m, double C, double frac, int full, double Xmax, int maxend, double *info, double *ends, int maxp, double *prof, int *np) {
  double rm = sqrt(m), t, S, P, F, W, h = .002 * HS, HF = 1, xic, Mc; int n = 0, k = 0; memset(info, 0, 6 * sizeof(double)); if (np) *np = 0;
#define PUT(K, tt, SS, uu, MM, FF) if (prof && k < maxp) { double *q = prof + 6 * k++; q[0] = tt; q[1] = SS; q[2] = uu; q[3] = MM; q[4] = FF; q[5] = K; }
  if (full) { t = log(1e-3 * rm); S = rm * (C - Bf(1e-3)); F = m; Mc = m; info[0] = 0; info[1] = 1e-3; HF = 4; }   /* smooth: longer steps */
  else {
    double xs = softedge(m, C); if (xs <= 0) { info[5] = xs < 0 ? 1 : 2; return 0; }
    xic = frac * xs; info[0] = xic; Mc = m * xic * xic * lawpull(xic); t = log(xic * rm); S = rm * (C - Bf(xic)); double u = lawpull(xic), x = exp(t), sl;
    if (prof) for (int i = 0; i <= 2000; i++) { double xi = xic * exp(-9. + 9. * i / 2000), uu = lawpull(xi); PUT(0, log(xi * rm), rm * (C - Bf(xi)), uu, xi * xi * uu, m) }
    P = x * x * u / (1 + u); F = m; sl = frac < 1 ? -1 : restslope(t, S, F); info[2] = sl; info[3] = info[4] = 1; int start = sl > 0, one = frac == 1 && sl <= 0; double d0 = one;      /* below the soft part's edge u leaves g upward when resting charge has a slope below 0 */
    while (!start) {
      double s = S, p = P; step(0, t, h, &s, &p); double tt = t + h, xx = exp(tt); if (s <= 0 || p <= 0 || tt > log(28.)) { info[5] = 3; if (np) *np = k; return 0; }
      double v = u_free(p / xx / xx, s, &W), d = log(v * xx * xx / Mc);
      if (d0 != 0 && (d > 0) != (d0 > 0)) {            /* u = g again: find it inside the step */
        double a = 0, b = h; for (int i = 0; i < 50; i++) { double c = (a + b) / 2, s2 = S, p2 = P; step(0, t, c, &s2, &p2); double xc = exp(t + c), dc = log(u_free(p2 / xc / xc, s2, &W) * xc * xc / Mc); if ((dc > 0) == (d0 > 0)) a = c; else b = c; }
        double s2 = S, p2 = P; step(0, t, b, &s2, &p2); double tb = t + b, f2 = Mc - p2; if (one && restslope(tb, s2, f2) <= 0) { tb = tt; s2 = s; f2 = Mc - p; }       /* back within the first step: the start is known to that step */
        if (restslope(tb, s2, f2) > 0) { t = tb; S = s2; F = f2; start = 1; double xb = exp(tb); PUT(1, tb, S, Mc / xb / xb, Mc / m, F) break; } }
      S = s; P = p; t = tt; d0 = d; one = 0; double r = exp(d); if (r > info[3]) info[3] = r; if (r < info[4]) info[4] = r; PUT(1, t, S, v, Mc / m, xx * xx * v - P) }
    info[1] = exp(t) / rm; }
  double q0 = NAN, lo = 9, u = u_rest(F / exp(2 * t), S, &W), t0, u0, S0, F0; PUT(2, t, S, u, exp(2 * t) * u / m, F)
  { double so = lnSout(t, log(u)); if (isfinite(so)) q0 = log(S) - so; info[5] = 0; }
  h = .001 * HS * HF; while (1) {
    t0 = t; u0 = u; S0 = S; F0 = F; step(1, t, h, &S, &F); t += h; if (S <= 0) { info[5] = 4; break; } double x = exp(t); u = u_rest(F / x / x, S, &W); double sl = 2 + log(u / u0) / h, X = x * x * u / m - 1; if (sl < lo) lo = sl; if (sl <= 0) { info[5] = 5; break; }
    double so = lnSout(t, log(u)), q = isfinite(so) ? log(S) - so : NAN; if (x > 25) { info[5] = 6; break; }
    PUT(2, t, S, u, 1 + X, F)
    if (isfinite(q) && isfinite(q0) && (q > 0) != (q0 > 0)) {       /* the outside is met inside this step: halve */
      double a = 0, b = h, s2 = S, f2, u2 = u; for (int i = 0; i < 40; i++) { double c = (a + b) / 2, W2; s2 = S0; f2 = F0; step(1, t0, c, &s2, &f2); u2 = u_rest(f2 / exp(2 * (t0 + c)), s2, &W2); double v = log(s2) - lnSout(t0 + c, log(u2)); if ((v > 0) == (q0 > 0)) a = c; else b = c; }
      if (n < maxend) { double *e = ends + 6 * n++; e[0] = t0 + b; e[1] = exp(2 * e[0]) * u2 / m - 1; e[2] = q0 > 0 ? 1 : -1; e[3] = lo; e[4] = s2; e[5] = u2; } }
    q0 = q; if (X > Xmax) { info[5] = 7; break; } }
  if (np) *np = k; return n; }
void scan(double m, int nC, const double *C, double frac, int full, double Xmax, int maxend, double *info, double *ends, int *n) { for (int i = 0; i < nC; i++) n[i] = halo(m, C[i], frac, full, Xmax, maxend, info + 6 * i, ends + 6L * maxend * i, 0, 0, 0); }
/* ---- light. K(q) = integral of G dq/q for a thin sphere, G = pi p^2 DeltaSigma / mass, q = p/a */
static double Kq(double q) { if (q >= 1) return .5 - log(2.) + log(q); double c = sqrt(1 - q * q); if (q < .02) { double q4 = q * q * q * q; return -q4 / 32 - q4 * q * q / 48; } return .5 - .5 * c + log((1 + c) / 2); }
double Ksphere(double q) { return Kq(q); }
/* spheres (a, dM) plus a point: mean DeltaSigma over each ring, mass / length^2 */
void rings(int n, const double *a, const double *dM, double point, int nr, const double *e, double *out) {
  double k[64]; for (int i = 0; i <= nr; i++) { double s = point * log(e[i]); for (int j = 0; j < n; j++) s += dM[j] * Kq(e[i] / a[j]); k[i] = s; }
  for (int i = 0; i < nr; i++) out[i] = 2 * (k[i + 1] - k[i]) / M_PI / (e[i + 1] * e[i + 1] - e[i] * e[i]); }
/* the law's core for many edges at once, and shells: used through rings() */
/* ---- clusters. r (kpc) uniform in ln r; g (km^2/s^2/kpc), Ph = pull summed from 0; Mb ordinary mass; a0, G in the same units; mk per kpc.
   For every edge R = r[iR]: need(R) = charge the clock asks inside R, and inside rc; Mq = charge read off at rc and at R */
void cluster(int nd, int nx, const double *r, double dl_, const double *g, const double *Ph, const double *Mb, double mk, double a0, double G, int nR, const int *iR, int ic, double wc, double *need, double *needc, double *MqR, double *Mqc) {
#pragma omp parallel for
  for (int d = 0; d < nd; d++) { const double *gd = g + (long)d * nx, *pd = Ph + (long)d * nx, *bd = Mb + (long)d * nx;
    for (int k = 0; k < nR; k++) { int e = iR[k]; double PR = pd[e], s = 0, old = 0, c0 = 0, c1 = 0;
      for (int i = 0; i <= e; i++) { double S = mk * (PR - pd[i]) / a0, u = gd[i] / a0, y = S > 0 ? r[i] * r[i] * r[i] * etaS(u, S) : 0; if (i == 0) s = y / 3; else s += .5 * dl_ * (y + old); old = y; if (i == ic) c0 = s; if (i == ic + 1) c1 = s; }
      need[d * nR + k] = s * mk * a0 / G; needc[d * nR + k] = (c0 * (1 - wc) + c1 * wc) * mk * a0 / G; MqR[d * nR + k] = r[e] * r[e] * a0 * Jp(gd[e] / a0) / G - bd[e];
      double q[2]; for (int j = 0; j < 2; j++) { int i = ic + j; double S = mk * (PR - pd[i]) / a0; q[j] = r[i] * r[i] * a0 * hu(gd[i] / a0, S > 0 ? S : 0) / G - bd[i]; } Mqc[d * nR + k] = q[0] * (1 - wc) + q[1] * wc; } } }
/* planted standing halo: depth psi0 at the centre, constant pull inside r[i0] as OFC1. Out: mass read by Newton on r, charge read off, least growth of the resting charge */
double plant(int nx, const double *r, double dl_, const double *lMb, double mk, double a0, double G, int i0, double psi0, double *MN) {
  double r0 = r[i0], Mb0 = exp(lMb[i0]), gg = a0 * law(G * Mb0 / r0 / r0 / a0), mc = 0, W, edge = 0; int N = 400;
  for (int it = 0; it < 300; it++) { double s = 0; for (int i = 0; i <= N; i++) { double x = r0 * i / N, S = mk * (psi0 - gg * x) / a0; double y = S > 0 ? x * x * etaS(gg / a0, S) : 0; s += y * (i == 0 || i == N ? 1 : i % 2 ? 4 : 2); } mc = s * r0 / N / 3 * mk * a0 / G; double S = mk * (psi0 - gg * r0) / a0, v = a0 * u_rest(G * (Mb0 + mc) / r0 / r0 / a0, S > 0 ? S : 0, &W); if (fabs(v / gg - 1) < 1e-11) break; gg = .5 * (gg + v); }
  double psi = psi0 - gg * r0, h = dl_ / 4; for (int i = 0; i <= i0; i++) MN[i] = gg * r[i] * r[i] / G; double t = log(r0);
  for (int i = i0; i < nx - 1; i++) for (int k = 0; k < 4; k++) { double a[4], b[4], q[4] = {0, h / 2, h / 2, h};
      for (int j = 0; j < 4; j++) { double p = psi + (j ? q[j] * a[j - 1] : 0), c = mc + (j ? q[j] * b[j - 1] : 0), w = (k * h + q[j]) / dl_, x = exp(t + q[j]), M = exp(lMb[i] * (1 - w) + lMb[i + 1] * w), S = p > 0 ? mk * p / a0 : 0, u = u_rest(G * (M + c) / x / x / a0, S, &W); a[j] = -a0 * u * x; b[j] = S > 0 ? x * x * x * mk * a0 * S * W / G : 0; }
      double p = psi + h / 6 * (a[0] + 2 * a[1] + 2 * a[2] + a[3]); if (psi > 0 && p <= 0) edge = exp(t + h * psi / (psi - p)); psi = p; mc += h / 6 * (b[0] + 2 * b[1] + 2 * b[2] + b[3]); t += h;
      if (k == 3) { double x = r[i + 1], S = psi > 0 ? mk * psi / a0 : 0; MN[i + 1] = x * x * a0 * u_rest(G * (exp(lMb[i + 1]) + mc) / x / x / a0, S, &W) / G; } }
  return edge; }
