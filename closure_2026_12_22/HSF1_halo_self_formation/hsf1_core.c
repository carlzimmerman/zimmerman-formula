/* HSF1: CLF3's term run in time, one radial dimension. Equations and their sources: FROZEN_CRITERIA.md section 3. Adopts nothing.
   Units kpc, km/s, Msun, time kpc/(km/s) = 0.97779 Gyr. In the field solve pulls are in a0; X = -Xi/a0 (kpc), S = mu X.
   Each step: (1) hold equation on a logarithmic mesh by Newton's method, (2) pull a0 u at every shell from its own enclosed charge, (3) move.
   Reading S: shells keep their order; those that meet share one speed, charge and momentum conserved (projection onto ordered shells).
   Reading M: shells pass through each other. Reading H (run_h): one clock on a fixed mesh, speed jump regardless of charge. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define G 4.300917270e-6
#define PI 3.14159265358979323846
static double TH = 0.8, EPS = 1e-4; static int KEY = 1;

/* ---- the term: clf3_term.py, FROZEN_CRITERIA.md of CLF3 section 2 ---- */
static double Th(double u) { return u < 2e-3 ? u*u*u*(2./3 - 5*u/4 + 9*u*u/5 - 7*u*u*u/3) : u - log1p(u) - u*u/(2*(1+u)*(1+u)); }
static double Jp(double u) { return u*u/(1+u); }
static double J0(double u) { return u < 1e-3 ? u*u*u/3 - u*u*u*u/4 : u*u/2 - u + log1p(u); }
#define NL 24000
static double *TL = 0; static const double LT0 = -90, LT1 = 32;               /* ln u1 on an even grid of ln(S^2/2 theta) */
static void table(void) {
  if (TL) return;
  double *t = malloc((NL+1)*sizeof(double));
  for (int i = 0; i <= NL; i++) {
    double lt = LT0 + (LT1-LT0)*i/NL, lo = -40, hi = 40;
    for (int k = 0; k < 70; k++) { double c = (lo+hi)/2; if (log(Th(exp(c))) < lt) lo = c; else hi = c; }
    t[i] = (lo+hi)/2; }
  TL = t; }
static double u1of(double S) {                                                /* theta Th(u1) = S^2/2 */
  double x = (2*log(S > 1e-17 ? S : 1e-17) - log(2*TH) - LT0)*NL/(LT1-LT0);
  if (x < 0) x = 0;
  if (x > NL-1) x = NL-1;
  int i = (int)x; return exp(TL[i] + (x-i)*(TL[i+1]-TL[i])); }
/* flux f, slopes f_u and f_S; E = eta_S, slopes E_u and E_S; at pull u >= 0 and depth S. EPS u: a small guard against the flux cap */
static void term1(double u, double S, double u1, double *f, double *fu, double *fS, double *E, double *Eu, double *ES) {
  double q = 1+u, s = 0, su = 0, sS = 0; *E = 0; *ES = 0;
  if (!KEY) { *E = S; *ES = 1; }
  else {
    double ux = u1*u1/(1+u1);
    if (u < ux) { s = TH*u/q; su = TH/(q*q); *E = S; *ES = 1; }
    else if (u < u1) {
      double W = (1+u1)*(1-u/u1), d1 = S*(1+u1)*(1+u1)*(1+u1)/(TH*u1*u1*(2+u1));   /* d1 = du1/dS */
      s = TH*(Jp(u1)-Jp(u)); su = -TH*u*(2+u)/(q*q); sS = S*(1+u1)/u1; *E = S*W; *ES = W + S*(1+u/(u1*u1))*d1; } }
  *f = u/q - s + EPS*u; *fu = 1/(q*q) - su + EPS; *fS = -sS; *Eu = -sS; }
static void term(double u, double S, double *f, double *fu, double *fS, double *E, double *Eu, double *ES) { term1(u, S, KEY ? u1of(S) : 0, f, fu, fS, E, Eu, ES); }
static double etaf(double u, double S) {
  if (!KEY) return S*S/2;
  double a = u1of(S), X = a*a/(1+a);
  if (u >= a) return 0;
  if (u >= X) return TH*(Jp(a)*(a-u) - (J0(a)-J0(u)));
  return TH*(Jp(a)*(a-X) - (J0(a)-J0(X)) + (X-log1p(X)) - (u-log1p(u))); }
static double finv(double f, double S) {                                      /* pull from flux, closed form (clf3_term.uof); above f = 0.98 (pull 49 a0, only in passing at the wall) the tangent is followed */
  double sg = f < 0 ? -1 : 1, lin = 0; f = fabs(f);
  if (f > 0.98) { lin = (f-0.98)*2500; f = 0.98; }
  if (!KEY) return sg*(f/(1-f) + lin);
  double u1 = u1of(S), ux = u1*u1/(1+u1);
  if (f <= (1-TH)*ux/(1+ux)) { double g = f/(1-TH); return sg*g/(1-g); }
  if (f >= u1/(1+u1)) return sg*(f/(1-f) + lin);
  double c = f + TH*Jp(u1), d = sqrt((1-c)*(1-c) + 4*TH*c);
  return sg*(c < 1 ? 2*c/(d + (1-c)) : (d - (1-c))/(2*TH)); }

/* ---- hold equation: (r^2 f)' + mu r^2 eta_S = (G/a0) M', faces rf[0..n], enclosed charge Mf[0..n], no flux through the end faces ----
   X[0..n-1] start and answer; P[0..n] = (G/a0) M - r^2 f, the part of the charge that the stiffness takes. Returns steps, or -1 */
static double *W1 = 0; static int NW = 0;
static int solve_hold(int n, const double *rf, const double *Mf, double a0, double mu, double *X, double *P, double tol, int maxit) {
  if (NW < n+2) { NW = n+2; W1 = realloc(W1, 13*NW*sizeof(double)); }
  double *lo = W1, *di = W1+NW, *up = W1+2*NW, *R = W1+3*NW, *V = W1+4*NW, *D = W1+5*NW, *dX = W1+6*NW, *Xn = W1+7*NW, *cp = W1+8*NW, *F = W1+9*NW, *X0 = W1+10*NW, *F0 = W1+11*NW, *U1 = W1+12*NW;
  double g = G/a0, best = 1e300, last = 1e300; int it, okF = 0;
  for (int j = 0; j < n; j++) V[j] = (rf[j+1]*rf[j+1]*rf[j+1] - rf[j]*rf[j]*rf[j])/3;
  for (int i = 1; i < n; i++) D[i] = (V[i-1]+V[i])/(2*rf[i]*rf[i]);
  memcpy(Xn, X, n*sizeof(double)); memcpy(X0, X, n*sizeof(double));
  for (it = 0; it < maxit; it++) {
    double lam = 1, err = 0;
    for (int half = 0; ; half++) {
      memset(lo, 0, n*sizeof(double)); memset(di, 0, n*sizeof(double)); memset(up, 0, n*sizeof(double)); F[0] = F[n] = 0;
      for (int j = 0; j < n; j++) { R[j] = -g*(Mf[j+1]-Mf[j]); U1[j] = KEY ? u1of(mu*fabs(Xn[j])) : 0; }
      for (int i = 0; i <= n; i++) {                                          /* face i lies between cells i-1 and i */
        int in = i > 0 && i < n; double u = in ? (Xn[i-1]-Xn[i])/D[i] : 0, sg = u < 0 ? -1 : 1, au = fabs(u), f, fu, fS, E, Eu, ES, r2 = rf[i]*rf[i];
        if (in) {
          term(au, mu*(fabs(Xn[i-1])+fabs(Xn[i]))/2, &f, &fu, &fS, &E, &Eu, &ES); F[i] = r2*sg*f; R[i-1] += F[i]; R[i] -= F[i];
          double a = r2*(fu/D[i] + sg*fS*mu/2), b = r2*(-fu/D[i] + sg*fS*mu/2); di[i-1] += a; up[i-1] += b; lo[i] -= a; di[i] -= b; }
        for (int c = i-1; c <= i; c++) if (c >= 0 && c < n) {
          double sx = Xn[c] < 0 ? -1 : 1, w = mu*V[c]/2; term1(au, mu*fabs(Xn[c]), U1[c], &f, &fu, &fS, &E, &Eu, &ES); R[c] += w*sx*E; di[c] += w*ES*mu;
          if (in) { double h = w*sx*Eu*sg/D[i]; if (c == i-1) { di[c] += h; up[c] -= h; } else { lo[c] += h; di[c] -= h; } } } }
      double cum = 0; err = 0;
      for (int j = 0; j < n; j++) { cum += R[j]; double e = fabs(cum)/(g*(fabs(Mf[j+1])+1e2)); if (!(e < 1e200)) e = 1e200; if (e > err) err = e; }
      if (err < last || it == 0 || half == 5) break;                          /* after five halvings without gain the step is taken all the same: the solution may have to jump (the end of a held region) */
      lam *= 0.5; for (int j = 0; j < n; j++) Xn[j] = X[j] - lam*dX[j]; }
    last = err; memcpy(X, Xn, n*sizeof(double)); if (err < best) { best = err; memcpy(X0, X, n*sizeof(double)); memcpy(F0, F, (n+1)*sizeof(double)); okF = 1; }
    if (best < tol) break;
    cp[0] = up[0]/di[0]; dX[0] = R[0]/di[0];
    for (int j = 1; j < n; j++) { double m = di[j]-lo[j]*cp[j-1]; cp[j] = up[j]/m; dX[j] = (R[j]-lo[j]*dX[j-1])/m; }
    for (int j = n-2; j >= 0; j--) dX[j] -= cp[j]*dX[j+1];
    for (int j = 0; j < n; j++) Xn[j] = X[j] - dX[j]; }
  if (okF) { memcpy(X, X0, n*sizeof(double)); memcpy(F, F0, (n+1)*sizeof(double)); }          /* the best state seen */
  if (P) for (int i = 0; i <= n; i++) P[i] = g*Mf[i] - F[i];
  return best < 1e-3 ? it : -1; }

/* ---- the universe and the ordinary matter ---- */
typedef struct { double a0, theta, mu0, mue, zs, zw, npow, muk, H0, OL, Om, rhob0, Mb, ah, XR, xR, share, tg, Tg, rmin, reading, expand, cfl, eps, key, mutf, dtmax, gap, drag, move, maxit; } Par;
static double aof(const Par *p, double t) { return p->expand == 1 ? pow(p->Om/p->OL, 1./3)*pow(sinh(1.5*sqrt(p->OL)*p->H0*t), 2./3) : 1; }
static double muof(const Par *p, double a) {
  double z = 1/a - 1;
  if (p->muk == 0) return p->mu0;
  if (p->muk == 1) return p->mu0*exp(log(p->mue/p->mu0)*0.5*(1+tanh((z-p->zs)/p->zw)));
  return p->mu0*pow(1+z, p->npow); }
/* ordinary matter inside r: mean density, minus the galaxy's share taken evenly from its region, plus that share where it is now (first with the medium, then in the galaxy) */
static double Mbar(const Par *p, double r, double Mc, double t, double a) {
  double hq = r/(r+p->ah), h = hq*hq;
  if (p->expand != 1) return p->Mb*h;                                          /* 0: box at rest; 2: the same with the mean medium's own pull taken out (waves) */
  double x = (t-(p->tg-p->Tg/2))/p->Tg; x = x < 0 ? 0 : x > 1 ? 1 : x;
  double s = x*x*(3-2*x), q = r/(a*p->xR), c = Mc/(p->share*p->XR*p->Mb); q = q*q*q; if (q > 1) q = 1; if (c > 1) c = 1;
  return 4*PI/3*p->rhob0/(a*a*a)*r*r*r + p->Mb*((1-s)*c + s*h - q); }

/* enclosed charge on faces rf: straight lines in r^3 between shells ordered by ix */
static void tomesh(int N, double *const *ix, const double *r, const double *M, int ng, const double *rf, double *Mf) {
  int k = 0;
  for (int i = 0; i <= ng; i++) {
    double x = rf[i]; while (k < N-1 && *ix[k] < x) k++;
    double r1 = *ix[k], M1 = M[ix[k]-r], r0 = k ? *ix[k-1] : 0, M0 = k ? M[ix[k-1]-r] : 0, d = r1*r1*r1-r0*r0*r0, q = d > 0 ? (x*x*x-r0*r0*r0)/d : 1;
    q = q < 0 ? 0 : q > 1 ? 1 : q; Mf[i] = M0 + q*(M1-M0); }
  Mf[0] = 0; }

#define NC 9
/* N shells: r, v, M (enclosed charge), m (own charge). out[no][N][9] = r, v, M, u, u1, pull/a0, S, loss per unit mass, largest inward speed; diag[no+1][8] */
int run(const Par *p, int N, double *r, double *v, double *M, double *m, int ng, double t, const double *tout, int no, double *out, double *diag, double *X, long maxstep) {
  TH = p->theta; EPS = p->eps; KEY = p->key > 0.5; table(); int cross = p->reading == 2;
  double *B = malloc((3*(ng+1) + 12*N)*sizeof(double)), *rf = B, *Mf = B+ng+1, *P = B+2*(ng+1), *acc = B+3*(ng+1), *uu = acc+N, *gg = acc+2*N, *SS = acc+3*N, *los = acc+4*N, *vin = acc+5*N, *rs = acc+6*N, *wt = acc+7*N, *rn = acc+8*N, *ap = acc+9*N, *rp = acc+10*N, *wk = acc+11*N;
  double **ix = malloc(N*sizeof(double *)); int *cnt = malloc(N*sizeof(int));
  for (int i = 0; i < N; i++) { ix[i] = &r[i]; los[i] = 0; vin[i] = 0; wk[i] = v[i]*v[i]/2; }          /* wk: start energy plus the work of all forces along the path actually moved; what v^2/2 falls short of it is lost in collisions */
  double Ed = 0, dt = 0, tc = -1, rc1 = -1, tcore = -1; long step, fail = 0, nit = 0; int io = 0, rc = 0;
  for (step = 0; step < maxstep; step++) {
    double a = aof(p, t), mu = muof(p, a);
    if (cross) {                                                              /* sort (nearly sorted already) and count the charge inside */
      for (int i = 1; i < N; i++) { double *k = ix[i]; int j = i-1; while (j >= 0 && *ix[j] > *k) { if (tc < 0 && *ix[j] > 2) { tc = t; rc1 = *ix[j]; } ix[j+1] = ix[j]; j--; } ix[j+1] = k; }
      double c = 0; for (int k = 0; k < N; k++) { int i = ix[k]-r; M[i] = c + 0.5*m[i]; c += m[i]; } }
    double lr = log(*ix[N-1]/p->rmin)/ng;
    for (int i = 0; i <= ng; i++) rf[i] = p->rmin*exp(i*lr);
    tomesh(N, ix, r, M, ng, rf, Mf);
    if (step == 0) for (int j = 0; j < ng; j++) if (!(X[j] > 0)) X[j] = 3*(G/p->a0)*(Mf[ng]-Mf[ng-1])/(pow(rf[ng], 3)-pow(rf[ng-1], 3))/(mu*mu);
    int s = solve_hold(ng, rf, Mf, p->a0, mu, X, P, 1e-5, step ? (int)p->maxit : 80); if (s < 0) fail++; else nit += s;
    double w2 = 0, dtn = p->dtmax; if (p->expand == 1 && 0.02*t < dtn) dtn = 0.02*t;
    for (int k = 0; k < N; k++) {                                             /* pulls at the shells */
      int i = ix[k]-r; double ri = r[i], x = log(ri/p->rmin)/lr; int j = (int)x; j = j < 0 ? 0 : j > ng-1 ? ng-1 : j;
      double w = x-j, r3 = rf[j+1]*rf[j+1]*rf[j+1], pp; w = w < 0 ? 0 : w > 1 ? 1 : w; pp = j ? (1-w)*P[j]/(rf[j]*rf[j]*rf[j]) + w*P[j+1]/r3 : P[1]/r3;
      double xc = x-0.5; int jc = (int)floor(xc); jc = jc < 0 ? 0 : jc > ng-2 ? ng-2 : jc; double wc = xc-jc; wc = wc < 0 ? 0 : wc > 1 ? 1 : wc;
      SS[i] = mu*fabs((1-wc)*X[jc] + wc*X[jc+1]);
      double u = finv((G/p->a0)*M[i]/(ri*ri) - pp*ri, SS[i]), au = fabs(u); uu[i] = u; gg[i] = G*(Mbar(p, ri, M[i], t, a)+M[i])/(ri*ri)/p->a0;
      acc[i] = p->a0*(p->mutf*u - gg[i]) + (p->expand == 1 ? p->OL*p->H0*p->H0*ri : p->expand == 2 ? 4*PI/3*G*p->share*p->rhob0*ri : 0);
      if (k < N-1 && (ri > p->rmin*1.02 || acc[i] > 0)) { double o2 = 2*p->a0*(au*(1+au) + gg[i])/ri; if (o2 > w2) w2 = o2; double z = p->move*ri/((fabs(v[i])+1)*(1+(au < 50 ? au : 50))); if (z < dtn) dtn = z; } }                  /* f goes as 1/r^2 and u = f/(1-f): a step may not change f by more than about 2 move (1-f) */
    if (step) for (int i = 0; i < N-1; i++) { v[i] += acc[i]*dt/2; wk[i] += 0.5*(ap[i]+acc[i])*(r[i]-rp[i]); if (p->drag > 0) v[i] /= 1+p->drag*dt; if (-v[i] > vin[i]) vin[i] = -v[i]; if (r[i] <= p->rmin*1.02 && v[i] < 0 && !cross) v[i] = 0; los[i] = wk[i]-v[i]*v[i]/2; }
    while (io < no && t >= tout[io]-1e-12) {
      double Ek = 0, Eg = 0, Ec = 0; Ed = 0; for (int i = 0; i < N-1; i++) Ed += m[i]*los[i];
      memset(diag + (long)io*8, 0, 8*sizeof(double));
      for (int k = 0; k < N; k++) { int i = ix[k]-r; double *o = out + ((long)io*N+k)*NC; o[0] = r[i]; o[1] = v[i]; o[2] = M[i]; o[3] = uu[i]; o[4] = KEY ? u1of(SS[i]) : 0; o[5] = gg[i]; o[6] = SS[i]; o[7] = los[i]; o[8] = vin[i];
        Ek += 0.5*m[i]*v[i]*v[i]; Eg -= m[i]*G*(p->Mb/(r[i]+p->ah)); }
      for (int j = 0; j < ng; j++) {
        double V = (pow(rf[j+1], 3)-pow(rf[j], 3))/3, dM = Mf[j+1]-Mf[j], F = 0; Eg -= G*0.5*(Mf[j]+Mf[j+1])*dM/(0.5*(rf[j]+rf[j+1]));
        for (int i = j; i <= j+1; i++) { double u = (i == 0 || i == ng) ? 0 : fabs(X[i-1]-X[i])*6*rf[i]*rf[i]/(pow(rf[i+1], 3)-pow(rf[i-1], 3)); F += 0.5*(u-log1p(u)+etaf(u, mu*fabs(X[j]))+EPS*u*u/2); }
        Ec += -(p->a0*p->a0/G)*V*F + p->a0*X[j]*dM; }
      double *d = diag + (long)io*8; d[0] = t; d[1] = Ek; d[2] = Eg; d[3] = Ec; d[4] = Ed; d[5] = tc; d[6] = rc1; d[7] = step; io++; }
    if (io >= no) break;
    double z = p->cfl/sqrt(w2+1e-30); if (z < dtn) dtn = z; if (step && dtn > 1.3*dt && dt > 1e-9) dtn = 1.3*dt; if (tout[io]-t < dtn) dtn = tout[io]-t+1e-13;
    dt = dtn; if (!(dt > 1e-12)) { rc = 2; break; }
    for (int i = 0; i < N-1; i++) { ap[i] = acc[i]; rp[i] = r[i]; v[i] += acc[i]*dt/2; rs[i] = r[i] + v[i]*dt; }
    double an = aof(p, t+dt); rs[N-1] = r[N-1]*an/a; t += dt;
    if (cross) { for (int i = 0; i < N-1; i++) { r[i] = rs[i]; if (r[i] < p->rmin) { r[i] = 2*p->rmin-r[i]; v[i] = fabs(v[i]); } } r[N-1] = rs[N-1]; }
    else {                                                                    /* closest ordered positions in the charge-weighted sense: shells that would cross share their momentum */
      int nb = 0;                                           /* smallest distance between neighbours: gap times the wall radius */
      for (int i = 0; i < N-1; i++) { double y = rs[i]-p->gap*p->rmin*i, w = m[i]; int c = 1; while (nb && rn[nb-1] > y) { nb--; y = (y*w + rn[nb]*wt[nb])/(w+wt[nb]); w += wt[nb]; c += cnt[nb]; } rn[nb] = y; wt[nb] = w; cnt[nb] = c; nb++; }
      int i = 0;
      for (int b = 0; b < nb; b++) for (int c = 0; c < cnt[b]; c++, i++) {
        double y = (rn[b] > p->rmin ? rn[b] : p->rmin) + p->gap*p->rmin*i;
        if (cnt[b] > 1 || y != rs[i]) { double vn = cnt[b] > 1 || rn[b] <= p->rmin ? (y-r[i])/dt : v[i]; if (tc < 0 && cnt[b] > 1 && y > 2) { tc = t; rc1 = y; } if (tcore < 0 && rn[b] <= p->rmin) tcore = t; v[i] = vn; }
        r[i] = y; }
      r[N-1] = rs[N-1]; }
    if (p->expand == 1) v[N-1] = p->H0*sqrt(p->Om/(an*an*an)+p->OL)*r[N-1];
    if (!(r[N/2] < 1e9)) { rc = 3; break; } }
  if (step >= maxstep) rc = 1;
  double *d = diag + (long)no*8; d[0] = io; d[1] = step; d[2] = fail; d[3] = nit; d[4] = t; d[5] = tc; d[6] = rc1; d[7] = tcore; free(B); free(ix); free(cnt); return rc; }

/* Reading H: one clock on the fixed mesh r[0..N-1] (logarithmic, N = ng+1). v_t + (v^2/2)_r = pull (Godunov, second order with minmod slopes), M_t + v M_r = 0.
   A speed jump moves at the mean of the two speeds whatever charge it carries. Same out and diag as run; energies are not kept (columns 1 to 4 zero) */
static double mm(double a, double b) { return a*b <= 0 ? 0 : fabs(a) < fabs(b) ? a : b; }
int run_h(const Par *p, int N, double *r, double *v, double *M, double t, const double *tout, int no, double *out, double *diag, double *X, long maxstep) {
  TH = p->theta; EPS = p->eps; KEY = p->key > 0.5; table(); int ng = N-1, io = 0, rc = 1; double *B = malloc(7*N*sizeof(double)), *P = B, *a = B+N, *uu = B+2*N, *gg = B+3*N, *SS = B+4*N, *vn = B+5*N, *Mn = B+6*N, dt = 0, tc = -1, rc1 = -1; long step, fail = 0, nit = 0;
  for (step = 0; step < maxstep; step++) {
    double A = aof(p, t), mu = muof(p, A), w2 = 0, dtn = 0.02*t < p->dtmax ? 0.02*t : p->dtmax, m0 = M[0]; M[0] = 0;
    if (step == 0) for (int j = 0; j < ng; j++) X[j] = 3*(G/p->a0)*(M[ng]-M[ng-1])/(pow(r[ng], 3)-pow(r[ng-1], 3))/(mu*mu);
    int s = solve_hold(ng, r, M, p->a0, mu, X, P, 1e-5, step ? (int)p->maxit : 80); if (s < 0) fail++; else nit += s;
    M[0] = m0;
    for (int i = 0; i < N; i++) {
      double ri = r[i], pp = i ? P[i] : P[1]*ri*ri*ri/(r[1]*r[1]*r[1]); SS[i] = mu*fabs(i == 0 ? X[0] : i == ng ? X[ng-1] : 0.5*(X[i-1]+X[i]));
      double u = finv(((G/p->a0)*M[i] - (i < ng ? pp : (G/p->a0)*M[i]))/(ri*ri), SS[i]), au = fabs(u); uu[i] = u; gg[i] = G*(Mbar(p, ri, M[i], t, A)+M[i])/(ri*ri)/p->a0; a[i] = p->a0*(p->mutf*u - gg[i]) + p->OL*p->H0*p->H0*ri;
      if (i) { double o2 = 2*p->a0*(au*(1+au)+gg[i])/ri; if (o2 > w2) w2 = o2; double z = 0.4*(ri-r[i-1])/(fabs(v[i])+1); if (z < dtn) dtn = z; } }
    while (io < no && t >= tout[io]-1e-12) { double *d = diag + (long)io*8; memset(d, 0, 8*sizeof(double)); for (int i = 0; i < N; i++) { double *o = out + ((long)io*N+i)*NC; o[0] = r[i]; o[1] = v[i]; o[2] = M[i]; o[3] = uu[i]; o[4] = KEY ? u1of(SS[i]) : 0; o[5] = gg[i]; o[6] = SS[i]; o[7] = o[8] = 0; } d[0] = t; d[5] = tc; d[6] = rc1; d[7] = step; io++; }
    if (io >= no) { rc = 0; break; }
    double z = p->cfl/sqrt(w2+1e-30); if (z < dtn) dtn = z; if (tout[io]-t < dtn) dtn = tout[io]-t+1e-13; dt = dtn; if (!(dt > 1e-12)) { rc = 2; break; }
    double Fl = 0;
    for (int i = 0; i < N-1; i++) {                                           /* flux v^2/2 through the middle between points i and i+1 (Godunov) */
      double d = r[i+1]-r[i], sl = i ? mm((v[i]-v[i-1])/(r[i]-r[i-1]), (v[i+1]-v[i])/d) : 0, sr = i < N-2 ? mm((v[i+1]-v[i])/d, (v[i+2]-v[i+1])/(r[i+2]-r[i+1])) : 0;
      double l = v[i]+sl*(d-v[i]*dt)/2, q = v[i+1]-sr*(d+v[i+1]*dt)/2, F = l > q ? (l+q > 0 ? l*l/2 : q*q/2) : (l > 0 ? l*l/2 : q < 0 ? q*q/2 : 0);
      if (l-q > 1.0 && r[i] > 2 && tc < 0 && l-q > 0.5*fabs(l+q)) { tc = t; rc1 = r[i]; }
      if (i) vn[i] = v[i] + dt*(a[i] - 2*(F-Fl)/(r[i+1]-r[i-1])); Fl = F; }
    vn[0] = v[0]+a[0]*dt; if (vn[0] < 0) vn[0] = 0;
    for (int i = 0; i < N-1; i++) {
      double w = 0.5*(v[i]+vn[i]), g; if (i == 0) g = w > 0 ? M[0]/r[0]*3*(M[0] > 0) : 0;   /* the wall ball r < r[0] is taken as evenly filled */
      else if (w > 0) { double d = r[i]-r[i-1]; g = (M[i]-M[i-1])/d; if (i > 1) { double g0 = (M[i-1]-M[i-2])/(r[i-1]-r[i-2]), g1 = (M[i+1]-M[i])/(r[i+1]-r[i]); g += mm(g-g0, g1-g)*(d-w*dt)/2/d; } }
      else { double d = r[i+1]-r[i]; g = (M[i+1]-M[i])/d; if (i < N-2) { double g0 = (M[i]-M[i-1])/(r[i]-r[i-1]), g1 = (M[i+2]-M[i+1])/(r[i+2]-r[i+1]); g -= mm(g-g0, g1-g)*(d+w*dt)/2/d; } }
      Mn[i] = M[i] - dt*w*g; }
    t += dt; double an = aof(p, t), f = M[N-1]*(A*A*A)/(an*an*an); for (int i = 0; i < N-1; i++) { v[i] = vn[i]; M[i] = Mn[i] < 0 ? 0 : Mn[i]; if (i && M[i] < M[i-1]) M[i] = M[i-1]; }
    v[N-1] = p->H0*sqrt(p->Om/(an*an*an)+p->OL)*r[N-1]; M[N-1] = f; if (M[N-2] > f) M[N-2] = f;
    if (!(fabs(v[N/2]) < 1e7)) { rc = 3; break; } }
  double *d = diag + (long)no*8; d[0] = io; d[1] = step; d[2] = fail; d[3] = nit; d[4] = t; d[5] = tc; d[6] = rc1; d[7] = 0; free(B); return rc; }

/* ---- for the checks ---- */
double c_finv(double f, double S, double th) { TH = th; KEY = 1; table(); return finv(f, S); }
double c_u1(double S, double th) { TH = th; table(); return u1of(S); }
double c_eta(double u, double S, double th) { TH = th; KEY = 1; table(); return etaf(u, S); }
void c_term(double u, double S, double th, double *o) { double e = EPS; TH = th; KEY = 1; EPS = 0; table(); term(u, S, o, o+1, o+2, o+3, o+4, o+5); EPS = e; }
int c_hold(int n, const double *rf, const double *Mf, double a0, double mu, double th, int key, double eps, double *X, double *P) { TH = th; KEY = key; EPS = eps; table(); return solve_hold(n, rf, Mf, a0, mu, X, P, 1e-9, 80); }
