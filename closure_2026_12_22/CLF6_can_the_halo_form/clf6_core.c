/* CLF6 inner loop: shells of cold dark energy, ordinary gravity between everything, the clock's push on the charge only.
   Units kpc, km/s, Msun, time kpc/(km/s). Field unknown X = Xi/a0 (kpc) at grid points x_k = ln r_k = x0 + k dx.
   Everything derives from one energy: J[X] = sum over faces r_f^2 h_f [Phi(u,S_k) + Phi(u,S_k+1)]/2 - sum X_k G m_k/a0,
   Phi = B(u) + eta(u,S), Phi_u = u/(1+u) - s = F, Phi_S = S W (CLF3's term), so its minimum is the frozen field equation.
   Charge goes on the grid with a quadratic weight in ln r; the same weight reads the forces back (DEPARTURES D8 to D10). */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define NT 40000
#define NG 4096
static double T1[NT+1], TH = -1; static const double LS0 = -46.0, LS1 = 12.0;
static double Th(double u){ return u < 1e-3 ? u*u*u*(2/3.-5*u/4+9*u*u/5) : u - log1p(u) - u*u/(2*(1+u)*(1+u)); }
static double Jb(double v){ return v < 1e-3 ? v*v*v/3 - v*v*v*v/4 : v*v/2 - v + log1p(v); }
static double Bb(double v){ return v < 1e-3 ? v*v/2 - v*v*v/3 : v - log1p(v); }
void set_theta(double th){ if (th == TH) return; TH = th;
  for (int i = 0; i <= NT; i++){ double ls = LS0 + (LS1-LS0)*i/NT, c = 2*ls - log(2*th), a = -40, b = 60; for (int k = 0; k < 70; k++){ double m = .5*(a+b); if (log(Th(exp(m))) < c) a = m; else b = m; } T1[i] = .5*(a+b); } }
static double u1of(double S){ double p = (log(S < 1e-19 ? 1e-19 : S) - LS0)/(LS1-LS0)*NT; int i = (int)p; if (i > NT-1) i = NT-1; p -= i; return exp(T1[i]*(1-p) + T1[i+1]*p); }
double u1_public(double S){ return u1of(S); }
typedef struct { double Fu, Fuu, Fs, Fss, Fus; } D5;
static void base(double u, double uc, double *F, double *Fp){ if (u <= uc){ double q = 1/(1+u); *F = u*q; *Fp = q*q; } else { *F = uc/(1+uc) + (u-uc); *Fp = 1; } }
/* the part of the term that depends on S, at |u|, |S|, with a = u1(S) */
static void part(double u, double S, double a, int mode, D5 *o){
  if (mode == 1){ o->Fu = o->Fuu = o->Fus = 0; o->Fs = S; o->Fss = 1; return; }
  double ux = a*a/(1+a), q = 1/(1+u);
  if (u >= a){ o->Fu = o->Fuu = o->Fs = o->Fss = o->Fus = 0; return; }
  if (u < ux){ o->Fu = -TH*u*q; o->Fuu = -TH*q*q; o->Fs = S; o->Fss = 1; o->Fus = 0; return; }
  double Jpp = a*(a+2)/((1+a)*(1+a)), u1p = S/(TH*Jpp*a/(1+a)), c = 1 + 1/a, W = (a-u)*c;
  o->Fu = -TH*(ux - u*u*q); o->Fuu = TH*u*(u+2)*q*q; o->Fs = S*W; o->Fus = -S*c; o->Fss = W + S*(c - (a-u)/(a*a))*u1p; }
static double Bcap(double u, double uc){ return u <= uc ? Bb(u) : Bb(uc) + uc/(1+uc)*(u-uc) + .5*(u-uc)*(u-uc); }
static double etaf(double u, double S, double a, int mode){ if (mode == 1) return S*S/2; if (u >= a) return 0; double X = a*a/(1+a), Ja = Jb(a);
  double v = u >= X ? u : X, g = X*(a-v) - (Ja - Jb(v)); return TH*(g + (u >= X ? 0 : Bb(X) - Bb(u))); }

/* solve the field; returns Newton steps, or -1 */
int field(int n, double x0, double dx, const double *mk, double mu, int mode, double uc, double a0, double G, double *X, double *uf){
  static double g[NG], d[NG], o[NG], dX[NG], Xn[NG], cp[NG], src[NG], rf[NG];
  double tot = 0; for (int k = 0; k < n; k++){ src[k] = G*mk[k]/a0; tot += src[k]; rf[k] = exp(x0 + (k+.5)*dx); }
  double Rn = exp(x0 + (n-1)*dx), rob = Rn*Rn*(mu + 1/Rn), gd0 = 0, lam = 1; int have = 0;
  memcpy(Xn, X, n*sizeof(double));
  for (int it = 0; it < 6000; it++){
    for (int k = 0; k < n; k++){ g[k] = -src[k]; d[k] = 0; }
    double Sp = mu*fabs(Xn[0]), ap = mode == 2 ? u1of(Sp) : 0;
    for (int k = 0; k < n-1; k++){
      double h = rf[k]*dx, V = rf[k]*rf[k]*h, u = (Xn[k]-Xn[k+1])/h, su = u < 0 ? -1 : 1, au = fabs(u), F, Fp; D5 L, R;
      double Sr = mu*fabs(Xn[k+1]), ar = mode == 2 ? u1of(Sr) : 0, sl = Xn[k] < 0 ? -1 : 1, sr = Xn[k+1] < 0 ? -1 : 1;
      base(au, uc, &F, &Fp); if (it > 40 && au > 1 && au <= uc){ Fp = sqrt(Fp*F/au); }   /* near the cap the slope jumps from 1/u^2 to 1; a steeper trial slope stops the overshoot, the solution is the same */
      part(au, Sp, ap, mode, &L); part(au, Sr, ar, mode, &R);
      double Pu = su*(F + .5*(L.Fu+R.Fu)), Puu = Fp + .5*(L.Fuu+R.Fuu), pl = su*sl*L.Fus*mu/2, pr = su*sr*R.Fus*mu/2;
      g[k] += V*(Pu/h + .5*mu*sl*L.Fs); g[k+1] += V*(-Pu/h + .5*mu*sr*R.Fs);
      d[k] += V*(Puu/(h*h) + 2*pl/h + .5*mu*mu*L.Fss); d[k+1] += V*(Puu/(h*h) - 2*pr/h + .5*mu*mu*R.Fss);
      o[k] = V*(-Puu/(h*h) - pl/h + pr/h); uf[k] = u; Sp = Sr; ap = ar; }
    g[n-1] += rob*Xn[n-1]; d[n-1] += rob; uf[n-1] = 0;
    double e = 0, gd = 0; for (int k = 0; k < n; k++) if (fabs(g[k]) > e) e = fabs(g[k]);
    if (!(e < 1e300)) e = 1e300;
    if (have){ for (int k = 0; k < n; k++) gd += g[k]*dX[k];
      if (!(gd <= .5*fabs(gd0)) && lam > 1e-7){ lam *= gd > 2*fabs(gd0) ? .25 : .5; for (int k = 0; k < n; k++) Xn[k] = X[k] + lam*dX[k]; continue; } }
    memcpy(X, Xn, n*sizeof(double));
    if (e < 1e-10*tot + 1e-300) return it;
    double b = d[0]; dX[0] = -g[0]/b; for (int k = 1; k < n; k++){ cp[k] = o[k-1]/b; b = d[k] - o[k-1]*cp[k]; if (!(b > 0)) b = 1e-12*d[k] + 1e-300; dX[k] = (-g[k] - o[k-1]*dX[k-1])/b; }
    for (int k = n-2; k >= 0; k--) dX[k] -= cp[k+1]*dX[k+1];
    gd0 = 0; for (int k = 0; k < n; k++) gd0 += g[k]*dX[k];
    lam = 1; have = 1; for (int k = 0; k < n; k++) Xn[k] = X[k] + dX[k]; }
  return -1; }
double field_energy(int n, double x0, double dx, const double *mk, double mu, int mode, double uc, double a0, double G, const double *X){
  if (mode == 0) return 0; double J = 0, sx = 0; for (int k = 0; k < n; k++) sx += mk[k]*X[k];
  double Sp = mu*fabs(X[0]), ap = mode == 2 ? u1of(Sp) : 0;
  for (int k = 0; k < n-1; k++){ double r = exp(x0+(k+.5)*dx), h = r*dx, u = fabs((X[k]-X[k+1])/h), S = mu*fabs(X[k+1]), a = mode == 2 ? u1of(S) : 0; J += r*r*h*(Bcap(u, uc) + .5*(etaf(u, Sp, ap, mode) + etaf(u, S, a, mode))); Sp = S; ap = a; }
  double R = exp(x0+(n-1)*dx); J += .5*R*R*(mu+1/R)*X[n-1]*X[n-1]; return a0*sx - a0*a0/G*J; }

typedef struct { double x0, dx, a0, G, uc, sign, lam, dt0, etat, tau, Re, lt0, dlt; int n, mode, body, ntab, setj, pad; } Par;
static double mbf(int body, double r, double h){ double x = r/h; if (body == 0) return 1; if (body == 1) return x < .01 ? x*x*x/6*(1-.75*x) : 1 - exp(-x)*(1+x+x*x/2); return x < .01 ? x*x/2*(1-2*x/3) : 1 - exp(-x)*(1+x); }
static double tabv(const Par *P, const double *T, double t){ double p = (log(t)-P->lt0)/P->dlt; if (p < 0) p = 0; int i = (int)p; if (i > P->ntab-2) i = P->ntab-2; p -= i; return T[i]*(1-p) + T[i+1]*p; }
#define NS 40000
static double pp[NS];   /* place of every shell on the grid, from the last deposit */
static double pos(const Par *P, double r){ return (log(r)-P->x0)/P->dx; }
void deposit(const Par *P, int N, const double *r, const double *m, double *mk){
  memset(mk, 0, P->n*sizeof(double)); double b = P->x0, c = 1/P->dx; for (int i = 0; i < N; i++) pp[i] = (log(r[i])-b)*c;
  for (int i = 0; i < N; i++){ double p = pp[i]; if (p < 1) p = 1; if (p > P->n-2) p = P->n-2; int k = (int)(p+.5); double q = p-k; mk[k-1] += m[i]*.5*(.5-q)*(.5-q); mk[k] += m[i]*(.75-q*q); mk[k+1] += m[i]*.5*(.5+q)*(.5+q); } }
static int accel(const Par *P, int N, const double *r, const double *m, double t, const double *Tmu, const double *Tmb, const double *Tsz, double *X, double *a, double *gpull, double *uf, double *mk){
  static double pf[NG]; int n = P->n, it = 0; double mu = tabv(P, Tmu, t), Mb = tabv(P, Tmb, t), h = tabv(P, Tsz, t), Q = 0; deposit(P, N, r, m, mk);
  if (P->mode){ it = field(n, P->x0, P->dx, mk, mu, P->mode, P->uc, P->a0, P->G, X, uf); if (it < 0) return -1; } else memset(uf, 0, n*sizeof(double));
  for (int k = 0; k < n-1; k++){ Q += mk[k]; double rf = exp(P->x0+(k+.5)*P->dx); gpull[k] = P->G*(Q + Mb*mbf(P->body, rf, h))/(rf*rf); pf[k] = rf*(P->sign*P->a0*uf[k] - gpull[k]); }
  for (int i = 0; i < N; i++){ double p = pp[i]; if (p < 1 || p > n-2){ a[i] = 0; continue; } int k = (int)(p+.5); double q = p-k; a[i] = ((.5-q)*pf[k-1] + (.5+q)*pf[k])/r[i] + P->lam*r[i]; }
  return it; }
static void turned(int *turn, double *t1st, double *t2nd, int i, double t){ if (turn[i] == 0) t1st[i] = t; if (turn[i] == 1) t2nd[i] = t; turn[i]++; }
/* advance from t0 to t1: half kick, free flight in the plane of motion (exact with turning motion), half kick.
   out: 0 time reached, 1 energy taken by friction, 2 energy put in when turning motion is given, 3 Newton steps, 4 energy of motion at first fall through Re, 5 charge that fell through it */
long advance(const Par *P, int N, double *r, double *v, double *j, const double *m, const double *jf, int *turn, double *t1st, double *t2nd, double t0, double t1, const double *Tmu, const double *Tmb, const double *Tsz, double *X, double *gpull, double *uf, double *out, int *inn){
  static double mk[NG]; double *a = malloc(N*sizeof(double)); double t = t0; long ns = 0, nit = 0;
  if (accel(P, N, r, m, t, Tmu, Tmb, Tsz, X, a, gpull, uf, mk) < 0){ free(a); return -1; }
  while (t < t1*(1-1e-13)){
    double dt = P->etat*t; if (dt > P->dt0) dt = P->dt0; double left = t1-t; if (dt >= left) dt = left; else if (dt > .5*left) dt = .5*left;
    double fr = P->tau > 0 ? exp(-.5*dt/P->tau) : 1;
    for (int i = 0; i < N; i++){ double v0 = v[i];
      if (fr < 1 && turn[i] > 0 && r[i] < P->Re){ double w = v[i]*fr; out[1] += .5*m[i]*(v[i]*v[i]-w*w); v[i] = w; }
      double w = v[i] + .5*dt*a[i], y = r[i] + w*dt, L = j[i];
      if (L > 0){ double b = L/r[i], tt = b*dt, rn = sqrt(y*y + tt*tt); v[i] = (y*w + b*tt)/rn; r[i] = rn; } else { if (y < 0){ y = -y; w = -w; v0 = 0; } r[i] = y > 1e-12 ? y : 1e-12; v[i] = w; }
      if (v0 > 0 && v[i] <= 0) turned(turn, t1st, t2nd, i, t+dt);
      if (!inn[i] && turn[i] > 0 && r[i] < P->Re){ inn[i] = 1; out[4] += .5*m[i]*(v[i]*v[i] + j[i]*j[i]/(r[i]*r[i])); out[5] += m[i]; } }
    t += dt; int it = accel(P, N, r, m, t, Tmu, Tmb, Tsz, X, a, gpull, uf, mk); if (it < 0){ free(a); out[0] = t; return -1; } nit += it; ns++;
    for (int i = 0; i < N; i++){ double v0 = v[i]; v[i] += .5*dt*a[i];
      if (v0 > 0 && v[i] <= 0) turned(turn, t1st, t2nd, i, t);
      if (fr < 1 && turn[i] > 0 && r[i] < P->Re){ double w = v[i]*fr; out[1] += .5*m[i]*(v[i]*v[i]-w*w); v[i] = w; }
      if (P->setj && turn[i] >= 1 && j[i] == 0 && jf[i] > 0){ int k = (int)pos(P, r[i]); if (k > P->n-2) k = P->n-2; if (k < 0) k = 0; double rf = exp(P->x0+(k+.5)*P->dx), M = gpull[k]*rf*rf/P->G; j[i] = jf[i]*sqrt(P->G*M*r[i]); out[2] += .5*m[i]*j[i]*j[i]/(r[i]*r[i]); } } }
  out[0] = t; out[3] = nit; free(a); return ns; }
/* energies: motion, gravity of the charge on itself, gravity of ordinary matter, clock */
void energies(const Par *P, int N, const double *r, const double *v, const double *j, const double *m, double t, const double *Tmu, const double *Tmb, const double *Tsz, const double *X, double *E){
  static double mk[NG]; int n = P->n; double mu = tabv(P, Tmu, t), Mb = tabv(P, Tmb, t), h = tabv(P, Tsz, t); deposit(P, N, r, m, mk); double Qt = 0, K = 0; for (int k = 0; k < n; k++) Qt += mk[k];
  for (int i = 0; i < N; i++) K += .5*m[i]*(v[i]*v[i] + j[i]*j[i]/(r[i]*r[i]));
  double R = exp(P->x0+(n-1)*P->dx), ps = -P->G*Qt/R, pb = -P->G*Mb/R, Q = Qt, Es = .5*mk[n-1]*ps, Eb = mk[n-1]*pb;
  for (int k = n-2; k >= 0; k--){ Q -= mk[k+1]; double rf = exp(P->x0+(k+.5)*P->dx), q = P->dx/rf; ps -= P->G*Q*q; pb -= P->G*Mb*mbf(P->body, rf, h)*q; Es += .5*mk[k]*ps; Eb += mk[k]*pb; }
  E[0] = K; E[1] = Es; E[2] = Eb; E[3] = P->sign*field_energy(n, P->x0, P->dx, mk, mu, P->mode, P->uc, P->a0, P->G, X); }
/* first turnaround of one smooth shell with charge q inside; returns the time, or 1e30 */
double turn_time(const Par *P, double q, double r, double v, double t, double tmax, const double *Tmb, const double *Tsz, double eta){
  while (t < tmax){ double dt = eta*t; for (int s = 0; s < 2; s++){ double a = -P->G*(q + tabv(P, Tmb, t)*mbf(P->body, r, tabv(P, Tsz, t)))/(r*r) + P->lam*r; v += .5*dt*a; if (s == 0){ r += dt*v; t += dt; } } if (v <= 0) return t; } return 1e30; }
