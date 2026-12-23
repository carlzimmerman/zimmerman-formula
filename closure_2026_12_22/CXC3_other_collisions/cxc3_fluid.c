/* CXC3: the slow loops, for the processor. Same scheme as ../CXC1_clocks_cannot_cross/cxc1_core.py (MUSCL-Hancock, van Leer slopes, HLL), written anew in C.
   cc -O3 -ffast-math -mcpu=native -shared -o cxc3_fluid.dylib cxc3_fluid.c
   U[5][N]: density, three momenta, energy (mode 0, gas) or density x K (mode 1, clock: P = K rho^g). information only; adopts nothing */
#include <math.h>
#include <stdlib.h>
#include <string.h>
typedef float F;
static inline F vl(F a, F b) { F p = a*b; return p > 0 ? 2*p/(a+b) : 0; }
static inline F pw(F r, F g) { return g == 2.f ? r*r : powf(r, g); }
#define NZM 1024
/* states of plane i: q[c], s[a][c] for c = rho,u,v,w,e (e = p or K); each ny*nz */
static void states(int i, int nx, int ny, int nz, const F*W, long N, int mode, F g, F lam, F*B) {
  long P = (long)ny*nz; int c, j, k; F pad[6][NZM];
  for (j = 0; j < ny; j++) { long o = ((long)i*ny+j)*nz, oj = j*nz; const F *w[6], *im[6], *ip[6], *jm[6], *jp[6];
    for (c = 0; c < 6; c++) { const F*z = W+c*N; w[c] = z+o; im[c] = i > 0 ? z+o-P : z+o; ip[c] = i < nx-1 ? z+o+P : z+o; jm[c] = j > 0 ? z+o-nz : z+o; jp[c] = j < ny-1 ? z+o+nz : z+o; memcpy(pad[c]+1, z+o, nz*sizeof(F)); pad[c][0] = z[o]; pad[c][nz+1] = z[o+nz-1]; }
    F *q[5], *s[3][5]; for (c = 0; c < 5; c++) { q[c] = B+c*P+oj; s[0][c] = B+(5+c)*P+oj; s[1][c] = B+(10+c)*P+oj; s[2][c] = B+(15+c)*P+oj; }
    for (k = 0; k < nz; k++) { F a[6], b[6], d[6], v[6];
      for (c = 0; c < 6; c++) { v[c] = w[c][k]; a[c] = vl(v[c]-im[c][k], ip[c][k]-v[c]); b[c] = vl(v[c]-jm[c][k], jp[c][k]-v[c]); d[c] = vl(v[c]-pad[c][k], pad[c][k+2]-v[c]); }
      F div = a[1]+b[2]+d[3], ir = 1/v[0], t0 = -(v[1]*a[0]+v[2]*b[0]+v[3]*d[0])-v[0]*div, t1 = -(v[1]*a[1]+v[2]*b[1]+v[3]*d[1])-a[4]*ir, t2 = -(v[1]*a[2]+v[2]*b[2]+v[3]*d[2])-b[4]*ir, t3 = -(v[1]*a[3]+v[2]*b[3]+v[3]*d[3])-d[4]*ir;
      F t4 = -(v[1]*a[4]+v[2]*b[4]+v[3]*d[4])-g*v[4]*div, t5 = -(v[1]*a[5]+v[2]*b[5]+v[3]*d[5]); int e = mode ? 5 : 4;
      q[0][k] = v[0]+.5f*lam*t0; q[1][k] = v[1]+.5f*lam*t1; q[2][k] = v[2]+.5f*lam*t2; q[3][k] = v[3]+.5f*lam*t3; q[4][k] = v[e]+.5f*lam*(mode ? t5 : t4);
      for (c = 0; c < 4; c++) { s[0][c][k] = a[c]; s[1][c][k] = b[c]; s[2][c][k] = d[c]; } s[0][4][k] = a[e]; s[1][4][k] = b[e]; s[2][4][k] = d[e]; } } }
/* HLL flux through n faces; left state L[c]+hl*SL[c], right state R[c]-hr*SR[c] */
static void flux(int n, F*const*L, F*const*SL, F hl, F*const*R, F*const*SR, F hr, int ax, int mode, F g, F rf, F pf, F*const*Fo) {
  int k; F kf = mode ? 1e-12f : pf; int b = 1+(ax+1)%3, c = 1+(ax+2)%3, a = 1+ax; const F gm = 1/(g-1);
  for (k = 0; k < n; k++) {
    F rl = fmaxf(L[0][k]+hl*SL[0][k], rf), rr = fmaxf(R[0][k]+hr*SR[0][k], rf), ul = L[a][k]+hl*SL[a][k], ur = R[a][k]+hr*SR[a][k], vl_ = L[b][k]+hl*SL[b][k], vr = R[b][k]+hr*SR[b][k], wl = L[c][k]+hl*SL[c][k], wr = R[c][k]+hr*SR[c][k], kl = fmaxf(L[4][k]+hl*SL[4][k], kf), kr = fmaxf(R[4][k]+hr*SR[4][k], kf);
    F pl = mode ? fmaxf(kl*pw(rl, g), pf) : kl, pr = mode ? fmaxf(kr*pw(rr, g), pf) : kr, cl = sqrtf(g*pl/rl), cr = sqrtf(g*pr/rr), sl = fminf(fminf(ul-cl, ur-cr), 0), sr = fmaxf(fmaxf(ul+cl, ur+cr), 0), is = 1/(sr-sl+1e-30f);
    F el = mode ? rl*kl : pl*gm+.5f*rl*(ul*ul+vl_*vl_+wl*wl), er = mode ? rr*kr : pr*gm+.5f*rr*(ur*ur+vr*vr+wr*wr), x = sl*sr;
    Fo[0][k] = (sr*rl*ul-sl*rr*ur+x*(rr-rl))*is; Fo[a][k] = (sr*(rl*ul*ul+pl)-sl*(rr*ur*ur+pr)+x*(rr*ur-rl*ul))*is; Fo[b][k] = (sr*rl*ul*vl_-sl*rr*ur*vr+x*(rr*vr-rl*vl_))*is; Fo[c][k] = (sr*rl*ul*wl-sl*rr*ur*wr+x*(rr*wr-rl*wl))*is;
    Fo[4][k] = (sr*(el+(mode ? 0 : pl))*ul-sl*(er+(mode ? 0 : pr))*ur+x*(er-el))*is; } }
static void rows(F*B, long P, long o, F**q, F*s[3][5]) { int c, a; for (c = 0; c < 5; c++) { q[c] = B+c*P+o; for (a = 0; a < 3; a++) s[a][c] = B+(5+5*a+c)*P+o; } }
void prims(long N, const F*U, int mode, F g, F rf, F pf, F*W) { long i; const F*M = U+N, *Mv = U+2*N, *Mw = U+3*N, *E = U+4*N;
  for (i = 0; i < N; i++) { F r = fmaxf(U[i], rf), ir = 1/r, u = M[i]*ir, v = Mv[i]*ir, w = Mw[i]*ir; W[i] = r; W[N+i] = u; W[2*N+i] = v; W[3*N+i] = w; if (mode) { F k = fmaxf(E[i]*ir, 1e-12f); W[5*N+i] = k; W[4*N+i] = fmaxf(k*pw(r, g), pf); } else { W[4*N+i] = fmaxf((E[i]-.5f*r*(u*u+v*v+w*w))*(g-1), pf); W[5*N+i] = 0; } } }
void step(int nx, int ny, int nz, F*U, int mode, F g, F rf, F pf, F lam, F*W) {
  long N = (long)nx*ny*nz, P = (long)ny*nz; int i, j, c, k; prims(N, U, mode, g, rf, pf, W);
  F *A = malloc(20*P*sizeof(F)), *B = malloc(20*P*sizeof(F)), *D = calloc(5*P, sizeof(F)), *Dn = calloc(5*P, sizeof(F)), *T; F f[5][NZM]; F*fp[5]; for (c = 0; c < 5; c++) fp[c] = f[c];
  states(0, nx, ny, nz, W, N, mode, g, lam, A);
  { F *q[5], *s[3][5]; for (j = 0; j < ny; j++) { rows(A, P, (long)j*nz, q, s); flux(nz, q, s[0], .5f, q, s[0], -.5f, 0, mode, g, rf, pf, fp); for (c = 0; c < 5; c++) for (k = 0; k < nz; k++) D[c*P+(long)j*nz+k] -= f[c][k]; } }
  for (i = 0; i < nx; i++) { F *q[5], *s[3][5], *q2[5], *s2[3][5]; int last = i == nx-1; if (!last) states(i+1, nx, ny, nz, W, N, mode, g, lam, B); memset(Dn, 0, 5*P*sizeof(F));
    for (j = 0; j < ny; j++) { long o = (long)j*nz; rows(A, P, o, q, s); rows(last ? A : B, P, o, q2, s2);
      flux(nz, q, s[0], .5f, q2, s2[0], -.5f, 0, mode, g, rf, pf, fp); for (c = 0; c < 5; c++) { F*d = D+c*P+o, *e = Dn+c*P+o; for (k = 0; k < nz; k++) { d[k] += f[c][k]; e[k] -= f[c][k]; } }
      if (j == 0) { flux(nz, q, s[1], .5f, q, s[1], -.5f, 1, mode, g, rf, pf, fp); for (c = 0; c < 5; c++) { F*d = D+c*P+o; for (k = 0; k < nz; k++) d[k] -= f[c][k]; } }
      rows(A, P, j < ny-1 ? o+nz : o, q2, s2); flux(nz, q, s[1], .5f, q2, s2[1], -.5f, 1, mode, g, rf, pf, fp); for (c = 0; c < 5; c++) { F*d = D+c*P+o; for (k = 0; k < nz; k++) d[k] += f[c][k]; if (j < ny-1) { d += nz; for (k = 0; k < nz; k++) d[k] -= f[c][k]; } }
      F *qp[5], *sp[5]; for (c = 0; c < 5; c++) { qp[c] = q[c]+1; sp[c] = s[2][c]+1; }
      flux(nz-1, q, s[2], .5f, qp, sp, -.5f, 2, mode, g, rf, pf, fp); for (c = 0; c < 5; c++) { F*d = D+c*P+o; for (k = 0; k < nz-1; k++) d[k] += f[c][k]; for (k = 0; k < nz-1; k++) d[k+1] -= f[c][k]; }
      flux(1, q, s[2], .5f, q, s[2], -.5f, 2, mode, g, rf, pf, fp); for (c = 0; c < 5; c++) D[c*P+o] -= f[c][0];
      for (c = 0; c < 5; c++) { qp[c] = q[c]+nz-1; sp[c] = s[2][c]+nz-1; } flux(1, qp, sp, .5f, qp, sp, -.5f, 2, mode, g, rf, pf, fp); for (c = 0; c < 5; c++) D[c*P+o+nz-1] += f[c][0]; }
    { F*u = U+(long)i*P; const F*e5 = A+4*P; long l; for (l = 0; l < P; l++) { F r = u[l]-lam*D[l];
        if (!(r > 10*rf)) { F r1 = r > rf ? r : rf; u[l] = r1; u[N+l] = u[2*N+l] = u[3*N+l] = 0; u[4*N+l] = mode ? r1*fmaxf(e5[l], 1e-12f) : pf/(g-1); }
        else { F a = u[N+l]-lam*D[P+l], b = u[2*N+l]-lam*D[2*P+l], h = u[3*N+l]-lam*D[3*P+l], e = u[4*N+l]-lam*D[4*P+l]; u[l] = r; u[N+l] = a; u[2*N+l] = b; u[3*N+l] = h; u[4*N+l] = mode ? fmaxf(e, r*1e-12f) : fmaxf(e, .5f*(a*a+b*b+h*h)/r+pf/(g-1)); } } }
    T = A; A = B; B = T; T = D; D = Dn; Dn = T; }
  free(A); free(B); free(D); free(Dn); }
F speed(long N, const F*U, int mode, F g, F rf, F pf) { long i; F m = 0; for (i = 0; i < N; i++) { F r = fmaxf(U[i], rf), ir = 1/r, u = U[N+i]*ir, v = U[2*N+i]*ir, w = U[3*N+i]*ir, p = mode ? U[4*N+i]*ir*pw(r, g) : fmaxf((U[4*N+i]-.5f*r*(u*u+v*v+w*w))*(g-1), pf), x = fabsf(u)+fabsf(v)+fabsf(w)+3*sqrtf(g*p*ir); m = fmaxf(m, r > 10*rf ? x : 0); } return m; }
void kick(long N, F*U, const F*g, int mode, F rf, F dt) { long i; for (i = 0; i < N; i++) { F r = U[i], l = r > 10*rf ? r*dt : 0, a = l*g[i], b = l*g[N+i], c = l*g[2*N+i]; if (!mode) U[4*N+i] += ((U[N+i]+.5f*a)*g[i]+(U[2*N+i]+.5f*b)*g[N+i]+(U[3*N+i]+.5f*c)*g[2*N+i])*(r > 10*rf ? dt : 0); U[N+i] += a; U[2*N+i] += b; U[3*N+i] += c; } }
void grad(int nx, int ny, int nz, const F*p, F dx, F*g) { long N = (long)nx*ny*nz, P = (long)ny*nz; F h = -.5f/dx; int i, j, k; for (i = 0; i < nx; i++) for (j = 0; j < ny; j++) { long o = i*P+(long)j*nz; const F*c = p+o, *ip = i < nx-1 ? c+P : c, *im = i ? c-P : c, *jp = j < ny-1 ? c+nz : c, *jm = j ? c-nz : c; for (k = 0; k < nz; k++) { g[o+k] = h*(ip[k]-im[k]); g[N+o+k] = h*(jp[k]-jm[k]); } for (k = 0; k < nz; k++) g[2*N+o+k] = h*(c[k < nz-1 ? k+1 : k]-c[k ? k-1 : k]); } }
/* points: x[n][3]; deposit m[i] on rho; read g at them */
static inline void cell(const double*x, int nx, int ny, int nz, double dx, int*i, double*f) { int a, n[3] = {nx, ny, nz}; for (a = 0; a < 3; a++) { double u = x[a]/dx+.5*n[a]-.5; u = u < 0 ? 0 : u > n[a]-1.001 ? n[a]-1.001 : u; i[a] = (int)u; f[a] = u-i[a]; } }
void deposit(long n, const double*x, const double*m, int nx, int ny, int nz, double dx, F*rho) { long l; double iv = 1/(dx*dx*dx); for (l = 0; l < n; l++) { int i[3], a, b, c; double f[3]; cell(x+3*l, nx, ny, nz, dx, i, f); for (a = 0; a < 2; a++) for (b = 0; b < 2; b++) for (c = 0; c < 2; c++) rho[((long)(i[0]+a)*ny+i[1]+b)*nz+i[2]+c] += m[l]*iv*(a ? f[0] : 1-f[0])*(b ? f[1] : 1-f[1])*(c ? f[2] : 1-f[2]); } }
void readg(long n, const double*x, int nx, int ny, int nz, double dx, const F*g, double*o) { long l, N = (long)nx*ny*nz; for (l = 0; l < n; l++) { int i[3], a, b, c; double f[3], s[3] = {0, 0, 0}; cell(x+3*l, nx, ny, nz, dx, i, f); for (a = 0; a < 2; a++) for (b = 0; b < 2; b++) for (c = 0; c < 2; c++) { long j = ((long)(i[0]+a)*ny+i[1]+b)*nz+i[2]+c; double w = (a ? f[0] : 1-f[0])*(b ? f[1] : 1-f[1])*(c ? f[2] : 1-f[2]); s[0] += w*g[j]; s[1] += w*g[N+j]; s[2] += w*g[2*N+j]; } o[3*l] = s[0]; o[3*l+1] = s[1]; o[3*l+2] = s[2]; } }
/* peaks of a map with their height above the highest pass to higher ground. out: i, j, height, standing out */
static const double*mp_; static int cmp(const void*a, const void*b) { double x = mp_[*(const int*)a], y = mp_[*(const int*)b]; return x < y ? 1 : x > y ? -1 : 0; }
static int root(int*p, int i) { while (p[i] != i) { p[i] = p[p[i]]; i = p[i]; } return i; }
int peaks(const double*m, int nx, int ny, double*out, int mx) { int n = nx*ny, l, a, b, np = 0, *id = malloc(n*sizeof(int)), *p = malloc(n*sizeof(int)), *top = malloc(n*sizeof(int)); for (l = 0; l < n; l++) { id[l] = l; p[l] = -1; } mp_ = m; qsort(id, n, sizeof(int), cmp);
  for (l = 0; l < n; l++) { int q = id[l], i = q/ny, j = q%ny; p[q] = q; top[q] = q; for (a = -1; a < 2; a++) for (b = -1; b < 2; b++) if (a || b) { int u = i+a, v = j+b, w, r, s; if (u < 0 || v < 0 || u >= nx || v >= ny || p[w = u*ny+v] < 0) continue; r = root(p, q); s = root(p, w); if (r == s) continue; if (m[top[r]] > m[top[s]]) { int t = r; r = s; s = t; }  /* r has the lower top: it ends here */
        if (top[r] != q && np < mx) { out[4*np] = top[r]/ny; out[4*np+1] = top[r]%ny; out[4*np+2] = m[top[r]]; out[4*np+3] = m[top[r]]-m[q]; np++; } p[r] = s; } }
  if (np < mx) { int t = top[root(p, id[0])]; out[4*np] = t/ny; out[4*np+1] = t%ny; out[4*np+2] = m[t]; out[4*np+3] = m[t]; np++; } free(id); free(p); free(top); return np; }
