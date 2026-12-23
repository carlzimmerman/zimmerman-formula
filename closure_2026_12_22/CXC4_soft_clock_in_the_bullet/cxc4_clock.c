/* CXC4: the hold equation of the soft clock on the grid: div(nu grad psi) - mu^2 w psi = -4 pi G N, psi = -Xi, nought at the walls.
   nu and w from u = |grad psi|/a0 and S = mu psi/a0 in closed form (FROZEN_CRITERIA.md, section 1); red-black relaxation. information only; adopts nothing
   cc -O3 -ffast-math -mcpu=native -shared -o cxc4_clock.dylib cxc4_clock.c */
#include <math.h>
#include <stdlib.h>
typedef float F;
#define NT 4096
static F tab[NT+1]; static F lo_ = -9.f, hi_ = 9.f;
/* table: ln S -> u1 with S^2/(2 th) = u1 - ln(1+u1) - (u1/(1+u1))^2/2 */
void table(double th) { int i; for (i = 0; i <= NT; i++) { double S = exp(lo_+(hi_-lo_)*i/NT), q = S*S/(2*th), a = 0, b = 2*q+10; int k; for (k = 0; k < 200; k++) { double m = .5*(a+b), A = m/(1+m), g = m < 1e-3 ? 2./3*m*m*m-1.25*m*m*m*m : m-log1p(m)-.5*A*A; if (g < q) a = m; else b = m; } tab[i] = .5*(a+b); } }
static inline F u1of(F S) { F x = (logf(S)-lo_)*(NT/(hi_-lo_)); int i; if (!(x > 0)) return tab[0]*powf(S*8103.08f, .6667f); if (x >= NT-1) x = NT-1.001f; i = (int)x; x -= i; return tab[i]*(1-x)+tab[i+1]*x; }
void coefs(int nx, int ny, int nz, F dx, const F*p, F mu, F th, F a0, F mix, F*nu, F*w) {
  long P = (long)ny*nz; int i, j, k; F h = .5f/dx/a0, m = mu/a0;
  for (i = 0; i < nx; i++) for (j = 0; j < ny; j++) { long o = i*P+(long)j*nz; const F*c = p+o; for (k = 0; k < nz; k++) {
      F gx = (i < nx-1 ? c[k+P] : 0)-(i ? c[k-P] : 0), gy = (j < ny-1 ? c[k+nz] : 0)-(j ? c[k-nz] : 0), gz = (k < nz-1 ? c[k+1] : 0)-(k ? c[k-1] : 0), u = h*sqrtf(gx*gx+gy*gy+gz*gz)+1e-9f, S = m*fmaxf(c[k], 1e-9f), u1 = u1of(S), uc = u1*u1/(1+u1), A = u/(1+u), s, q;
      if (u < uc) { s = th*A; q = 1; } else if (u < u1) { s = th*(uc-(u-A)); q = (u1-u)/(u1-uc); } else { s = 0; q = 0; }
      nu[o+k] += mix*((A-s)/u-nu[o+k]); w[o+k] += mix*(q-w[o+k]); } } }
/* sweeps of red-black relaxation; returns the residue left, summed, over the summed source */
double relax(int nx, int ny, int nz, F dx, F*p, const F*b, const F*nu, const F*w, F mu, F om, int ns) {
  long P = (long)ny*nz; int i, j, k, c, n; F h = .5f/(dx*dx), m2 = mu*mu; double r = 0, t = 1e-30;
  for (n = 0; n <= ns; n++) for (c = 0; c < 2; c++) for (i = 0; i < nx; i++) for (j = 0; j < ny; j++) { long o = i*P+(long)j*nz;
      for (k = (i+j+c)&1; k < nz; k += 2) { long l = o+k; F q = nu[l], a, d = m2*w[l], s = b[l];
        if (i) { a = h*(q+nu[l-P]); s += a*p[l-P]; } else a = 2*h*q; d += a; if (i < nx-1) { a = h*(q+nu[l+P]); s += a*p[l+P]; } else a = 2*h*q; d += a;
        if (j) { a = h*(q+nu[l-nz]); s += a*p[l-nz]; } else a = 2*h*q; d += a; if (j < ny-1) { a = h*(q+nu[l+nz]); s += a*p[l+nz]; } else a = 2*h*q; d += a;
        if (k) { a = h*(q+nu[l-1]); s += a*p[l-1]; } else a = 2*h*q; d += a; if (k < nz-1) { a = h*(q+nu[l+1]); s += a*p[l+1]; } else a = 2*h*q; d += a;
        if (n == ns) { r += fabsf(s-d*p[l]); t += b[l]; } else p[l] += om*(s/d-p[l]); } }
  return r/t; }
/* pull with walls held at nought: g += -grad p (central differences) */
void minusgrad(int nx, int ny, int nz, const F*p, F dx, const F*g0, F*g) { long N = (long)nx*ny*nz, P = (long)ny*nz; F h = -.5f/dx; int i, j, k; for (i = 0; i < nx; i++) for (j = 0; j < ny; j++) { long o = i*P+(long)j*nz; for (k = 0; k < nz; k++) { long l = o+k; g[l] = g0[l]+h*((i < nx-1 ? p[l+P] : 0)-(i ? p[l-P] : 0)); g[N+l] = g0[N+l]+h*((j < ny-1 ? p[l+nz] : 0)-(j ? p[l-nz] : 0)); g[2*N+l] = g0[2*N+l]+h*((k < nz-1 ? p[l+1] : 0)-(k ? p[l-1] : 0)); } } }
