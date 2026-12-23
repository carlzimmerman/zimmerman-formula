/* KTP1 blind second program: many-body mover for galaxies with fixed halos in a periodic box.
   Variables: x comoving kpc, u = a^2 dx/dt (kpc/Gyr), time t in Gyr. du/dt = a g, dx/dt = u/a^2, g = physical pull (kpc/Gyr^2).
   Splitting: pull(all pairs) = near(pairs weighted by a smooth switch, small steps) + rest (total minus near, big steps).
   Every kick depends on places and time only, every sequence is a palindrome: the map is its own inverse under t -> -t.
   Law: a_i = A_i - q_i B_i, A = sum G M_j(<d)/(d^2+e^2), B = the same with h(d) Q_j, q_i from m_i = min(m6_i, sqrt(a0/|sum G Q_j/d^2|)). */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#define CH 256
#define N9 1.4025850929940455   /* ln 10 - 0.9 */
typedef struct { double L, reach, G, eps, mu, a0, held, sign, Om, OL, H0, grow, r1, r2, skin, merge; } Par;
typedef struct { int n; const Par *p; const double *M, *Rv, *b, *m6; double *Ms, *bs; double *A, *B, *g; } Sys;
static double sfac(const Par *p, double t) { return p->Om > 0 ? pow(p->Om / p->OL, 1. / 3) * pow(sinh(1.5 * sqrt(p->OL) * p->H0 * t), 2. / 3) : exp(sqrt(p->OL) * p->H0 * t); }
double scale_factor(const Par *p, double t) { return sfac(p, t); }
static double hub(const Par *p, double a) { return p->H0 * sqrt(p->Om / (a * a * a) + p->OL); }
static double drift(const Par *p, double t, double h) { const double c = sqrt(.6); double s = 0, w[3] = {5. / 18, 8. / 18, 5. / 18}, q[3] = {-c, 0, c}; for (int k = 0; k < 3; k++) { double a = sfac(p, t + .5 * h * (1 + q[k])); s += w[k] / (a * a); } return s * h; }

/* sums over a pair list (A, B carry the extra factor a of du/dt = a g; g is the plain physical pull). near = 1: weight by the switch. Returns through s->A, s->B, s->g (x,y,z per galaxy) */
static void sums(Sys *s, const double *x, double t, const int *I, const int *J, long np, int on, int near) {
    const Par *p = s->p; const int n = s->n; const double a = sfac(p, t), L = p->L, iL = 1 / L, gr = p->grow != 0 ? exp(-p->grow * (1 / a - 1 / .842842)) : 1., G = p->G, e2 = p->eps * p->eps, mu = p->mu * 1e-3, rc2 = p->reach * p->reach, r1 = p->r1, ir = 1 / (p->r2 - p->r1);
    double *A = s->A, *B = s->B, *g = s->g; const double *Ms = s->Ms, *bs = s->bs, *Rv = s->Rv;
    memset(A, 0, 3 * n * sizeof(double)); if (on) { memset(B, 0, 3 * n * sizeof(double)); memset(g, 0, 3 * n * sizeof(double)); }
    for (long k0 = 0; k0 < np; k0 += CH) {
        int m = np - k0 < CH ? (int)(np - k0) : CH; const int *Ic = I + k0, *Jc = J + k0;
        double dx[CH], dy[CH], dz[CH], Mi[CH], Mj[CH], ri[CH], rj[CH], bi[CH], bj[CH], cAi[CH], cAj[CH], cBi[CH], cBj[CH], cgi[CH], cgj[CH];
        for (int k = 0; k < m; k++) { int i = Ic[k], j = Jc[k]; dx[k] = x[3 * j] - x[3 * i]; dy[k] = x[3 * j + 1] - x[3 * i + 1]; dz[k] = x[3 * j + 2] - x[3 * i + 2]; Mi[k] = Ms[i]; Mj[k] = Ms[j]; ri[k] = Rv[i]; rj[k] = Rv[j]; bi[k] = bs[i]; bj[k] = bs[j]; }
#pragma clang loop vectorize(enable)
        for (int k = 0; k < m; k++) {
            dx[k] -= L * rint(dx[k] * iL); dy[k] -= L * rint(dy[k] * iL); dz[k] -= L * rint(dz[k] * iL);
            double c2 = dx[k] * dx[k] + dy[k] * dy[k] + dz[k] * dz[k], c = sqrt(c2), d = a * c + 1e-9, w;
            double y = (c - r1) * ir; y = y < 0 ? 0 : (y > 1 ? 1 : y); w = near ? 1 - y * y * y * (10 - 15 * y + 6 * y * y) : (c2 < rc2 ? 1. : 0.);
            double xi = d / ri[k], xj = d / rj[k]; xi = 9 * (xi > 6 ? 6 : xi); xj = 9 * (xj > 6 ? 6 : xj);
            double mi = gr * Mi[k] * (log(1 + xi) - xi / (1 + xi)) / N9, mj = gr * Mj[k] * (log(1 + xj) - xj / (1 + xj)) / N9;
            mi = mi > bi[k] ? mi : bi[k]; mj = mj > bj[k] ? mj : bj[k];
            double f = w * a * a * G / ((d * d + e2) * d), fu = w * a * G / (d * d * d), qi = mi - bi[k], qj = mj - bj[k], hh = on ? (1 + mu * d) * exp(-mu * d) : 0.;
            cAi[k] = f * mj; cAj[k] = f * mi; cBi[k] = f * hh * qj; cBj[k] = f * hh * qi; cgi[k] = fu * qj; cgj[k] = fu * qi;
        }
        for (int k = 0; k < m; k++) { int i = 3 * Ic[k], j = 3 * Jc[k]; double X = dx[k], Y = dy[k], Z = dz[k]; A[i] += cAi[k] * X; A[i + 1] += cAi[k] * Y; A[i + 2] += cAi[k] * Z; A[j] -= cAj[k] * X; A[j + 1] -= cAj[k] * Y; A[j + 2] -= cAj[k] * Z; }
        if (on) for (int k = 0; k < m; k++) { int i = 3 * Ic[k], j = 3 * Jc[k]; double X = dx[k], Y = dy[k], Z = dz[k];
            B[i] += cBi[k] * X; B[i + 1] += cBi[k] * Y; B[i + 2] += cBi[k] * Z; B[j] -= cBj[k] * X; B[j + 1] -= cBj[k] * Y; B[j + 2] -= cBj[k] * Z;
            g[i] += cgi[k] * X; g[i + 1] += cgi[k] * Y; g[i + 2] += cgi[k] * Z; g[j] -= cgj[k] * X; g[j + 1] -= cgj[k] * Y; g[j + 2] -= cgj[k] * Z; }
    }
    if (on) for (int i = 0; i < n; i++) { double gg = sqrt(g[3 * i] * g[3 * i] + g[3 * i + 1] * g[3 * i + 1] + g[3 * i + 2] * g[3 * i + 2]), m = p->held > 0 ? p->held : fmin(s->m6[i], sqrt(p->a0 / fmax(gg, 1e-12))), q = p->sign * m / (1 + m); for (int c = 0; c < 3; c++) A[3 * i + c] -= q * B[3 * i + c]; }
}
/* all pairs i<j closer than rc (comoving) */
static long pairs(int n, double L, const double *x, double rc, int **I, int **J, long *cap) {
    int nc = (int)floor(L / rc); if (nc < 3) nc = 1; double ic = nc / L; int nc3 = nc * nc * nc, *head = malloc(nc3 * sizeof(int)), *nx = malloc(n * sizeof(int)), *cc = malloc(n * sizeof(int)); double *y = malloc(3 * n * sizeof(double)); long np = 0; double r2 = rc * rc;
    memset(head, 255, nc3 * sizeof(int));
    for (int i = n - 1; i >= 0; i--) { int c[3]; for (int k = 0; k < 3; k++) { double w = x[3 * i + k] - L * floor(x[3 * i + k] / L); y[3 * i + k] = w; c[k] = (int)(w * ic); if (c[k] >= nc) c[k] = nc - 1; } int q = (c[0] * nc + c[1]) * nc + c[2]; cc[i] = q; nx[i] = head[q]; head[q] = i; }
    for (int i = 0; i < n; i++) { int q = cc[i], c0 = q / nc / nc, c1 = q / nc % nc, c2 = q % nc;
        for (int u = (nc > 1 ? -1 : 0); u <= (nc > 1); u++) for (int v = (nc > 1 ? -1 : 0); v <= (nc > 1); v++) for (int w = (nc > 1 ? -1 : 0); w <= (nc > 1); w++) {
            int k = (((c0 + u + nc) % nc) * nc + (c1 + v + nc) % nc) * nc + (c2 + w + nc) % nc;
            for (int j = head[k]; j >= 0; j = nx[j]) { if (j <= i) continue; double s = 0; for (int e = 0; e < 3; e++) { double d = y[3 * j + e] - y[3 * i + e]; d -= L * rint(d / L); s += d * d; } if (s < r2) { if (np == *cap) { *cap = *cap ? *cap * 3 / 2 : 4000000; *I = realloc(*I, *cap * sizeof(int)); *J = realloc(*J, *cap * sizeof(int)); } (*I)[np] = i; (*J)[np++] = j; } } } }
    free(head); free(nx); free(cc); free(y); return np;
}
/* R4: lighter galaxy within a tenth of a heavier one's halo radius and slower than its escape speed: out */
static double phi(double M, double Rv, double d) { double y = 9 * d / Rv; if (y >= 54) return -M * (log(55.) - 54. / 55) / N9 / d; return -M * 9 / Rv / N9 * (log(1 + y) / y - log(55.) / 54 + (log(55.) - 54. / 55) / 54); }
static int mergers(Sys *s, const double *x, const double *u, double t, const int *I, const int *J, long np, int *dead) {
    const Par *p = s->p; double a = sfac(p, t), H = hub(p, a); int nm = 0;
    for (long k = 0; k < np; k++) { int i = I[k], j = J[k]; if (s->Ms[i] < s->Ms[j]) { int w = i; i = j; j = w; } if (dead[i] || dead[j]) continue; double c2 = 0, v2 = 0; for (int e = 0; e < 3; e++) { double d = x[3 * j + e] - x[3 * i + e]; d -= p->L * rint(d / p->L); double v = (u[3 * j + e] - u[3 * i + e]) / a + H * a * d; c2 += d * d; v2 += v * v; } double d = a * sqrt(c2); if (d < .1 * s->Rv[i] && v2 < -2 * p->G * phi(s->Ms[i], s->Rv[i], d + 1e-6)) { dead[j] = 1; s->Ms[j] = s->bs[j] = 0; nm++; } }
    return nm;
}
/* t0 -> t0 + T in no big steps of ni inner steps; scheme 1 = PEFRL (4 kicks), 0 = drift-kick-drift. ton: slow fall acts from t0 + ton on; mu < 0: never */
int move(int n, double *x, double *u, const double *M, const double *Rv, const double *b, const double *m6, const Par *p, double t0, double T, int no, int ni, int scheme, double ton, int *dead, double *info) {
    static const double X = .1786178958448091, LA = -.2123418310626054, CHI = -.06626458266981849; double D1[5] = {X, CHI, 1 - 2 * (CHI + X), CHI, X}, K1[4] = {.5 - LA, LA, LA, .5 - LA}, D0[2] = {.5, .5}, K0[1] = {1}; const double *D = scheme ? D1 : D0, *K = scheme ? K1 : K0; int nk = scheme ? 4 : 1;
    Sys s = {n, p, M, Rv, b, m6}; s.Ms = malloc(n * sizeof(double)); s.bs = malloc(n * sizeof(double)); memcpy(s.Ms, M, n * sizeof(double)); memcpy(s.bs, b, n * sizeof(double)); s.A = malloc(3 * n * sizeof(double)); s.B = malloc(3 * n * sizeof(double)); s.g = malloc(3 * n * sizeof(double));
    double *R = malloc(3 * n * sizeof(double)), *x0 = malloc(3 * n * sizeof(double)); int *I = 0, *J = 0, *In = 0, *Jn = 0; long cap = 0, np = 0, capn = 0, nn = 0, nb = 0, nmer = 0; double H = T / no, h = H / ni; int split = p->r2 > 0;
    for (int k = 0; k <= no; k++) {
        double t = t0 + k * H; int onL = p->mu >= 0 && (k - 1 + .5) * fabs(H) > ton, onR = p->mu >= 0 && (k + .5) * fabs(H) > ton;
        double md = 1e99, vm = 0; if (k) { md = 0; for (int i = 0; i < n; i++) { double q = 0; for (int c = 0; c < 3; c++) q += (x[3 * i + c] - x0[3 * i + c]) * (x[3 * i + c] - x0[3 * i + c]); if (q > md) md = q; } md = sqrt(md); }
        double a = sfac(p, t); for (int i = 0; i < n; i++) { double q = u[3 * i] * u[3 * i] + u[3 * i + 1] * u[3 * i + 1] + u[3 * i + 2] * u[3 * i + 2]; if (q > vm) vm = q; } vm = sqrt(vm) / (a * a);
        double ahead = split ? 0 : 1.3 * vm * fabs(H);
        if (2 * (md + ahead) > p->skin) { np = pairs(n, p->L, x, p->reach + p->skin, &I, &J, &cap); memcpy(x0, x, 3 * n * sizeof(double)); nb++; }
        if (split) {                                              /* near list for the coming big step (and for this place) */
            double rn = p->r2 + 2.6 * vm * fabs(H) * 1.2 + 20; rn = rn * rn; nn = 0;
            for (long q = 0; q < np; q++) { double c2 = 0; for (int c = 0; c < 3; c++) { double d = x[3 * J[q] + c] - x[3 * I[q] + c]; d -= p->L * rint(d / p->L); c2 += d * d; } if (c2 < rn) { if (nn == capn) { capn = capn ? capn * 3 / 2 : 1000000; In = realloc(In, capn * sizeof(int)); Jn = realloc(Jn, capn * sizeof(int)); } In[nn] = I[q]; Jn[nn++] = J[q]; } }
            for (int side = 0; side < 2; side++) { if ((side == 0 && k == 0) || (side == 1 && k == no)) continue; int on = side ? onR : onL; double w = (side == 0 && k < no && onL == onR) ? H : .5 * H;
                if (side == 1 && k > 0 && onL == onR) continue;
                sums(&s, x, t, I, J, np, on, 0); memcpy(R, s.A, 3 * n * sizeof(double)); sums(&s, x, t, In, Jn, nn, on, 1); for (int i = 0; i < 3 * n; i++) u[i] += w * (R[i] - s.A[i]); }
        }
        if (k == no) break;
        for (int q = 0; q < ni; q++) { double tt = t + q * h;
            for (int e = 0; e <= nk; e++) { double f = drift(p, tt, D[e] * h); for (int i = 0; i < 3 * n; i++) x[i] += f * u[i]; tt += D[e] * h; if (e == nk) break;
                if (split) sums(&s, x, tt, In, Jn, nn, onR, 1); else sums(&s, x, tt, I, J, np, onR, 0);
                double w = K[e] * h; for (int i = 0; i < 3 * n; i++) u[i] += w * s.A[i]; }
            if (p->merge > 0) nmer += mergers(&s, x, u, tt, split ? In : I, split ? Jn : J, split ? nn : np, dead); }
    }
    info[0] = np; info[1] = nn; info[2] = nb; info[3] = nmer; free(I); free(J); free(In); free(Jn); free(R); free(x0); free(s.Ms); free(s.bs); free(s.A); free(s.B); free(s.g); return 0;
}
