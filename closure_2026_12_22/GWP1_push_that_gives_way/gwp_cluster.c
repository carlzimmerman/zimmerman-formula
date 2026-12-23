/* GWP1, clusters: TCL2's program (copied) with a push that gives way: E never above Ec (rule A), or times 1/(1+(s/sc)^8) with s the random speed at the place (rule B);
   form 1: loss everywhere, form 2: loss only where the push holds. TCL2: a round cluster that grows under the threshold clock. Cold shells (gravity, turning, push, loss), ordinary shells (gravity only) that join a body of given shape.
   Units kpc, km/s, Msun; time in kpc/(km/s) = 0.977792 Gyr. FROZEN_CRITERIA.md section 1 and 2.
   Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. */
#include <stdlib.h>
#include <math.h>
#include <string.h>
static const double G = 4.301969083190199e-06;
typedef struct { double a0, D0, eta, tau, H0, Om, OL, rhoc0, j, Mt, Hobs, t0, t1, rmin, c1, c2, still, Mbfix, push, Ec, sc, form; } Par;
static double aoft(const Par *p, double t) { return p->still ? 1.0 : pow(p->Om / p->OL, 1. / 3) * pow(sinh(1.5 * sqrt(p->OL) * p->H0 * t), 2. / 3); }
static double Hoft(const Par *p, double a) { return p->H0 * sqrt(p->Om / (a * a * a) + p->OL); }
static double Epush(const Par *p, double D, double D0) {
    if (D <= D0) return 0.0;
    double b = 1 + p->eta - D, E = (-b + sqrt(b * b + 4 * p->eta * D)) / (2 * p->eta);
    if (E / (1 + E) < D0) E = (D - D0) / p->eta;
    return E;
}
/* body: table of ln r, ln m (m = 1 at 2000 kpc), n points */
static double shape(const double *lr, const double *lm, int n, double x) {
    double l = log(x); int i;
    if (l >= lr[n - 1]) return 1.0;
    if (l <= lr[0]) i = 0; else { int a = 0, b = n - 1; while (b - a > 1) { int c = (a + b) / 2; if (lr[c] <= l) a = c; else b = c; } i = a; }
    return exp(lm[i] + (lm[i + 1] - lm[i]) * (l - lr[i]) / (lr[i + 1] - lr[i]));
}
static inline double shape_up(const double *lr, const double *lm, int n, double x, int *at) { /* as shape(), for radii that grow from call to call */
    double l = log(x); int i = *at;
    if (l >= lr[n - 1]) return 1.0;
    while (i < n - 2 && lr[i + 1] <= l) i++; *at = i;
    return exp(lm[i] + (lm[i + 1] - lm[i]) * (l - lr[i]) / (lr[i + 1] - lr[i]));
}
static inline double p8(double x) { x *= x; x *= x; return x * x; }
static void sorti(const double *r, int *o, int n) { for (int k = 1; k < n; k++) { int q = o[k]; double x = r[q]; int l = k - 1; while (l >= 0 && r[o[l]] > x) { o[l + 1] = o[l]; l--; } o[l + 1] = q; } }
typedef struct { const double *r; } Ctx; static const double *gr; static int cmp(const void *a, const void *b) { double x = gr[*(const int *)a], y = gr[*(const int *)b]; return x < y ? -1 : x > y; }

/* st: 0 before the first turn, 1 falling, 2 has passed its innermost point. out: per snapshot, per radius: cold mass inside, ordinary mass inside. */
long gwp_run(const double *par, int nc, double *r, double *v, double *L, const double *m, int *st, int nb, double *rb, double *vb, const double *mb, int nt, const double *lr, const double *lm,
              int ns, const double *ts, int nr, const double *rad, double *out, double *info, long maxstep) {
    Par P; memcpy(&P, par, sizeof(Par)); const Par *p = &P; int *o = malloc(sizeof(int) * (nc + 1)), *q = malloc(sizeof(int) * (nb + 1)); double *a = calloc(nc, 8), *ab = calloc(nb + 1, 8), *S = malloc(8 * (nc + 1)), *Sv = malloc(8 * (nc + 1)), *V = malloc(8 * nc), *Mi = malloc(8 * nc), *sg = calloc(nc, 8), *W1 = malloc(8 * (nc + 1)), *W2 = malloc(8 * (nc + 1)), *W3 = malloc(8 * (nc + 1)); char *hold = calloc(nc, 1);
    int nf = 0; for (int i = 0; i < nc; i++) o[i] = i; for (int i = 0; i < nb; i++) q[nf++] = i; gr = r; qsort(o, nc, sizeof(int), cmp); gr = rb; qsort(q, nf, sizeof(int), cmp);
    double t = p->t0, Mj = p->Mbfix > 0 ? p->Mbfix : 0, dt = 0, lost = 0; long step = 0; int is = 0; double Emax = 0; int first = 1;
    while (is < ns && step < maxstep) {
        double A, H, Rb;
        if (!first) {
            for (int i = 0; i < nc; i++) { v[i] += .5 * dt * a[i]; r[i] += dt * v[i]; if (r[i] < p->rmin) { r[i] = 2 * p->rmin - r[i]; if (r[i] < p->rmin) r[i] = p->rmin; if (v[i] < 0) v[i] = -v[i]; st[i] = 2; } }
            for (int k = 0; k < nf; k++) { int i = q[k]; vb[i] += .5 * dt * ab[i]; rb[i] += dt * vb[i]; if (rb[i] < p->rmin) { rb[i] = p->rmin; vb[i] = fabs(vb[i]); } }
            t += dt;
        }
        A = aoft(p, t); H = p->still ? 0 : Hoft(p, A); sorti(r, o, nc); sorti(rb, q, nf);
        if (p->Mbfix <= 0) { Rb = 2000 * pow(fmax(Mj, .01 * p->Mt) / p->Mt, 1. / 3) * pow(p->Hobs / H, 2. / 3); int k = 0; while (k < nf && rb[q[k]] < Rb) { Mj += mb[q[k]]; k++; } if (k) { memmove(q, q + k, sizeof(int) * (nf - k)); nf -= k; } Rb = 2000 * pow(fmax(Mj, .01 * p->Mt) / p->Mt, 1. / 3) * pow(p->Hobs / H, 2. / 3); } else Rb = 2000;
        double D0 = p->still ? p->D0 : p->D0 * H / p->H0, mean = p->still ? 0 : 4 * M_PI / 3 * p->rhoc0 / (A * A * A), lam = p->still ? 0 : p->H0 * p->H0 * p->OL, Mc = 0, Mo = 0, dmin = 1e30; int k = 0, u1 = 0, u2 = 0;
        if (p->sc < 1e8) { /* random speed in one direction, from neighbours within 5 per cent */
            S[0] = W1[0] = W2[0] = W3[0] = 0; for (int s = 0; s < nc; s++) { int i = o[s]; S[s + 1] = S[s] + m[i]; W1[s + 1] = W1[s] + m[i] * v[i]; W2[s + 1] = W2[s] + m[i] * v[i] * v[i]; W3[s + 1] = W3[s] + m[i] * L[i] * L[i] / (r[i] * r[i]); }
            int lo = 0, hi = 0; for (int s = 0; s < nc; s++) { double x = r[o[s]]; while (r[o[lo]] < x * .95) lo++; while (hi < nc && r[o[hi]] <= x * 1.05) hi++; double w = S[hi] - S[lo], u = (W1[hi] - W1[lo]) / w, z = (W2[hi] - W2[lo]) / w - u * u + (W3[hi] - W3[lo]) / w; sg[o[s]] = sqrt(z > 0 ? z / 3 : 0); }
        }
        for (int s = 0; s < nc; s++) {
            int i = o[s]; double x = r[i]; while (k < nf && rb[q[k]] <= x) { int jx = q[k]; double y = rb[jx]; ab[jx] = -G * (Mc + Mo + .5 * mb[jx] + Mj * shape_up(lr, lm, nt, y * 2000 / Rb, &u1)) / (y * y) + lam * y; Mo += mb[jx]; k++; }
            double c = Mc + .5 * m[i], M = c + Mo + Mj * shape_up(lr, lm, nt, x * 2000 / Rb, &u2), D = G * (c - mean * x * x * x) / (p->a0 * x * x), E = p->push > 0 ? Epush(p, D, D0) * p->push : 0; if (E > p->Ec) E = p->Ec; if (p->sc < 1e8) E /= 1 + p8(sg[i] / p->sc); hold[i] = p->form < 1.5 || (E > 0 && E < p->Ec * (1 - 1e-9) && sg[i] < p->sc); Mi[i] = M; if (E > Emax && x < 1000) Emax = E;
            a[i] = -G * M / (x * x) + lam * x + L[i] * L[i] / (x * x * x) + p->a0 * E; double d1 = p->c1 * sqrt(x / fabs(a[i])), d2 = p->c2 * x / (fabs(v[i]) + 1e-9); if (d1 < dmin) dmin = d1; if (d2 < dmin) dmin = d2; Mc += m[i];
        }
        while (k < nf) { int jx = q[k]; double y = rb[jx]; ab[jx] = -G * (Mc + Mo + .5 * mb[jx] + Mj * shape_up(lr, lm, nt, y * 2000 / Rb, &u1)) / (y * y) + lam * y; Mo += mb[jx]; k++; }
        if (!first) {
            for (int i = 0; i < nc; i++) { v[i] += .5 * dt * a[i]; if (st[i] == 0 && v[i] <= 0) { st[i] = 1; if (p->j > 0) L[i] = p->j * sqrt(G * Mi[i] * r[i]); } else if (st[i] == 1 && v[i] > 0) st[i] = 2; }
            for (int kk = 0; kk < nf; kk++) vb[q[kk]] += .5 * dt * ab[q[kk]];
            if (p->tau > 0) {
                S[0] = Sv[0] = 0; for (int s = 0; s < nc; s++) { S[s + 1] = S[s] + m[o[s]]; Sv[s + 1] = Sv[s] + m[o[s]] * v[o[s]]; }
                int lo = 0, hi = 0; double f = exp(-dt / p->tau); for (int s = 0; s < nc; s++) { double x = r[o[s]]; while (r[o[lo]] < x * .95) lo++; while (hi < nc && r[o[hi]] <= x * 1.05) hi++; V[s] = (Sv[hi] - Sv[lo]) / (S[hi] - S[lo]); }
                for (int s = 0; s < nc; s++) { int i = o[s]; if (!hold[i]) continue; double w = V[s] + (v[i] - V[s]) * f; lost += .5 * m[i] * (v[i] * v[i] - w * w); v[i] = w; if (st[i] == 2) L[i] *= f; }
            }
        }
        while (is < ns && t >= ts[is] - 1e-12) {
            int s = 0; double c = 0; for (int z = 0; z < nr; z++) { while (s < nc && r[o[s]] <= rad[z]) { c += m[o[s]]; s++; } double y = 0; for (int kk = 0; kk < nf && rb[q[kk]] <= rad[z]; kk++) y += mb[q[kk]]; out[2 * (is * nr + z)] = c; out[2 * (is * nr + z) + 1] = y + Mj * shape(lr, lm, nt, rad[z] * 2000 / Rb); }
            is++;
        }
        dt = dmin; if (dt > 5e-3) dt = 5e-3; if (!p->still && dt > .4 * p->c1 / H) dt = .4 * p->c1 / H; if (dt < 2e-6) dt = 2e-6; if (is < ns && t + dt > ts[is]) dt = ts[is] - t + 1e-13; first = 0; step++;
    }
    info[0] = Mj; info[1] = lost; info[2] = Emax; info[3] = t; info[4] = nf; free(o); free(q); free(a); free(ab); free(S); free(Sv); free(V); free(Mi); free(sg); free(W1); free(W2); free(W3); free(hold); return step;
}
