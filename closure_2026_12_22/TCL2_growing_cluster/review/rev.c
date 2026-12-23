/* TCL2 review: own round-shell program. Drift-kick-drift steps, keys sorted by merging; units Mpc, Gyr, 1e12 Msun. Information only. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
typedef struct { double x; int i; } K2;
static int cmp(const void *a, const void *b) { double x = ((K2 *)a)->x, y = ((K2 *)b)->x; return (x > y) - (x < y); }
static void ins(K2 *k, int n) { for (int a = 1; a < n; a++) { K2 q = k[a]; int b = a; while (b && k[b - 1].x > q.x) { k[b] = k[b - 1]; b--; } k[b] = q; } }
/* p: 0 G 1 a0 2 D0 3 power of H 4 power of 1+z 5 time the push starts 6 eta 7 tau 8 H0 9 Om 10 mean cold now 11 j 12 Mt 13 Hobs 14 t0 15 t1 16 rmin 17 acc 18 time the loss starts 19 span */
int rev(const double *p, int n, double *r, double *v, const double *m, int no, double *ro, double *vo, const double *mo, int nt, const double *tr, const double *tm, int ns, int nr, const double *R, double *out, double *st) {
    double G = p[0], a0 = p[1], OL = 1 - p[9], H0 = p[8], t = p[14], T1 = p[15], Mb = 0, rmin = p[16], w = sqrt(OL); int cnt = 0, is = 0; long step = 0;
    K2 *k = malloc(n * sizeof(K2)), *q = malloc((no + 1) * sizeof(K2)); double *L = calloc(n, 8), *a = calloc(n, 8), *ao = calloc(no + 1, 8), *ps = malloc(8 * (n + 1)), *pv = malloc(8 * (n + 1)), *Mi = calloc(n, 8); char *s = calloc(n, 1);
    for (int i = 0; i < n; i++) k[i].i = i, k[i].x = r[i]; for (int i = 0; i < no; i++) q[i].i = i, q[i].x = ro[i]; qsort(k, n, sizeof(K2), cmp); qsort(q, no, sizeof(K2), cmp);
    double dt = 1e-5, Emax = 0;
#define BODY(x) ({ double y = (x) * 2. / Rb, z; if (y >= 2) z = 1; else if (y <= tr[0]) z = tm[0] * pow(y / tr[0], sl); else { int g = 0; while (tr[g + 1] < y) g++; z = tm[g] * pow(y / tr[g], log(tm[g + 1] / tm[g]) / log(tr[g + 1] / tr[g])); } Mb * z; })
    double sl = log(tm[1] / tm[0]) / log(tr[1] / tr[0]);
    while (is < ns) {
        double tn = T1 - p[19] * (ns - 1 - is) / (ns - 1.); int hit = 0; if (t + dt >= tn) { dt = tn - t; hit = 1; }
        for (int i = 0; i < n; i++) { r[i] += .5 * dt * v[i]; if (r[i] < rmin) { r[i] = 2 * rmin - r[i]; v[i] = fabs(v[i]); s[i] = 2; } } for (int c = 0; c < no; c++) { int i = q[c].i; ro[i] += .5 * dt * vo[i]; if (ro[i] < rmin) { ro[i] = rmin; vo[i] = fabs(vo[i]); } q[c].x = ro[i]; }
        for (int c = 0; c < n; c++) k[c].x = r[k[c].i]; ins(k, n); ins(q, no); double tm_ = t + .5 * dt, th = tanh(1.5 * w * H0 * tm_), H = H0 * w / th, z1 = pow(OL / p[9] / pow(sinh(1.5 * w * H0 * tm_), 2), 1. / 3), mean = p[10] * 4 * M_PI / 3 * z1 * z1 * z1, lam = OL * H0 * H0, Rb;
        for (;;) { Rb = 2. * cbrt(fmax(Mb / p[12], .01)) * pow(p[13] / H, 2. / 3); int c = 0; while (c < no && q[c].x < Rb) Mb += mo[q[c++].i]; if (!c) break; no -= c; memmove(q, q + c, no * sizeof(K2)); }
        double D0 = p[2] * pow(H / H0, p[3]) * pow(z1, p[4]), Mc = 0, Mo = 0, f = 1e30; int on = tm_ >= p[5], u = 0;
        /* table of the body on the fly: march through the segments */
        for (int c = 0; c <= n; c++) {
            double x = c < n ? k[c].x : 1e99; while (u < no && q[u].x <= x) { int i = q[u].i; double y = q[u].x; ao[i] = -G * (Mc + Mo + .5 * mo[i] + BODY(y)) / (y * y) + lam * y; Mo += mo[i]; u++; } if (c == n) break;
            int i = k[c].i; double hm = Mc + .5 * m[i], M = hm + Mo + BODY(x), g = -G * M / (x * x) + lam * x, E = 0, D = G * (hm - mean * x * x * x) / (a0 * x * x); Mc += m[i]; Mi[i] = M;
            if (on && D > D0) { double lo = 0, B = 1 + p[6] - D; lo = .5 / p[6] * (-B + sqrt(B * B + 4 * p[6] * D)); if (lo < D0 * (1 + lo)) lo = (D - D0) / p[6]; E = lo; } if (E > Emax) Emax = E;
            a[i] = g + a0 * E + L[i] * L[i] / (x * x * x); double q1 = fabs(a[i]) / x, q2 = v[i] * v[i] / (x * x) * .25; if (q1 > q2) q2 = q1; if (1 / q2 < f) f = 1 / q2;
        }
        for (int i = 0; i < n; i++) { v[i] += dt * a[i]; if (!s[i] && v[i] <= 0) { s[i] = 1; L[i] = p[11] * sqrt(G * Mi[i] * r[i]); } else if (s[i] == 1 && v[i] > 0) s[i] = 2; } for (int c = 0; c < no; c++) vo[q[c].i] += dt * ao[q[c].i];
        if (p[7] > 0 && tm_ >= p[18]) { double e = exp(-dt / p[7]); ps[0] = pv[0] = 0; for (int c = 0; c < n; c++) { int i = k[c].i; ps[c + 1] = ps[c] + m[i]; pv[c + 1] = pv[c] + m[i] * v[i]; } int lo = 0, hi = 0; for (int c = 0; c < n; c++) { int i = k[c].i; double x = k[c].x; while (k[lo].x < .95 * x) lo++; while (hi < n && k[hi].x <= 1.05 * x) hi++; double V = (pv[hi] - pv[lo]) / (ps[hi] - ps[lo]); v[i] = V + e * (v[i] - V); if (s[i] == 2) L[i] *= e; } }
        for (int i = 0; i < n; i++) { r[i] += .5 * dt * v[i]; if (r[i] < rmin) { r[i] = 2 * rmin - r[i]; v[i] = fabs(v[i]); s[i] = 2; } } for (int c = 0; c < no; c++) { int i = q[c].i; ro[i] += .5 * dt * vo[i]; }
        t += dt; step++; cnt++;
        if (hit) { for (int h = 0; h < nr; h++) { double c = 0, d = 0, fl = 0; for (int i = 0; i < n; i++) if (r[i] < R[h]) { c += m[i]; fl += m[i] * v[i] * v[i]; } for (int b = 0; b < no; b++) if (ro[q[b].i] < R[h]) d += mo[q[b].i]; out[3 * (is * nr + h)] = c; out[3 * (is * nr + h) + 1] = d + BODY(R[h]); out[3 * (is * nr + h) + 2] = c > 0 ? sqrt(fl / c) : 0; } is++; }
        dt = p[17] * sqrt(f); if (dt > .004) dt = .004; if (dt > p[17] * .3 / H) dt = p[17] * .3 / H; if (dt < 2e-6) dt = 2e-6;
    }
    st[0] = step; st[1] = Mb; st[2] = Emax; return 0;
}
