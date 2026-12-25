/* Least chi-square under pair rules  x_i - x_j <= c_ij.
   Dual coordinate ascent (Hildreth / Dykstra on half-spaces) with rules added as they break.
   x = y - net/w ; every lambda >= 0.  Returns chi2; fills x, max broken rule, duality gap. */
#include <stdlib.h>
#include <math.h>
#include <string.h>

double solve(int n, const double *y, const double *w, const double *c /* n*n */, double *x,
             double *maxviol, double *gap, int *npair, double tol, long maxsweep, double *lamout /* n*n or NULL */)
{
    int cap = 4096, m = 0, i, j, k;
    int *a = malloc(cap*sizeof(int)), *b = malloc(cap*sizeof(int));
    double *cc = malloc(cap*sizeof(double)), *l = malloc(cap*sizeof(double)), *h = malloc(cap*sizeof(double));
    char *in = calloc((size_t)n*n, 1);
    double *iw = malloc(n*sizeof(double));
    for (i = 0; i < n; i++) { x[i] = y[i]; iw[i] = 1.0/w[i]; }
    double mv = 0; long total = 0;
    for (int round = 0; round < 200; round++) {
        /* full look over every rule; add the broken ones */
        int added = 0; mv = 0;
        for (i = 0; i < n; i++) for (j = 0; j < n; j++) if (i != j) {
            double v = x[i]-x[j]-c[i*(size_t)n+j];
            if (v > mv) mv = v;
            if (v > 0.2*tol && !in[i*(size_t)n+j]) {
                if (m == cap) { cap *= 2; a=realloc(a,cap*sizeof(int)); b=realloc(b,cap*sizeof(int));
                    cc=realloc(cc,cap*sizeof(double)); l=realloc(l,cap*sizeof(double)); h=realloc(h,cap*sizeof(double)); }
                in[i*(size_t)n+j]=1; a[m]=i; b[m]=j; cc[m]=c[i*(size_t)n+j]; l[m]=0; h[m]=1.0/(iw[i]+iw[j]); m++; added++;
            }
        }
        if (mv <= tol && !added) break;
        double t = (added ? 0.1*tol : 0.02*tol);
        for (long s = 0; s < maxsweep; s++) {
            double big = 0; total++;
            for (k = 0; k < m; k++) {
                double v = x[a[k]]-x[b[k]]-cc[k];
                double d = v*h[k];
                if (d < -l[k]) d = -l[k];
                if (d != 0) { l[k] += d; double p = d*iw[a[k]], q = d*iw[b[k]]; x[a[k]] -= p; x[b[k]] += q;
                    if (fabs(p)+fabs(q) > big) big = fabs(p)+fabs(q); }
            }
            if (big < t) break;
        }
    }
    /* rebuild x from the multipliers so that rounding does not pile up */
    for (i = 0; i < n; i++) x[i] = 0;
    for (k = 0; k < m; k++) { x[a[k]] += l[k]; x[b[k]] -= l[k]; }
    double chi = 0;
    for (i = 0; i < n; i++) { chi += x[i]*x[i]*iw[i]; x[i] = y[i]-x[i]*iw[i]; }
    mv = 0;
    for (i = 0; i < n; i++) for (j = 0; j < n; j++) if (i != j) { double v = x[i]-x[j]-c[i*(size_t)n+j]; if (v > mv) mv = v; }
    double g = 0; for (k = 0; k < m; k++) g -= l[k]*(x[a[k]]-x[b[k]]-cc[k]);
    *gap = 2*g; *maxviol = mv; *npair = m;
    if (lamout) { memset(lamout, 0, sizeof(double)*n*n); for (k = 0; k < m; k++) lamout[a[k]*(size_t)n+b[k]] = l[k]; }
    free(a);free(b);free(cc);free(l);free(h);free(in);free(iw);
    return chi;
}
/* many made-up sets at once: Y is ns*n ; out chi2 */
void many(int ns, int n, const double *Y, const double *w, const double *c, double *chi, double *worst, double tol, long maxsweep)
{
    double *x = malloc(n*sizeof(double)); double mv, g; int np; *worst = 0;
    for (int s = 0; s < ns; s++) { chi[s] = solve(n, Y+(size_t)s*n, w, c, x, &mv, &g, &np, tol, maxsweep, 0);
        if (mv > *worst) *worst = mv; if (fabs(g) > worst[1]) worst[1] = fabs(g); }
    free(x);
}
