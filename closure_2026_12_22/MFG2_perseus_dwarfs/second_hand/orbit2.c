/* MFG2 second hand: sinking of single star clusters. State: radius r, radial speed u, spin J in a round galaxy; kick-drift-kick, step set by the orbit.
   Tables on nq points in ln r: g, gN (with outside pull in E), and for up to two wake makers ln rho and sigma; ln of the stars' mass inside r.
   Friction: k = C 4 pi G^2 m sum_c rho_c F(v/sigma_c) / v^3 * integral dln b B(b), b from max(G m/v^2, soft) to r; B = nu(sqrt(gN^2 + (G m/b^2)^2))^2 in the law's worlds, else 1;
   times x/(1+x), x = (M_stars(<r) / (beta m))^gam: a cluster heavier than what is left inside it makes no full wake. */
#include <math.h>
#include <pthread.h>
#include <stdlib.h>
#define GG 4.30091e-6
typedef struct { double q0, dq; int nq, law, ncomp; double a0, C, beta, gam, soft, eta, rfloor; const double *g, *gn, *lr1, *s1, *lr2, *s2, *lm; } P;
static const double Z[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526}, W[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};
static inline double at(const double *t, int j, double f) { return t[j] * (1 - f) + t[j + 1] * f; }
static inline double fac(double v, double s) { double X = v / (1.4142135623730951 * s); return X < 0.05 ? 0.7522527780636751 * X * X * X : erf(X) - 1.1283791670955126 * X * exp(-X * X); }
static double pull(const P *p, double r, double v2, double m, double *k) {
  double q = (log(r) - p->q0) / p->dq; if (q < 0) q = 0; if (q > p->nq - 1.001) q = p->nq - 1.001; int j = (int)q; double f = q - j, g = at(p->g, j, f);
  if (p->C <= 0) { *k = 0; return g; }
  if (v2 < 0.04) v2 = 0.04; double v = sqrt(v2), b0 = GG * m / v2; if (b0 < p->soft) b0 = p->soft; if (r <= b0 * 1.05) b0 = r / 1.05; double L = log(r / b0), I = L;
  if (p->law) { double gn = at(p->gn, j, f), h = 0.5 * L, mid = log(b0) + h; I = 0; for (int i = 0; i < 4; i++) { double b = exp(mid + h * Z[i]), gc = GG * m / (b * b), nu = 0.5 + sqrt(0.25 + p->a0 / sqrt(gn * gn + gc * gc)); I += W[i] * nu * nu; } I *= h; }
  double t = exp(at(p->lr1, j, f)) * fac(v, at(p->s1, j, f)); double x = exp(p->gam * (at(p->lm, j, f) - log(p->beta * m))); t *= x / (1 + x);
  if (p->ncomp > 1) t += exp(at(p->lr2, j, f)) * fac(v, at(p->s2, j, f));
  *k = p->C * 4 * M_PI * GG * GG * m * t * I / (v2 * v); return g; }
void one(const P *p, double r, double u, double J, double m, int nmark, const double *mark, double *out) {
  double t = 0, k, g; int done = 0; g = pull(p, r, u * u + J * J / (r * r), m, &k);
  for (int a = 0; a < nmark; a++) { while (t < mark[a] && !done) {
      double v2 = u * u + J * J / (r * r), dt = p->eta * fmin(r / sqrt(v2 + 1e-6), sqrt(r / g)); if (dt < 5e-5) dt = 5e-5; if (dt > 0.05) dt = 0.05; if (dt > mark[a] - t) dt = mark[a] - t + 1e-12;
      double e = exp(-0.5 * dt * k); u = u * e - 0.5 * dt * g; J *= e;
      /* drift: a straight line keeps J exactly */
      double w = J / r, x = r + u * dt, y = w * dt, rn = sqrt(x * x + y * y); if (rn < 1e-4) rn = 1e-4; u = (u * x + w * y) / rn; r = rn;
      g = pull(p, r, u * u + J * J / (r * r), m, &k); e = exp(-0.5 * dt * k); u = (u - 0.5 * dt * g) * e; J *= e; t += dt;
      if (p->rfloor > 0 && r < p->rfloor && u * u + J * J / (r * r) < g * r) { done = 1; r = 0; } }
    out[a] = r; } }
typedef struct { const P *p; long n, st, nth; const double *r, *u, *J, *m, *mark; int nmark; double *out; } A;
static void *work(void *q) { A *a = q; for (long i = a->st; i < a->n; i += a->nth) one(a->p, a->r[i], a->u[i], a->J[i], a->m[i], a->nmark, a->mark, a->out + i * a->nmark); return 0; }
void many(const P *p, long n, const double *r, const double *u, const double *J, const double *m, int nmark, const double *mark, double *out, int nth) {
  pthread_t T[8]; A a[8]; for (int i = 0; i < nth; i++) { a[i] = (A){p, n, i, nth, r, u, J, m, mark, nmark, out}; pthread_create(T + i, 0, work, a + i); } for (int i = 0; i < nth; i++) pthread_join(T[i], 0); }
