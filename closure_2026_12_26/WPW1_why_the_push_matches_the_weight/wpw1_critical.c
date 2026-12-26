/* WPW1: a medium of flux threads at its critical point. What a weak pull does to it, counted by computer.
   On a cubic lattice every link carries a whole number J of threads; as many end at a site as start there (flux is conserved, as gravity's is outside matter). Weight exp(-sum J^2/(2 K) + h sum J_x):
   K is the stiffness of the medium, h the pull along x. This is the textbook link-current model of the superfluid transition (3-dimensional XY class); its critical stiffness is K = 0.33306704 (Xu, Sun, Lv and Deng 2019, arXiv 1908.10990).
   Asked: the mean flux j against the pull h. Expected before the run: at the critical stiffness j ~ h^2 at weak pull (flux per area ~ 1/length^2, pull ~ 1/length, no length in the medium) and j = K h at strong pull;
   above it j ~ h at weak pull; below it hardly any flux at weak pull. It shows what a critical medium does. It says nothing about galaxies, and nothing on why a medium should be critical.
   cc -O3 -o wpw1_critical wpw1_critical.c -lm ; ./wpw1_critical K steps pull [pull ...]        (pull 0: the check on the winding number; -DL=64 for the larger lattice)
   Worm algorithm of Prokof'ev and Svistunov; numbers in lattice units. With a pull the thread that is being laid is open most of the time; the flux is then read at every 64th step, open thread or not (one thread more or less changes it by 1/L^2 at most),
   and beside it from the closed states alone. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#ifndef L
#define L 40
#endif
#define V (L*L*L)
#define NB 20
static int J[V][3]; static double s1[NB], s2[NB], cnt[NB], a1[NB], an[NB]; static uint64_t S[4];
static uint64_t rot(uint64_t x, int k) { return (x << k) | (x >> (64-k)); }
static uint64_t next(void) { uint64_t r = S[0]+S[3], t = S[1] << 17; S[2] ^= S[0]; S[3] ^= S[1]; S[1] ^= S[2]; S[0] ^= S[3]; S[2] ^= t; S[3] = rot(S[3], 45); return r; }
static double u(void) { return (next() >> 11)*(1./9007199254740992.); }
static void seed(uint64_t x) { for (int i = 0; i < 4; i++) { x += 0x9e3779b97f4a7c15ULL; uint64_t z = x; z = (z ^ (z >> 30))*0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27))*0x94d049bb133111ebULL; S[i] = z ^ (z >> 31); } }
static int step(int a, int m, int up) {
  int c[3] = {a/(L*L), (a/L)%L, a%L}; c[m] = up ? (c[m]+1 == L ? 0 : c[m]+1) : (c[m] == 0 ? L-1 : c[m]-1); return (c[0]*L+c[1])*L+c[2]; }
static int nb6[V][6];
static int run(double K, double h, long warm, long n, uint64_t sd) {
  seed(sd); int j0 = (int)lround(K*h); long M = (long)j0*V;
  for (int a = 0; a < V; a++) { J[a][0] = j0; J[a][1] = J[a][2] = 0; }
  memset(s1, 0, sizeof s1); memset(s2, 0, sizeof s2); memset(cnt, 0, sizeof cnt); memset(a1, 0, sizeof a1); memset(an, 0, sizeof an);
  int head = 0, tail = 0;
  for (long t = 0; t < warm+n; t++) {
    if (t >= warm && !(t & 63)) { int b = (int)((t-warm)*NB/n); a1[b] += M; an[b] += 1; }
    if (head == tail) {
      if (t >= warm) { int b = (int)((t-warm)*NB/n); s1[b] += M; s2[b] += (double)M*M; cnt[b] += 1; }   /* closed: a state of the medium itself */
      if (next() >> 63) { head = tail = (int)(u()*V); continue; } }
    int d = (int)(u()*6), m = d >> 1, up = !(d & 1), to = nb6[head][d], at = up ? head : to, e = up ? 1 : -1, j = J[at][m];
    double dS = (2*j*e+1)/(2*K)-(m == 0 ? h*e : 0);
    if (dS <= 0 || u() < exp(-dS)) { J[at][m] = j+e; head = to; if (m == 0) M += e; } }
  int bad = 0;
  for (int a = 0; a < V; a++) { int q = 0; for (int m = 0; m < 3; m++) q += J[a][m]-J[nb6[a][2*m+1]][m]; bad += q != 0; }
  return bad-(head != tail ? 2 : 0); }
static void mean(const double *s, const double *c, double *v, double *dv) { double a = 0, b = 0; int k = 0; for (int i = 0; i < NB; i++) if (c[i] > 0) { double x = s[i]/c[i]; a += x; b += x*x; k++; } a /= k; b /= k; *v = a; *dv = sqrt((b-a*a)/(k-1)); }
int main(int argc, char **argv) {
  double K = atof(argv[1]), v, dv, w, dw; long n = atol(argv[2]);
  for (int a = 0; a < V; a++) for (int d = 0; d < 6; d++) nb6[a][d] = step(a, d >> 1, !(d & 1));
  for (int i = 3; i < argc; i++) { double h = atof(argv[i]);
    int bad = run(K, h, n/3, n, (uint64_t)(1+1000*h)); double c = 0; for (int b = 0; b < NB; b++) c += cnt[b];
    if (h == 0) { mean(s2, cnt, &v, &dv); printf("K %.5f pull %5.2f  winding number squared %.3f +- %.3f%s", K, h, v/(L*L), dv/(L*L), fabs(K-0.33306704) < 1e-9 ? " (published at the critical stiffness: 0.5155)" : ""); }
    else { mean(a1, an, &v, &dv); mean(s1, cnt, &w, &dw); v /= V; dv /= V; w /= V; dw /= V;
      printf("K %.5f pull %5.2f  flux %.5f +- %.5f  (closed states %.5f +- %.5f, %.0f of them)  flux/pull^2 %.3f  flux/(K pull) %.3f", K, h, v, dv, w, dw, c, v/(h*h), v/(K*h)); }
    if (bad) printf("  FLUX LOST AT %d PLACES", bad);
    printf("\n"); fflush(stdout); }
  return 0; }
