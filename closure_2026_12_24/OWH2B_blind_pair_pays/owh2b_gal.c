/* OWH2B: HOP3B's program with the rules of PLAN.md: inside one mark always a touch, the pair pays, slow bits go over from their own purse, latecomers take the leading mark; marks 1 first, 2 free, 3 second. (sideways speed squared is L2 / (r^2 + soft^2), one energy with the rest): round shells of cold charge; the push is made and felt by charge with the galaxy's mark only (HOP1 FROZEN_CRITERIA.md section 2).
   Units kpc, km/s, Msun, time kpc/(km/s). Both forces are slopes of one energy laid on edges HN apart in ln r.
   Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. */
#include <math.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#define NM 80000
#ifndef FINE
#define FINE 1
#endif
#define NK (340 * FINE)
static const double HN = .04879016416943201 / FINE, RN0 = .015;
typedef struct { double G, a0, Mb, ah, lam, ratio, xR, Om, H0, rhoc0, rhob0, tc, dt, D0, eps, soft, cdt, dtmax, KX, q, wb, jj, sm, expand, alone, half, nopay, every, vs, noover, sm2, tmax, Rin, two; } Par; /* sm: share of the mean that is marked */
static double rk[NK], Pk[2][NK], Yk[2][NK + 3], Fk[NK], O2[NK], QA[NK + 3], QM[2][NK + 3], S_[NM], F_[NM], A_[NM], EK[2][NK], DK[2][NK], QAk[NK]; static int K_[NM], id[NM]; static unsigned char occ[NK + 3];
static double D0n = 0;
static uint64_t s_[2] = {1, 2};
double nslow = 0, nlate = 0, given = 0, dead = 0; int seen[NM]; static double t0c = 0; static inline int WH(int k) { return k == 1 ? 0 : k == 3 ? 1 : -1; }
double ncap = 0, paid = 0, short_ = 0, minw = 0, ntouch = 0, nover = 0, nbrk = 0, nstep = 0, heat = 0; static int off = 0;
static inline double U(void) { uint64_t a = s_[0], b = s_[1]; s_[0] = b; a ^= a << 23; s_[1] = a ^ b ^ (a >> 17) ^ (b >> 26); return ((s_[1] + b) >> 11) * 0x1.0p-53; }
void start(uint64_t seed) { s_[0] = seed * 0x9E3779B97F4A7C15ULL + 88172645463325252ULL; s_[1] = s_[0] ^ 0xD1B54A32D192ED03ULL; for (int i = 0; i < 50; i++) U(); t0c = clock(); dead = 0; off = 0; nslow = nlate = given = 0; memset(seen, 0, sizeof seen); ncap = paid = short_ = minw = ntouch = nover = nbrk = nstep = heat = 0; for (int k = 0; k < NK; k++) rk[k] = RN0 * exp(HN * k); }
static double a3(const Par *P, double t) { if (!P->expand) return 1; double s = sinh(1.5 * sqrt(1 - P->Om) * P->H0 * t); return P->Om / (1 - P->Om) * s * s; }
static double hz(const Par *P, double a) { return P->expand ? sqrt(P->Om / a + 1 - P->Om) : 1; }
static double gath(const Par *P, double t) { double x = (t - P->tc) / P->dt + .5; return x <= 0 ? 0 : x >= 1 ? 1 : .5 * (1 - cos(M_PI * x)); }
static double push(double D, double D0, double ep, double *dE) { if (D <= D0) { *dE = 0; return 0; } double E = (D - D0) / ep; *dE = 1 / ep; if (D0 >= 1 || E <= D0 / (1 - D0)) return E;
  double b = 1 + ep - D; E = b > 0 ? 2 * D / (b + sqrt(b * b + 4 * ep * D)) : (-b + sqrt(b * b + 4 * ep * D)) / (2 * ep); *dE = 1 / (1 / ((1 + E) * (1 + E)) + ep); return E; }
static void lay(int n, const double *R, const double *m, const int *mk) { const double L2 = 1.4426950408889634, c = 1 / HN / L2, l0 = log2(RN0);
  for (int i = 0; i < n; i++) { union { double d; int64_t l; } u = {R[i] > RN0 ? R[i] : RN0}; int64_t e = (u.l >> 52) - 1023; u.l = (u.l & 0xFFFFFFFFFFFFFLL) | 0x3FF0000000000000LL; double x = (u.d - 1.4142135623730951) / (u.d + 1.4142135623730951), y = x * x;
    double lg = e + .5 + x * L2 * 2 * (1 + y * (1. / 3 + y * (1. / 5 + y * (1. / 7 + y * (1. / 9 + y / 11))))); double s = (lg - l0) * c; s = s < 0 ? 0 : s; s = s > NK - 4 ? NK - 4 : s; int k = (int)s; K_[i] = k; F_[i] = s - k; }
  memset(QA, 0, sizeof QA); memset(QM, 0, sizeof QM); memset(occ, 0, sizeof occ);
  for (int i = 0; i < n; i++) { int k = K_[i]; double f = F_[i], a = .5 * (1 - f) * (1 - f), c2 = .5 * f * f, b = 1 - c2 - a; double z = m[i]; occ[k] = occ[k + 1] = 1; QA[k] += z * a; QA[k + 1] += z * b; QA[k + 2] += z * c2; int w = WH(mk[i]); if (w >= 0) { QM[w][k] += z * a; QM[w][k + 1] += z * b; QM[w][k + 2] += z * c2; } } }
static double field(const Par *P, double t, int n, const double *R, const double *v, const double *m, const int *mk, const double *L2) { lay(n, R, m, mk);
  double a = a3(P, t), w = gath(P, t), D0 = D0n = P->D0 * hz(P, a), at = cbrt(a), mean = P->expand ? 4 * M_PI / 3 * P->rhoc0 / a : 0, qa = 0, qm[2] = {0, 0}, sh[2] = {P->sm, P->sm2}, om = 0, s2 = P->soft * P->soft, ride = 1 + (P->ratio > 0 ? (1 - w) / P->ratio : 0);
  for (int k = 0; k < NK; k++) { qa += QA[k]; QAk[k] = qa; double r = rk[k], r2 = r * r + s2, dE, dm = 0; for (int w = 0; w < 2; w++) { qm[w] += QM[w][k]; double D = P->G * (qm[w] - mean * sh[w] * r * r * r) / (P->a0 * r2), E = push(D, D0, P->eps, &dE); EK[w][k] = E; DK[w][k] = D; Pk[w][k] = HN * r * P->a0 * E; dE = P->a0 * dE * 2 * fabs(D); if (dE > dm) dm = dE; } Fk[k] = -HN * r * P->G * ride * qa / r2;
    O2[k] = dm / (r + P->soft) + 2 * P->G * (ride * qa + w * P->Mb * r * r / (r + P->ah) / (r + P->ah)) / (r2 * sqrt(r2)); if (occ[k] && O2[k] > om) om = O2[k]; }
  for (int w = 0; w < 2; w++) { Yk[w][NK] = Yk[w][NK + 1] = Yk[w][NK + 2] = 0; for (int k = NK - 1; k >= 0; k--) Yk[w][k] = Yk[w][k + 1] + Pk[w][k]; }
  double om2 = 0; const double c1 = 4 * M_PI / 3 * P->rhob0 / a, xr = 1 / (at * (P->xR > 0 ? P->xR : 1)), ih = 1 / HN, sf = P->soft;
  for (int i = 0; i < n; i++) { int k = K_[i]; double f = F_[i], r = R[i], ir = 1 / r, e = r * xr, g = r / (r + P->ah), l = L2[i] > 0 ? L2[i] : 0, ib = 1 / (r * r + s2), i3 = l * r * ib * ib; e = e < 1 ? e : 1; double B = w * (P->Mb * (g * g - e * e * e) + c1 * r * r * r);
    double c0 = mk[i] == 1, c3 = mk[i] == 3; /* each mark feels its own push */
    A_[i] = ((1 - f) * (Fk[k] + (c0 * Pk[0][k] + c3 * Pk[1][k])) + f * (Fk[k + 1] + (c0 * Pk[0][k + 1] + c3 * Pk[1][k + 1]))) * ih * ir - P->G * B / (r * r + s2) + P->lam * r + i3; double o = 3 * l * ib * ib, u = 2 * v[i] / (r + sf); u *= u; o = o > u ? o : u; om2 = om2 > o ? om2 : o; }
  om = om > om2 ? om : om2; return P->cdt / sqrt(om + 1e-30); }
static inline double depth(int i, int w) { if (w < 0) return 0; int k = K_[i]; double f = F_[i]; return Yk[w][k + 2] + Pk[w][k + 1] * (1 - .5 * f * f) + Pk[w][k] * .5 * (1 - f) * (1 - f); }
static double ldQ(double D, double D0, double ep) { double dE, E = push(D, D0, ep, &dE); if (E <= 0) return 0; double y0 = D0 < 1 ? D0 / (1 - D0) : 1e300, L = (E <= y0 ? D0 * E : D0 * y0 + (E - log1p(E)) - (y0 - log1p(y0))) + .5 * ep * E * E; return D * E - L; } /* the push summed over the flux */
static int nch;
/* what the field of the push gains, per unit charge, when shell i takes the mark (sg 1) or loses it (sg -1): exact on the edges, at the charge as it lies now. put: the change is made and the depths are brought up to date */
static double gain(const Par *P, int i, double mi, double sg, int h) { if (h < 0) return 0; double f = F_[i], c = 0, s2 = P->soft * P->soft; int k0 = K_[i]; for (int k = k0; k < NK; k++) { double r = rk[k], r2 = r * r + s2, D = DK[h][k], w = k == k0 ? .5 * (1 - f) * (1 - f) : k == k0 + 1 ? 1 - .5 * f * f : 1, d = sg * w * mi * P->G / (P->a0 * r2); if (D <= D0n && D + d <= D0n) { if (k > k0 + 1 && r > 1e3) break; continue; } c += HN * r * P->a0 * P->a0 * r2 / P->G * (ldQ(D + d, D0n, P->eps) - ldQ(D, D0n, P->eps)); } return sg * c / mi; }
static void putm(const Par *P, int i, double mi, double sg, int h) { if (h < 0) return; double f = F_[i], s2 = P->soft * P->soft; int k0 = K_[i]; for (int k = k0; k < NK; k++) { double r = rk[k], w = k == k0 ? .5 * (1 - f) * (1 - f) : k == k0 + 1 ? 1 - .5 * f * f : 1, dE; DK[h][k] += sg * w * mi * P->G / (P->a0 * (r * r + s2)); EK[h][k] = push(DK[h][k], D0n, P->eps, &dE); Pk[h][k] = HN * r * P->a0 * EK[h][k]; } for (int k = NK - 1; k >= 0; k--) Yk[h][k] = Yk[h][k + 1] + Pk[h][k]; nch++; }
static void meet(const Par *P, double h, int n, const double *R, double *v, const double *m, int *mk, double *L2, double *W, const int *tr) { const double s2 = P->soft * P->soft; nch = 0; off ^= 1; static int cnt[NK + 3], pos[NK + 3]; memset(cnt, 0, sizeof cnt);
  for (int i = 0; i < n; i++) cnt[(K_[i] + off) >> 1]++; int c = 0; for (int b = 0; b < NK; b++) { pos[b] = c; c += cnt[b]; } for (int i = 0; i < n; i++) id[pos[(K_[i] + off) >> 1]++] = i;
  c = 0; for (int b = 0; b < NK; b++) { int N = cnt[b], *I = id + c; c += N; if (N < 2) continue; double mm = 0, hi = exp(HN * (2 * b + 2 - off)) * RN0, lo = exp(HN * (2 * b - off)) * RN0, V; if (2 * b - off <= 0) lo = 0; V = 4 * M_PI / 3 * (hi * hi * hi - lo * lo * lo); int nt = 0; for (int z = 0; z < N; z++) { if (m[I[z]] > mm) mm = m[I[z]]; nt += tr[I[z]]; } if (!nt) continue;
    double left = .5 * N * (N - 1.) * P->KX * 200 * mm * h / V; if (left > 3. * N) { left = 3. * N; ncap += 1; } /* no more than 6 touches of a charge in one pass, that is every fourth step: such a place is at rest anyway */ double up[2] = {1, 1}; long T = (long)left; if (U() < left - T) T++;
    while (T-- > 0) { int a = I[(int)(U() * N)], d = I[(int)(U() * N)]; if (a == d) { T++; continue; } if (!tr[a] && !tr[d]) continue; if (mk[a] == 2 && mk[d] == 2) continue; if (m[a] > m[d]) { int z = a; a = d; d = z; } if (m[d] < mm && U() * mm > m[d]) continue;
      double Ra = R[a] * R[a] + s2, Rd = R[d] * R[d] + s2, ta = L2[a] > 0 ? sqrt(L2[a] / Ra) : 0, td = L2[d] > 0 ? sqrt(L2[d] / Rd) : 0, ph = 2 * M_PI * U(), t1 = td * cos(ph), t2 = td * sin(ph), x = v[a] - v[d], y = ta - t1, w2 = x * x + y * y + t2 * t2; int hit = m[a] >= m[d] || U() * m[d] < m[a];
      if (w2 >= P->wb * P->wb) { for (int z = 0; z < 2; z++) { int i = z ? d : a; if (z && !hit) continue; if (mk[i] == 2) continue; { int h = WH(mk[i]); W[i] += gain(P, i, m[i], -1, h); putm(P, i, m[i], -1, h); } mk[i] = 2; nbrk += m[i]; } continue; }
      if (mk[a] == 2 || mk[d] == 2) continue; if (P->vs > 0 && mk[a] != mk[d] && (v[a] * v[a] + ta * ta <= P->vs * P->vs || v[d] * v[d] + td * td <= P->vs * P->vs)) continue;
      double k = .5 * P->q, u = P->q * (2 - P->q) * w2 / 8; ntouch += 1; heat += 2 * u * m[a]; { double r1 = ta - k * y, r2 = k * t2; v[a] -= k * x; L2[a] = Ra * (r1 * r1 + r2 * r2); } if (hit) { double r1 = t1 + k * y, r2 = t2 * (1 - k); v[d] += k * x; L2[d] = Rd * (r1 * r1 + r2 * r2); }
      int ja = WH(mk[a]), jd = WH(mk[d]); if (ja == jd) { W[a] += u; if (hit) W[d] += u; continue; }
      /* what each would gain in depth by taking the other's mark, at its own place: the larger gathers the warmth and may go over */
      double ga = depth(a, jd) - depth(a, ja), gd = depth(d, ja) - depth(d, jd); int s = ga >= gd ? a : d, p = s == a ? d : a; double Y = s == a ? ga : gd; int js = s == a ? ja : jd, jp = s == a ? jd : ja; if (s == a || hit) W[s] += 2 * u;
      if (Y < 0 || P->noover > .5) continue; double ws = W[s] > 0 ? W[s] : 0, wp = W[p] > 0 ? W[p] : 0; if (ws + wp < Y * up[jp]) continue; { double Z = gain(P, s, m[s], 1, jp) - gain(P, s, m[s], -1, js); if (Z > Y && Y > 0) up[jp] = Z / Y; Y = Z; if (ws + wp < Y) continue; }
      double own = ws < Y ? ws : Y, rest = Y - own; if (p == a || hit) W[p] -= rest; if (s == a || hit) { W[s] -= own; putm(P, s, m[s], -1, js); mk[s] = mk[p]; putm(P, s, m[s], 1, jp); nover += m[s]; paid += m[s] * Y; } } }
  if (P->two > .5 && P->noover < .5) { c = 0; for (int b = 0; b < NK; b++) { int N = cnt[b], *I = id + c; c += N; double q[2] = {0, 0}; for (int z = 0; z < N; z++) { int w = WH(mk[I[z]]); if (w >= 0) q[w] += m[I[z]]; } if (q[0] <= 0 || q[1] <= 0) continue; double u4[2] = {1, 1};
    for (int z = 0; z < N; z++) { int i = I[z], w = WH(mk[i]), o = 1 - w; if (w < 0 || q[o] <= q[w]) continue; double v2 = v[i] * v[i] + (L2[i] > 0 ? L2[i] / (R[i] * R[i] + s2) : 0); if (v2 >= P->vs * P->vs) continue; double Y = depth(i, o) - depth(i, w), Wi = W[i] > 0 ? W[i] : 0; if (Y < 0 || Wi < Y * u4[o]) continue; double Z = gain(P, i, m[i], 1, o) - gain(P, i, m[i], -1, w); if (Z > Y && Y > 0) u4[o] = Z / Y; if (Wi < Z) continue;
      W[i] -= Z; putm(P, i, m[i], -1, w); mk[i] = o ? 3 : 1; putm(P, i, m[i], 1, o); q[w] -= m[i]; q[o] += m[i]; nslow += m[i]; paid += m[i] * Z; } } } }
/* rule 5: who comes inside Rin for the first time after the merger takes the mark that leads there */
static int late(const Par *P, int n, const double *R, const double *v, const int *tr, const double *m, int *mk) { if (P->Rin <= 0) return 0; int c = 0; double q[2] = {0, 0}; for (int i = 0; i < n; i++) if (R[i] < P->Rin) { int w = WH(mk[i]); if (w >= 0 && seen[i]) q[w] += m[i]; } int o = q[1] > q[0];
  for (int i = 0; i < n; i++) if (R[i] < P->Rin && !seen[i] && (tr[i] || v[i] < 0)) /* falling in, not still flying out with the universe */ { seen[i] = 1; int w = WH(mk[i]); if (P->two < .5 || w < 0 || w == o) continue; given += m[i] * (gain(P, i, m[i], 1, o) - gain(P, i, m[i], -1, w)); putm(P, i, m[i], -1, w); mk[i] = o ? 3 : 1; putm(P, i, m[i], 1, o); nlate += m[i]; c++; } return c; }
static double sm_(const double *a, int n) { double s = 0; for (int i = 0; i < n; i++) s += a[i]; return s; }
long run(const Par *P, double ta, double tb, int n, double *R, double *v, const double *m, int *mk, double *L2, double *W, int *tr) { double t = ta, hm = 0; long st = 0; double hn = field(P, t, n, R, v, m, mk, L2);
  while (t < tb - 1e-12) { double h = hn < P->dtmax ? hn : P->dtmax; if (P->expand && .004 * t < h) h = .004 * t; if (t + h > tb) h = tb - t;
    for (int i = 0; i < n; i++) { v[i] += .5 * h * A_[i]; R[i] += h * v[i]; double z = R[i]; int lo = z < .02; z = lo ? .04 - z : z; z = z < .02 ? .02 : z; R[i] = z; v[i] = lo ? fabs(v[i]) : v[i]; }
    t += h; st++; hn = field(P, t, n, R, v, m, mk, L2); for (int i = 0; i < n; i++) v[i] += .5 * h * A_[i]; hm += h;
    if (st % 4 == 0 || t >= tb - 1e-12) { double a = a3(P, t), w = gath(P, t); int turned = 0;
      for (int i = 0; i < n; i++) if (!tr[i] && v[i] <= 0) { tr[i] = 1; if (P->jj > 0) { int k = K_[i]; double f = F_[i], r = R[i], g = r / (r + P->ah), e = r / cbrt(a) / P->xR; e = e < 1 ? e : 1; double q = (1 - f) * QAk[k] + f * QAk[k + 1], B = q * (1 + (1 - w) / P->ratio) + w * (P->Mb * (g * g - e * e * e) + 4 * M_PI / 3 * P->rhob0 / a * r * r * r); L2[i] = P->jj * P->jj * r * P->G * B; turned = 1; } }
      late(P, n, R, v, tr, m, mk); if (P->KX > 0) meet(P, hm, n, R, v, m, mk, L2, W, tr); hm = 0; if (P->tmax > 0 && (clock() - t0c) / CLOCKS_PER_SEC > P->tmax) { dead = t; return st; } if (P->KX > 0 || turned) { hn = field(P, t, n, R, v, m, mk, L2); for (int i = 0; i < n; i++) if (W[i] < minw) minw = W[i]; nch = 0; } } }
  nstep += st; return st; }
/* books of a lone body: motion, pull, field of the push, warmth */
void books(const Par *P, double t, int n, const double *R, const double *v, const double *m, const int *mk, const double *L2, const double *W, double *out) { field(P, t, n, R, v, m, mk, L2); double k = 0, w = 0, g = 0, u = 0, s2 = P->soft * P->soft; for (int i = 0; i < n; i++) { k += .5 * m[i] * (v[i] * v[i] + (L2[i] > 0 ? L2[i] / (R[i] * R[i] + s2) : 0)); w += m[i] * W[i]; }
  for (int j = 0; j < NK; j++) { double r = rk[j], r2 = r * r + s2, D = DK[0][j], Db = DK[1][j]; g -= HN * r * P->G * QAk[j] * QAk[j] / (2 * r2); u += HN * r * P->a0 * P->a0 * r2 / P->G * (ldQ(D, D0n, P->eps) + ldQ(Db, D0n, P->eps)); }
  out[0] = k; out[1] = g; out[2] = u; out[3] = w; }
void depths(int n, double *y) { for (int i = 0; i < n; i++) y[i] = depth(i, 0); }
void box(int n, const double *R, double *v, double *L2, const double *m, int *mk, double *W, const int *tr, const Par *P, double h, int steps, double *cntr) { lay(n, R, m, mk); memset(Pk, 0, sizeof Pk); memset(DK, 0, sizeof DK); D0n = 1e30; memset(Yk, 0, sizeof Yk); for (int k = 0; k < steps; k++) meet(P, h, n, R, v, m, mk, L2, W, tr); cntr[0] = ntouch; cntr[1] = nbrk; cntr[2] = heat; }
