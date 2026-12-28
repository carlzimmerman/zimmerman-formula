"""GRH6B library: the law of GRH6's page (closure_2026_12_27/GRH6_the_law_in_full) on GWP14's two programs. The fields and the meetings are written anew here (STATE, MEET, OVER); the motion, the bodies and the steps are GWP14's text, each replaced piece found exactly once.
States: CF 1 calm, 0 broken; ST 0 loose, 1 or 2 settled in that halo. Line names (N1 to N4, T1 to T4, B1, B2) are the page's.
Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys, math
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_23", "GWP14_drag_and_breaking"))
import gwp14_lib as W
from gwp14_lib import *
HERE = os.path.dirname(os.path.abspath(__file__)); BIG = os.path.join(ROOT, "_external_data", "grh6b")
[os.makedirs(BIG + x, exist_ok=True) for x in ("/cl", "/gal", "/mer", "/pre")]
END = "Termination line: GRH6B; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."
FTS = ("canonical", "alt"); Q.RH[6.6e10] = 8.; Q.RH[3e11] = 11.

STATE = r"""
/* BW: b of the wall. RESTC: a sixth. HEAL: line T3. BRB: broken charge breaks calm charge (GWP14; off in the law). N1ON: line N1. NH: number of halos. */
double BW = 0, RESTC = 0, HEAL = 0, BRB = 0, N1ON = 0, STBORN = 0, WD0 = 1, SHT0 = 1e30, SHW = 0, KT1 = 0, KT2 = 0, MSET = 0, MHEAL = 0, CHEAL = 0, CN1 = 0, CN3 = 0, CN4 = 0, CREF = 0, CPOOR = 0, CREST = 0, COVER = 0, CLOTNO = 0, MPAID = 0, DFSUM = 0; int NH = 1; static long STEPN = 0; static double SHR[8], SHA[8];
static double ST[NSH], SB[NSH], CB[NSH], VC2[NSH], HH[3][NSH], HB[3][NSH], nK1[NN], nK2[NN], nY1[NN], nY2[NN], nW1[NN], nW2[NN]; static int OVL[NSH], OVN = 0; static unsigned char OVF[NSH];
double *st_now(void) { return ST; } double *sh_r(void) { return SHR; } double *sh_a(void) { return SHA; } double *h_now(void) { return HH[0]; } double *vc2_now(void) { return VC2; } double *npu_now(void) { return NPU; }
void grh_reset(void) { SHW = KT1 = KT2 = MSET = MHEAL = CHEAL = CN1 = CN3 = CN4 = CREF = CPOOR = CREST = COVER = CLOTNO = MPAID = DFSUM = 0; NH = 1; STEPN = 0; OVN = 0; memset(ST, 0, sizeof ST); memset(HH, 0, sizeof HH); memset(VC2, 0, sizeof VC2); memset(SHA, 0, sizeof SHA); memset(OVF, 0, sizeof OVF); }
static inline double dS_(double D) { double t = 2 * D / WD0 - 1; return t > 0 && t < 1 ? 12 * t * (1 - t) / WD0 : 0; }
static inline double ddS_(double D) { double t = 2 * D / WD0 - 1; return t > 0 && t < 1 ? 24 * fabs(1 - 2 * t) / (WD0 * WD0) : 0; }
"""
def whole(s):
    s = rep(s, "double FREE = 0, FAST = 0,", STATE.replace("double *npu_now(void) { return NPU; }", "") + "double *npu_now(void) { return NPU; } double FREE = 0, FAST = 0,")
    s = rep(s, "nT[j] = nC[j] = 0; \\", "nT[j] = nC[j] = nK1[j] = nK2[j] = 0; \\")
    s = rep(s, "nC[j + k] += g * CF[i]; } }", "nC[j + k] += g * CF[i]; if (CF[i] > .5 && ST[i] > .5) { if (ST[i] < 1.5) nK1[j + k] += g; else nK2[j + k] += g; } } }")
    s = rep(s, "double Qs = 0, R1 = RN0, f1 = exp(HN); static double nI[NN];", "double Qs = 0, K1_ = 0, K2_ = 0, R1 = RN0, f1 = exp(HN); static double nI[NN], nI1[NN], nI2[NN], nV1[NN], nV2[NN];")
    s = rep(s, "Qs += nS[j]; double h2 = .5 * R1 * (f1 - 1), rm = R1 + h2, s = 0;", "Qs += nS[j]; K1_ += nK1[j]; K2_ += nK2[j]; double h2 = .5 * R1 * (f1 - 1), rm = R1 + h2, s = 0, s1_ = 0, s2_ = 0, v1_ = 0, v2_ = 0;")
    s = rep(s, "s += (k ? 5. / 9 : 8. / 9) * (PUSHOF); } nI[j] = a0 * s * h2;",
        "s += (k ? 5. / 9 : 8. / 9) * (PUSHOF); double g_ = Gn / (a0 * x * x), wq_ = k ? 5. / 9 : 8. / 9; if (BW > 0) { if (K1_ > 0) v1_ += wq_ * dS_(g_ * K1_); if (K2_ > 0) v2_ += wq_ * dS_(g_ * K2_); } "
        "if (NH > 1) { double mr_ = (mean) * x * x * x; D = g_ * (Qs - K2_ - mr_); s1_ += wq_ * (PUSHOF); D = g_ * (Qs - K1_ - mr_); s2_ += wq_ * (PUSHOF); D = g_ * (Qs - K1_ - K2_ - mr_); s0_ += wq_ * (PUSHOF); } } "
        "nV1[j] = a0 * BW * v1_ * h2; nV2[j] = a0 * BW * v2_ * h2; if (NH > 1) { nI1[j] = a0 * s1_ * h2; nI2[j] = a0 * s2_ * h2; nI[j] = nI1[j] + nI2[j] - a0 * s0_ * h2; } else nI[j] = a0 * s * h2;")
    s = rep(s, "s1_ = 0, s2_ = 0,", "s0_ = 0, s1_ = 0, s2_ = 0,")
    s = rep(s, "nY[NND - 1] = 0; ACT = 0;", "nY[NND - 1] = nY1[NND - 1] = nY2[NND - 1] = nW1[NND - 1] = nW2[NND - 1] = 0; for (int j = NND - 2; j >= 0; j--) { nY1[j] = nY1[j + 1] + (NH > 1 ? nI1[j] : nI[j]); nY2[j] = nY2[j + 1] + (NH > 1 ? nI2[j] : nI[j]); nW1[j] = nW1[j + 1] + nV1[j]; nW2[j] = nW2[j + 1] + nV2[j]; } ACT = 0;")
    s = rep(s, "p -= nY[g] * CF[i] * d[k] +", "p -= Yp_[g] * CF[i] * d[k] +")
    s = rep(s, "double *w = PW[i], *d = PD[i], p = 0,", "double *w = PW[i], *d = PD[i], *Yp_ = ST[i] > 1.5 ? nY2 : ST[i] > .5 ? nY1 : nY, p = 0,")
    return rep(s, "NPU[i] = p; AL[i] = al;", "{ double h1_ = 0, h2_ = 0, pw_ = 0, *Wp_ = ST[i] > 1.5 ? nW2 : nW1; for (int k = 0; k < 3; k++) { int g = j + k; h1_ += w[k] * (nY1[g] - nW1[g]); h2_ += w[k] * (nY2[g] - nW2[g]); pw_ += Wp_[g] * d[k]; } HH[0][i] = yi; HH[1][i] = h1_; HH[2][i] = h2_; if (BW > 0 && CF[i] > .5 && ST[i] > .5) p += pw_; } NPU[i] = p; AL[i] = al;")

MEET = r"""
double POW = 1, FIXL_ = 1, GRAZE = .15, BORN = 1, BOUNCE = 0, BOOK = 1, KX = 0, WB = 1e9, REST = 0, CHAIN = 1, BINS = 1, FREES = 0, HEAT = 0, GAIN = 0, NSOFT = 0, NBRK = 0, ODDS = 0; static double WMX[NSH], WARM[NSH], RBR[NSH]; static int LST_[NSH]; static double *Lp; static const double *Rp;
double *wmx(void) { return WMX; } double *warm(void) { return WARM; } double *rbr(void) { return RBR; } void meet0(void) { HEAT = GAIN = NSOFT = NBRK = ODDS = 0; memset(WMX, 0, sizeof WMX); memset(WARM, 0, sizeof WARM); memset(RBR, 0, sizeof RBR); }
/* the halo in which a bit settles: the lower height; the only one there is; the first */
static inline int pick(int i) { if (NH < 2) return 1; if (KT1 <= 0) return KT2 > 0 ? 2 : 1; if (KT2 <= 0) return 1; return HH[1][i] <= HH[2][i] ? 1 : 2; }
static void state(int i, double mi, int calm, int k) { if (ST[i] > 1.5) KT2 -= mi; else if (ST[i] > .5) KT1 -= mi; CF[i] = calm; ST[i] = calm ? k : 0; if (calm) { if (k == 2) KT2 += mi; else if (k == 1) KT1 += mi; } }
static inline int atrest(int i, double v, double q) { return RESTC > 0 && v * v + q <= RESTC * RESTC * VC2[i]; }
static void meetings(int n, const int *id, const double *r, double *v, const double *m, double h) {
  KT1 = KT2 = 0; for (int i = 0; i < n; i++) { SB[i] = ST[i]; CB[i] = CF[i]; A1_[i] = NPU[i]; for (int k = 0; k < 3; k++) HB[k][i] = HH[k][i]; if (CF[i] > .5) { if (ST[i] > 1.5) KT2 += m[i]; else if (ST[i] > .5) KT1 += m[i]; } }
  OVN = 0; STEPN++; double st = pow(1.1, 1. / BINS), hi = .02 * st, lo = 0;
  for (int s = 0; s < n; ) {
    while (r[id[s]] >= hi) { lo = hi; hi *= st; }
    int e = s, N = 0; double mm = 0, um = 0, sm = 0, su = 0;
    while (e < n && r[id[e]] < hi) { int i = id[e++]; LST_[N++] = i; if (m[i] > mm) mm = m[i]; sm += m[i]; su += m[i] * v[i]; }
    if (N > 1) {
      su /= sm; for (int k = 0; k < N; k++) { int i = LST_[k]; double u = v[i] - su, q = sqrt(u * u + (SIDEQ(i))); if (q > um) um = q; }
      double left = .5 * N * (N - 1.) * KX * mm * (h) / (4. / 3 * M_PI * (hi * hi * hi - lo * lo * lo)); if (2 * left * 200. / N > ODDS) ODDS = 2 * left * 200. / N;
      while (left > 0 && um > 0) {
        double wm = 200.; if (left * wm < 1 && rnd() > left * wm) break; left -= 1 / wm;
        int a = LST_[(int)(rnd() * N)], d = LST_[(int)(rnd() * N)]; if (a == d) { left += 1 / wm; continue; }
        int ca = CF[a] > .5, cd = CF[d] > .5; if (!ca && !cd) continue; /* N2 */
        if (m[a] > m[d]) { int z = a; a = d; d = z; z = ca; ca = cd; cd = z; }
        double ta = sqrt(SIDEQ(a)), td = sqrt(SIDEQ(d)), ph = 2 * M_PI * rnd(), t1 = td * cos(ph), t2 = td * sin(ph), x = v[a] - v[d], w2 = x * x + (ta - t1) * (ta - t1) + t2 * t2, w = sqrt(w2);
        if (rnd() * wm * mm > 200. * m[d]) continue;
        if (N1ON > .5 && SPR[a] && SPR[d]) { CN1++; continue; } /* N1 */
        int br = w >= WB, sa = (int)ST[a], sd = (int)ST[d], ra = atrest(a, v[a], ta * ta), rd = atrest(d, v[d], td * td), na = ca ? sa : -1, nd = cd ? sd : -1, over = 0; double p2 = w2;
        if (!(ca && cd)) { if (br && BRB > .5) { } else if (HEAL > .5 && w < .5 * WB) { } else { CN3++; continue; } } /* N3 */
        if (br) { /* B1, B2 */
          int ba = ca && !ra, bd = cd && !rd; double cost = 0; if (ca && ra) CREST++; if (cd && rd) CREST++;
          if (ba && sa && HH[sa][a] < 0) cost -= HH[sa][a]; if (bd && sd && HH[sd][d] < 0) cost -= HH[sd][d];
          if (cost > .25 * w2) { CPOOR++; cost = 0; if (sa) ba = 0; if (sd) bd = 0; }
          if (!ba && !bd) continue; p2 = w2 - 4 * cost; if (p2 < 0) p2 = 0; MPAID += m[a] * cost; if (ba) na = -1; if (bd) nd = -1; NBRK += m[a];
        } else {
          if (ca && cd && sa && sd && sa != sd && (ra || rd)) { CN4++; continue; } /* N4 */
          double kp = 1 - GRAZE; p2 = kp * kp * w2; /* T1 */
          if (ca && cd) { if (!sa) na = pick(a); if (!sd) nd = pick(d); over = sa && sd && sa != sd; } /* T2, T4 */
          else { int b = ca ? d : a, c = ca ? a : d, k = ST[c] > .5 ? (int)ST[c] : pick(b); double H = HH[k][b]; if (H > 0) { if (H > .25 * p2) { CREF++; continue; } p2 -= 4 * H; MPAID += m[a] * H; } if (ca) { nd = k; if (!sa) na = pick(a); } else { na = k; if (!sd) nd = pick(d); } } /* T3 */
          NSOFT += m[a];
        }
        int hit = rnd() * m[d] < m[a]; HEAT += .25 * m[a] * (w2 - p2);
        double p = .5 * sqrt(p2), mu = 2 * rnd() - 1, sn = sqrt(1 - mu * mu), ps = 2 * M_PI * rnd(), C0 = .5 * (v[a] + v[d]), C1 = .5 * (ta + t1), C2 = .5 * t2, n1 = sn * cos(ps), n2 = sn * sin(ps); if (w > 0) { mu = x / w; n1 = (ta - t1) / w; n2 = -t2 / w; }
        for (int z = 0; z < 2; z++) { if (z && !hit) continue; int i = z ? d : a, c = z ? cd : ca, s0 = z ? sd : sa, s1 = z ? nd : na; double sg = z ? -1 : 1, u1 = C1 + sg * p * n1, u2 = C2 + sg * p * n2, l2 = u1 * u1 + u2 * u2, q; v[i] = C0 + sg * p * mu; SETSIDE(i, l2); q = sqrt((v[i] - su) * (v[i] - su) + l2); if (q > um) um = q;
          if (s1 < 0) { if (c) { state(i, m[i], 0, 0); RBR[i] = r[i]; } } else if (!c) { state(i, m[i], 1, s1); MHEAL += m[i]; CHEAL++; } else if (s0 == 0 && s1 > 0) { state(i, m[i], 1, s1); MSET += m[i]; } }
        if (over) { double fa = HH[sa][a] - HH[sd][a], fd = hit ? HH[sd][d] - HH[sa][d] : -1; int i = fa >= fd ? a : d; if ((fa >= fd ? fa : fd) > 0 && !OVF[i]) { OVF[i] = 1; OVL[OVN++] = i; } }
      } }
    s = e; } }
/* warmth takes every change of F: the change of state of each bit times the mean of its heights before and after the step's changes */
static void books(int n, const double *m) { for (int i = 0; i < n; i++) if (SB[i] != ST[i] || CB[i] != CF[i]) { int s0 = (int)SB[i], s1 = (int)ST[i]; double b = (CF[i] > .5 ? HB[s1][i] : 0) - (CB[i] > .5 ? HB[s0][i] : 0), a = (CF[i] > .5 ? HH[s1][i] : 0) - (CB[i] > .5 ? HH[s0][i] : 0), z = .5 * m[i] * (a + b); HEAT -= z; DFSUM += z; } }
"""
OVER = r"""
/* U(D), the push's energy; F on the nodes from the loose, first and second charge there. out: push, wall */
static double Uof(const Par *P, double D, double D0) { double dE, E = push_of(D, D0, P->eps, &dE), y0 = D0 < 1 ? D0 / (1 - D0) : 1e300; if (E <= 0) return 0; double L = E <= y0 ? D0 * E : D0 * y0 + (E - log1p(E)) - (y0 - log1p(y0)); return D * E - L - .5 * P->eps * E * E; }
static double nQ0[NN];
static double Fnode(const Par *P, double D0, double mean, double *out) { double q0 = 0, q1 = 0, q2 = 0, r = RN0, f = exp(HN), u = 0, w = 0; for (int j = 0; j < NND - 1; j++) { q0 += nQ0[j]; q1 += nK1[j]; q2 += nK2[j]; double h2 = .5 * r * (f - 1), rm = r + h2; for (int k = -1; k < 2; k++) { double x = rm + k * .7745966692414834 * h2, g = P->G / (P->a0 * x * x), mr = mean * x * x * x, c = (k ? 5. / 9 : 8. / 9) * h2 * x * x, t;
      if (g * (q0 + q1 + q2 - mr) > D0) u += c * (Uof(P, g * (q0 + q1 - mr), D0) + (q2 > 0 ? Uof(P, g * (q0 + q2 - mr), D0) - Uof(P, g * (q0 - mr), D0) : 0));
      if (BW > 0) { t = 2 * g * q1 / D0 - 1; t = t < 0 ? 0 : t > 1 ? 1 : t; w -= c * BW * t * t * (3 - 2 * t); t = 2 * g * q2 / D0 - 1; t = t < 0 ? 0 : t > 1 ? 1 : t; w -= c * BW * t * t * (3 - 2 * t); } } r *= f; }
  double z = P->a0 * P->a0 / P->G; if (out) { out[0] = z * u; out[1] = z * w; } return z * (u + w); }
static void lay(int n, const double *m) { for (int j = 0; j < NND; j++) nQ0[j] = nK1[j] = nK2[j] = 0; for (int i = 0; i < n; i++) if (CF[i] > .5) { double *t = ST[i] > 1.5 ? nK2 : ST[i] > .5 ? nK1 : nQ0; for (int k = 0; k < 3; k++) t[PJ[i] + k] += m[i] * PW[i][k]; } }
void fnow(const Par *P, double t, int n, const double *R, const double *m, const double *TD, double *out) { double w[3], d[3]; NND = (int)(log(1e6 / RN0) / HN) + 3; if (NND > NN) NND = NN; for (int i = 0; i < n; i++) PJ[i] = place(R[i], PW[i], d); (void)w; lay(n, m); Fnode(P, tab(TD, P, t), 4 * M_PI / 3 * mean_c(P, t), out); }
static void goover(const Par *P, int n, const double *v, const double *m, double D0, double mean) {
  if (NH > 1 && STEPN % 10 == 0) { int s = KT1 < KT2 ? 1 : 2, o = 3 - s; for (int i = 0; i < n; i++) if (CF[i] > .5 && (int)ST[i] == s && !OVF[i] && HH[o][i] < HH[s][i] && atrest(i, v[i], SIDEQ(i))) { OVF[i] = 1; OVL[OVN++] = i; } }
  if (OVN) { for (int k = 0; k < OVN; k++) OVF[OVL[k]] = 0; int z = 0; for (int k = 0; k < OVN; k++) if (CF[OVL[k]] > .5 && ST[OVL[k]] > .5) OVL[z++] = OVL[k]; OVN = z; }
  if (!OVN) return; for (int k = OVN - 1; k > 0; k--) { int q = (int)(rnd() * (k + 1)), z = OVL[k]; OVL[k] = OVL[q]; OVL[q] = z; }
  lay(n, m); int lot = n / 400 > 1 ? n / 400 : 1; double F0 = Fnode(P, D0, mean, 0);
  for (int a = 0; a < OVN; a += lot) { int e = a + lot < OVN ? a + lot : OVN;
    for (int turn = 0; turn < 2; turn++) { for (int k = a; k < e; k++) { int i = OVL[k], s = (int)ST[i]; double *x = s == 1 ? nK1 : nK2, *y = s == 1 ? nK2 : nK1; for (int g = 0; g < 3; g++) { double c = m[i] * PW[i][g]; x[PJ[i] + g] -= c; y[PJ[i] + g] += c; } state(i, m[i], 1, 3 - s); }
      if (turn) { CLOTNO++; return; } double F1 = Fnode(P, D0, mean, 0); if (F1 < F0) { F0 = F1; COVER += e - a; break; } } } }
"""
SHARE = r"""
    if (t > SHT0) { double c0 = 0, l0 = 0; int k = 0, z = 0; for (; z < 8; z++) { while (k < n && R[id[k]] < SHR[z]) { i = id[k++]; if (CF[i] > .5) { c0 += m[i]; if (ST[i] < .5) l0 += m[i]; } } SHA[z] += h * (c0 > 0 ? l0 / c0 : 0); } SHW += h; }
"""
def between(s, a, b, new):
    assert s.count(a) == 1, (a[:60], s.count(a)); i = s.index(a); j = s.index(b, i); return s[:i] + new + s[j:]
c14 = P.change
def change(name, s):
    s = c14(name, s); gal = name == "gwp_galaxy.c"
    if gal: s = s[:s.index("/* known answer: the same text of a meeting")]
    s = whole(s); mac = "#define SIDEQ(i) (Lp[i] > 0 ? Lp[i] / (Rp[i] * Rp[i]) : 0)\n#define SETSIDE(i, l2) Lp[i] = Rp[i] * Rp[i] * (l2)\n" if gal else "#define SIDEQ(i) (Lp[i] * Lp[i] / (Rp[i] * Rp[i]))\n#define SETSIDE(i, l2) Lp[i] = Rp[i] * sqrt(l2)\n"
    s = between(s, "double POW = 1, W0 = 200;", "#define NM 20000" if gal else "static inline double p8(double x)", mac + MEET)
    s = rep(s, "CF[j] = BORN; CF0 = 0;", "{ CF[j] = BORN; ST[j] = STBORN; } CF0 = 0;")
    if gal:
        s = rep(s, "at = P->spread ? cbrt(a3_of(P, t)) : 1, c = 0, cq = 0,", "at = P->spread ? cbrt(a3_of(P, t)) : 1, c = 0, c1_ = 0, c2_ = 0, cq = 0,")
        s = rep(s, "om = 0, dE_; WHOLE(n,", "om = 0, dE_; WD0 = D0; WHOLE(n,"); s = rep(s, "dE_; SCT = QZ == 0", "dE_; WD0 = D0; SCT = QZ == 0")
        s = rep(s, "ac[i] += NPU[i] - P->a0 * E[i]; if", "VC2[i] = R[i] * (P->a0 * E[i] + P->lam * R[i] - ac[i]); if (BW > 0 && ST[i] > .5) { double *k_ = ST[i] > 1.5 ? &c2_ : &c1_, D_ = P->G * (*k_ + .5 * m[i]) / (P->a0 * R[i] * R[i]); o += P->a0 * BW * ddS_(D_) * 2 * D_ / R[i]; *k_ += m[i]; } ac[i] += NPU[i] - P->a0 * E[i]; if")
        s = rep(s, "#define EVAL(tt)", OVER + "#define EVAL(tt)")
        s = between(s, "    TURN(n, id, R, v, m, V, SG, h,", "    KEEP(n, id, R,", "    Rp = R; Lp = L2; meetings(n, id, R, v, m, h); goover(P, n, v, m, tab(TD, P, t), 4 * M_PI / 3 * mean_c(P, t));\n    EVAL(t); books(n, m); for (i = 0; i < n; i++) ac[i] += NPU[i] - A1_[i];" + SHARE)
        return s
    s = rep(s, "D0_ = D0; mean_ = mean; WHOLE(", "D0_ = D0; WD0 = D0; mean_ = mean; WHOLE("); s = rep(s, "Mi[i] = M;", "Mi[i] = M; VC2[i] = G * M / x;")
    s = rep(s, "TRN[i] = 1; NTURN += m[i]; }", "TRN[i] = 1; NTURN += m[i]; } SPR[i] = !TRN[i];")
    s = between(s, "                TURN(nc, o, r, v, m, V, sg, dt,", "                WHOLE(nc,", "                Rp = r; Lp = L; meetings(nc, o, r, v, m, dt);\n")
    return between(s, "EVEN(nc, o, r, v, m,", "for (int i = 0; i < nc; i++) a[i] += NPU[i]", "books(nc, m); ")
P.change, P.BIG = change, BIG
NEW = P.build("gwp_cluster.c", "cl_grh6b.dylib", ["-ffast-math"]), P.build("gwp_galaxy.c", "gal_grh6b.dylib", [])
DP = C.POINTER(C.c_double); NEW[0].gwp_run.restype = C.c_long; NEW[1].slow.argtypes, NEW[1].slow.restype = W.NEW[1].slow.argtypes, C.c_long; NEW[1].sg_now.restype = DP
for x in NEW:
    x.sct_now.restype = C.c_double; x.books_reset.argtypes = [C.c_ulonglong]; x.th_now.restype = C.POINTER(C.c_int)
    for k in ("tr_now", "node_calm", "node_y", "node_q", "node_n", "al_now", "y_now", "cf_now", "wmx", "warm", "rbr", "st_now", "sh_r", "sh_a", "h_now", "vc2_now", "npu_now"): getattr(x, k).restype = DP
    for k in ("books_lost", "books_thrown", "books_pool"): getattr(x, k).restype = C.c_double
P.NEW = S.NEW = NEW; W7.NEW = NEW; X = NEW[1]
OPTS = dict(k=500., q=.15, wb=750., b=.0752, rest=1 / 6., heal=1., brb=0., n1=1., stborn=0., bins=1.)
OLD14 = dict(b=0., rest=0., heal=0., brb=1., n1=0., wb=900.)  # GWP14's law
COUNT = ("KT1", "KT2", "MSET", "MHEAL", "CHEAL", "CN1", "CN3", "CN4", "CREF", "CPOOR", "CREST", "COVER", "CLOTNO", "MPAID", "DFSUM", "HEAT", "NSOFT", "NBRK", "ODDS", "NGOT", "NTURN")
def law(x, **o):
    p = {**OPTS, **o}; put(x, KX=p["k"] * CM2G, GRAZE=p["q"], WB=p["wb"], BW=p["b"], RESTC=p["rest"], HEAL=p["heal"], BRB=p["brb"], N1ON=p["n1"], STBORN=p["stborn"], BINS=p["bins"], BORN=1., FIXL=1., SHT0=1e30, QZ=0., BAND=1.); x.grh_reset(); x.meet0()
def view(k, n): return np.ctypeslib.as_array(getattr(X, k)(), (n,))
class Body:
    """a round body of the galaxy program; t in Gyr outside"""
    def __init__(s, run, nodes=5., seed=1, **o):
        s.r = run; run.p.Ec, run.p.sc, run.p.form = 1e30, 1e7, 1; n = s.n = len(run.R); run.met, run.gone = np.zeros(n), np.zeros(1); S.rule(); law(X, **o); C.c_int.in_dll(X, "NH").value = 1; put(X, HN=math.log(1 + nodes / 100), STP=6 / fine(nodes)); W5.start(X, 1e6, seed, 1.); s.t = None; s.rng = np.random.default_rng(1000 + seed)
        s.st, s.cf = view("st_now", n), view("cf_now", n)
    def go(s, a, b):  # here and only here in the program's own time
        r = s.r; r.steps += X.slow(C.byref(r.p), a, b, r.R, r.v, r.m, r.reg, r.TD, r.Tw, r.E, r.L2, r.j, 1e7 / Q.TU, .05, r.met, r.gone); assert np.isfinite(r.R).all()
    def F(s, t):
        o = np.zeros(2); X.fnow(C.byref(s.r.p), C.c_double(t / Q.TU), s.n, *[a.ctypes.data_as(DP) for a in (s.r.R, s.r.m, s.r.TD, o)]); return o
    def D0(s, t): return float(np.interp(t / Q.TU, s.r.tt, s.r.TD))
    def energy(s, Rt, t):
        """motion and gravity of the calm charge inside Rt, gravity of ordinary matter that stands there included"""
        r = s.r; k = np.argsort(r.R, kind="stable"); k = k[(s.cf[k] > .5) & (r.R[k] < Rt)]; R, m = r.R[k], r.m[k]; q = np.cumsum(m) - .5 * m; w = float(np.interp(t / Q.TU, r.tt, r.Tw)); return .5 * float((m * (r.v[k] ** 2 + np.maximum(r.L2[k], 0) / R ** 2)).sum()), -Q.G * float((m * (q / R + w * r.p.Mb / (R + r.p.ah))).sum())
    def merge(s, t, x, Rlaw, control=False):
        """the page's merger at t"""
        r = s.r; Rt = Rlaw * math.sqrt(s.D0(Q.T0 * Q.TU) / s.D0(t)) if r.p.expand else Rlaw; K, U = s.energy(Rt, t); F0 = s.F(t); part = (1 - x ** 1.5 - (1 - x) ** 1.5) * abs(K + U + F0[0]); sett = (s.cf > .5) & (s.st > .5); F1 = F0
        if not control: s.st[sett & (s.rng.random(s.n) < x)] = 2.; C.c_int.in_dll(X, "NH").value = 2; F1 = s.F(t)
        kick = part + (0. if control else F0[0] - F1[0]); i = np.where(sett & (r.R < Rt))[0]; g = s.rng.normal(size=(3, len(i))); side = np.sqrt(np.maximum(r.L2[i], 0)) / r.R[i]; m = r.m[i]; A = .5 * (m * (g ** 2).sum(0)).sum(); B = (m * (r.v[i] * g[0] + side * g[1])).sum(); z = (-B + math.sqrt(B * B + 4 * A * kick)) / (2 * A)
        r.v[i] += z * g[0]; r.L2[i] = r.R[i] ** 2 * ((side + z * g[1]) ** 2 + (z * g[2]) ** 2); put(X, HEAT=num(X, "HEAT") - (F1[1] - F0[1])); return dict(kick=kick, part=part, width=z, E=K + U + F0[0], K=K, U=U, push0=F0[0], push1=F1[0], wall0=F0[1], wall1=F1[1], Rt=Rt, kicked=len(i), before=KE(s) - kick)
def KE(s): r = s.r; return .5 * float((r.m * (r.v ** 2 + np.maximum(r.L2, 0) / r.R ** 2)).sum())
def smooth(s, i, cosine=False):
    tc, dt = Q.REAL[i][2]; x = np.clip((s.tt * Q.TU - tc + dt / 2) / dt, 0, 1); s.Tw[:] = .5 * (1 - np.cos(np.pi * x)) if cosine else x * x * (3 - 2 * x)
def galaxy(foot, M, i, seed=1, nodes=5., cosine=False, merger=None, control=False, old=False, stop=None, **o):
    """one galaxy of the page; merger: (time in Gyr, x). old: GWP14's radii and gathering"""
    n2, n1, big = int(o.pop("nout", 120)), int(o.pop("nin", 1200)), o.pop("big", 5.); s, t = Q.grown(foot, M, "HUBBLE", Q.REAL[i], n1=n1, n2=n2, big=big, streams=True, j=.35, y0=.08, each=6, cdt=.1 * fine(nodes), fine=1.)
    if not old: smooth(s, i, cosine)
    if o.pop("gone", 0): s.p.rhob0 = 0.; s.p.xR = 1e30
    b = Body(s, nodes, seed, **o); Re = Q.edge(M, foot, .08); sr = view("sh_r", 8); sr[:] = [20., 30., 45., 60., 80., 100., Re, 1e4]; T0 = Q.T0 * Q.TU; put(X, SHT0=(T0 - 5) / Q.TU)
    rr = np.unique(np.concatenate([np.geomspace(2., Re, 40), [Re / 4, Re / 2]])) if old else np.append(np.geomspace(2., Re / 2, 10), Re); info = None; now = t; te = Q.T0 - 1. / Q.TU; stops = [(x, x / Q.TU) for x in np.arange(1., te * Q.TU, 1.)] + [(T0 - 1, te)]
    if merger: stops = sorted(stops + [(merger[0], merger[0] / Q.TU)])
    for x, u in stops:
        b.go(now, u); now = u
        if merger and x == merger[0]: info = b.merge(x, merger[1], Re, control)
    G_ = [s.sample(rr, now)[3]]
    for u in np.linspace(te, Q.T0, 26)[1:]: b.go(now, u); now = u; G_.append(s.sample(rr, now)[3])
    d = np.log10(np.mean(G_, 0) / (Q.A0[foot] * Q.law(Q.gb(M, rr) / Q.A0[foot]))); k = s.R < Re; tot = s.m[k].sum(); a1, a2 = [float(s.m[k & (b.cf > .5) & (b.st == z)].sum()) for z in (1, 2)]; j = int(np.argmax(np.abs(d)))
    return dict(on=bool((np.abs(d) <= .10).all()), worst=float(d[j]), at=float(rr[j]), R=Re, rr=rr.tolist(), d=d.tolist(), broken=float(s.m[k & (b.cf < .5)].sum() / tot), brokenall=float(s.m[b.cf < .5].sum()), small=min(a1, a2) / max(a1 + a2, 1e-9), settled=(a1 + a2) / float(tot), share=(view("sh_a", 8) / num(X, "SHW")).tolist(), steps=int(s.steps), merger=info, **{c: num(X, c) for c in COUNT})
def cluster(kind, foot, e, seed=1, nodes=3., **o):
    f0 = P.law; P.law = lambda x, _: law(x, **o)
    try: z = P.cluster(kind, foot, e, seed=seed, nodes=nodes)
    finally: P.law = f0
    r, m = W5.LAST["r"], W5.LAST["m"]; st = arr(NEW[0], "st_now", len(r)); return dict(z, settled=[float((m * (st > .5))[r < R].sum() / m[r < R].sum()) for R in z["Rs"]], **{c: num(NEW[0], c) for c in COUNT})
