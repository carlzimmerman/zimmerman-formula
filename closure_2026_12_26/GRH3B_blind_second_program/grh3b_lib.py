"""GRH3B library: GRH3's law (a slow touch settles; loose charge feels every push, settled charge its own halo's and the wall) laid on GWP14's two programs. Every replaced line is found exactly once (or the number of times given).
BW: depth number b of the wall; RESTC: share of the circular speed below which charge does not break (0: off); SETTLE 0: nobody settles; WMEAN 1: the cosmic mean is taken off D_k; NOSP 1: charge that still spreads does not touch charge that still spreads.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", "..")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_23", "GWP14_drag_and_breaking"))
import gwp14_lib as W
from gwp14_lib import *
OLD14 = NEW  # GWP14's own two programs, untouched
HERE = os.path.dirname(os.path.abspath(__file__))
BIG = os.path.join(ROOT, "_external_data", "grh3b"); [os.makedirs(BIG + x, exist_ok=True) for x in ("/cl", "/gal")]
END = "GRH3B; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."
B0, REST6 = .0752, 1 / 6.
RAD_S = (20., 30., 45., 60., 80., 100.)
Q.RH[6.6e10] = 8 * .66 ** .3

STATE = r"""
/* GRH3: ST 1 settled, 0 loose. WI: depth of the wall at the charge. DK: change of ST in this step. VC2: G M_total(<r) / r. */
double BW = 0, RESTC = 0, SETTLE = 1, WMEAN = 0, NOSP = 0, STBORN = 0, WD0 = 1, NSET = 0, SHEAT = 0, NSTAY = 0, NPOOR = 0, NPAID = 0, SHT0 = 1e30, SHW = 0; static double SHR[8], SHA[8];
static double ST[NSH], WI[NSH], WB_[NSH], DK[NSH], VC2[NSH], nK[NN], nW[NN];
double *st_now(void) { return ST; } double *w_now(void) { return WI; } double *node_k(void) { return nK; } double *sh_r(void) { return SHR; } double *sh_a(void) { return SHA; }
void grh_reset(void) { NSET = SHEAT = NSTAY = NPOOR = NPAID = SHW = 0; memset(ST, 0, sizeof ST); memset(WI, 0, sizeof WI); memset(DK, 0, sizeof DK); memset(VC2, 0, sizeof VC2); memset(nW, 0, sizeof nW); memset(SHA, 0, sizeof SHA); }
static inline double dS_(double D) { double t = 2 * D / WD0 - 1; return t > 0 && t < 1 ? 12 * t * (1 - t) / WD0 : 0; }
static inline double ddS_(double D) { double t = 2 * D / WD0 - 1; return t > 0 && t < 1 ? 24 * fabs(1 - 2 * t) / (WD0 * WD0) : 0; }
"""
def meet(s):
    s = rep(s, "if (!ca_ && !cd_) continue;", "if (!ca_ && !cd_) continue; if (NOSP > .5 && SPR[a_] && SPR[d_]) continue;")
    s = rep(s, "DF[i] = 0; YB[i] = YI[i];", "DF[i] = 0; DK[i] = 0; WB_[i] = WI[i]; YB[i] = YI[i];")
    s = rep(s, "if (!(ca_ && cd_) && !(CHAIN > .5 && br_)) continue; \\", r"""if (!(ca_ && cd_) && !(CHAIN > .5 && br_)) continue; \
      int ba_ = ca_, bd_ = cd_; double cost_ = 0, ya_ = YI[a_] - ST[a_] * WI[a_], yd_ = YI[d_] - ST[d_] * WI[d_]; \
      if (br_) { if (RESTC > 0) { if (ba_ && v[a_] * v[a_] + ta_ * ta_ <= RESTC * RESTC * VC2[a_]) { ba_ = 0; NSTAY += m[a_]; } if (bd_ && v[d_] * v[d_] + td_ * td_ <= RESTC * RESTC * VC2[d_]) { bd_ = 0; NSTAY += m[a_]; } } \
        double have_ = .25 * w2_; if (ba_ && ya_ < 0) { if (-ya_ <= have_) { cost_ -= ya_; have_ += ya_; } else { ba_ = 0; NPOOR += m[a_]; } } if (bd_ && yd_ < 0) { if (-yd_ <= have_) { cost_ -= yd_; have_ += yd_; } else { bd_ = 0; NPOOR += m[a_]; } } \
        if (!ba_ && !bd_) continue; NPAID += m[a_] * cost_; } """ + "\\")
    s = rep(s, "double y_ = (ca_ ? YI[a_] : 0) + (cd_ ? YI[d_] : 0); p2_ = w2_ + 4 * y_ * FREES; GAIN += m[a_] * y_; HEAT += m[a_] * y_ * (1 - FREES) * BOOK;",
            "double y_ = (ba_ ? ya_ : 0) + (bd_ ? yd_ : 0); p2_ = w2_ + 4 * y_ * FREES - 4 * cost_; if (p2_ < 0) p2_ = 0; GAIN += m[a_] * y_; HEAT += m[a_] * (y_ + cost_) * (1 - FREES) * BOOK;")
    s = rep(s, "if (!br_) WARM[i] += .125 * (w2_ - p2_); else if (CF[i] > .5) { CF[i] = 0;",
            "if (!br_) { WARM[i] += .125 * (w2_ - p2_); if (SETTLE > .5 && ST[i] < .5) { ST[i] = 1; DK[i] += 1; NSET += m[i]; HEAT += m[i] * WI[i]; SHEAT += m[i] * WI[i]; WARM[i] += WI[i]; } } else if (z_ ? bd_ : ba_) { DK[i] -= ST[i]; ST[i] = 0; CF[i] = 0;")
    return rep(s, "int i = id[s_]; if (DF[i] != 0) { double k_", "int i = id[s_]; if (DK[i] != 0) { double c_ = .5 * m[i] * DK[i] * (WI[i] - WB_[i]); HEAT += c_; SHEAT += c_; } if (DF[i] != 0) { double k_")
def whole(s):
    s = rep(s, "double FREE = 0, FAST = 0,", STATE + "double FREE = 0, FAST = 0,")
    s = rep(s, "nT[j] = nC[j] = 0; \\", "nT[j] = nC[j] = nK[j] = 0; \\")
    s = rep(s, "nC[j + k] += g * CF[i]; } }", "nC[j + k] += g * CF[i]; nK[j + k] += g * CF[i] * ST[i]; } }")
    s = rep(s, "double Qs = 0, R1 = RN0, f1 = exp(HN); static double nI[NN];", "double Qs = 0, Ks = 0, R1 = RN0, f1 = exp(HN); static double nI[NN], nV[NN];")
    s = rep(s, "Qs += nS[j]; double h2 = .5 * R1 * (f1 - 1), rm = R1 + h2, s = 0;", "Qs += nS[j]; Ks += nK[j]; double h2 = .5 * R1 * (f1 - 1), rm = R1 + h2, s = 0, sw = 0;")
    s = rep(s, "s += (k ? 5. / 9 : 8. / 9) * (PUSHOF); } nI[j] = a0 * s * h2;", "s += (k ? 5. / 9 : 8. / 9) * (PUSHOF); if (BW > 0 && Ks > 0) sw += (k ? 5. / 9 : 8. / 9) * dS_(Gn * (Ks - WMEAN * (mean) * x * x * x) / (a0 * x * x)); } nI[j] = a0 * s * h2; nV[j] = a0 * BW * sw * h2;")
    s = rep(s, "nY[NND - 1] = 0; ACT = 0;", "nY[NND - 1] = 0; nW[NND - 1] = 0; if (BW > 0) for (int j = NND - 2; j >= 0; j--) nW[j] = nW[j + 1] + nV[j]; ACT = 0;")
    return rep(s, "NPU[i] = p; AL[i] = al;", "if (BW > 0) { double wi_ = 0, pw_ = 0; for (int k = 0; k < 3; k++) { wi_ += w[k] * nW[j + k]; pw_ += nW[j + k] * d[k]; } WI[i] = wi_; p += CF[i] * ST[i] * pw_; } NPU[i] = p; AL[i] = al;")
SHARE = r"""
    if (t > SHT0) { double c0 = 0, l0 = 0; int k = 0, z = 0; for (; z < 8; z++) { while (k < n && R[id[k]] < SHR[z]) { i = id[k++]; c0 += m[i] * CF[i]; l0 += m[i] * CF[i] * (1 - ST[i]); } SHA[z] += h * (c0 > 0 ? l0 / c0 : 0); } SHW += h; }
"""
c14 = P.change
def change(name, s):
    s = whole(c14(name, s))
    if name == "gwp_galaxy.c":
        s = rep(s, "double D0 = tab(TD, P, t), w = tab(Tw, P, t), rho = mean_c(P, t), at = P->spread ? cbrt(a3_of(P, t)) : 1, c = 0, cq = 0,", "double D0 = tab(TD, P, t), w = tab(Tw, P, t), rho = mean_c(P, t), at = P->spread ? cbrt(a3_of(P, t)) : 1, c = 0, cs_ = 0, cq = 0,")
        s = rep(s, "CF[j] = BORN; CF0 = 0;", "{ CF[j] = BORN; ST[j] = STBORN; } CF0 = 0;")
        s = rep(s, "om = 0, dE_; WHOLE(n,", "om = 0, dE_; WD0 = D0; WHOLE(n,")
        s = rep(s, "dE_; SCT = QZ == 0", "dE_; WD0 = D0; SCT = QZ == 0")
        s = rep(s, "ac[i] += NPU[i] - P->a0 * E[i]; if", "VC2[i] = R[i] * (P->a0 * E[i] + P->lam * R[i] - ac[i]); if (BW > 0 && ST[i] > .5) { double D_ = P->G * (cs_ + .5 * m[i] - WMEAN * 4 * M_PI / 3 * rho * R[i] * R[i] * R[i]) / (P->a0 * R[i] * R[i]); o += P->a0 * BW * ddS_(D_) * 2 * fabs(D_) / R[i]; cs_ += m[i]; } ac[i] += NPU[i] - P->a0 * E[i]; if")
        return rep(s, "for (i = 0; i < n; i++) ac[i] += NPU[i] - A1_[i];\n    KEEP(", "for (i = 0; i < n; i++) ac[i] += NPU[i] - A1_[i];" + SHARE + "    KEEP(")
    s = rep(s, "CF[j] = BORN; CF0 = 0;", "{ CF[j] = BORN; ST[j] = STBORN; } CF0 = 0;")
    s = rep(s, "D0_ = D0; mean_ = mean; WHOLE(", "D0_ = D0; WD0 = D0; mean_ = mean; WHOLE(")
    return rep(s, "Mi[i] = M;", "Mi[i] = M; VC2[i] = G * M / x;")
P.change, P.MEET, P.BIG = change, meet(P.MEET), BIG
NEW = P.build("gwp_cluster.c", "cl_grh3b.dylib", ["-ffast-math"]), P.build("gwp_galaxy.c", "gal_grh3b.dylib", [])
NEW[0].gwp_run.restype = C.c_long; NEW[1].slow.argtypes, NEW[1].slow.restype = OLD14[1].slow.argtypes, C.c_long; NEW[1].sg_now.restype = C.POINTER(C.c_double)
for x in NEW:
    x.sct_now.restype = C.c_double; x.books_reset.argtypes = [C.c_ulonglong]; x.th_now.restype = C.POINTER(C.c_int)
    for k in ("tr_now", "node_calm", "node_y", "node_q", "node_n", "al_now", "y_now", "cf_now", "wmx", "warm", "rbr", "st_now", "w_now", "node_k", "sh_r", "sh_a"): getattr(x, k).restype = C.POINTER(C.c_double)
    for k in ("books_lost", "books_thrown", "books_pool"): getattr(x, k).restype = C.c_double
def use(p): P.NEW = S.NEW = p; return p
use(NEW)
LAW = dict(k=75., wb=900., graze=.15)
def grh(x, b=B0, rest=REST6, settle=1., wmean=0., nosp=0., stborn=0.):
    put(x, BW=float(b), RESTC=float(rest), SETTLE=float(settle), WMEAN=float(wmean), NOSP=float(nosp), STBORN=float(stborn), SHT0=1e30); x.grh_reset()
KG = ("b", "rest", "settle", "wmean", "nosp", "stborn")
def note(x): return {k.lower(): num(x, k) for k in ("NSET", "SHEAT", "NSTAY", "NPOOR", "NPAID")}
def gal(foot, M, i, seed=1, **o):
    """one galaxy: GWP14's galaxy() with GRH3's law, and the share of the push that is left, mean over the last 5 Gyr"""
    use(NEW); x = NEW[1]; grh(x, **{k: o.pop(k) for k in KG if k in o}); Re = Q.edge(M, foot, .08); sr = np.ctypeslib.as_array(x.sh_r(), (8,)); sr[:] = list(RAD_S) + [Re, 1e4]; put(x, SHT0=Q.T0 - 5 / Q.TU)
    z = W.galaxy(foot, M, i, seed=seed, equal=1, **{**LAW, **o}); w = num(x, "SHW")
    return dict(z, Sr=sr.tolist(), share=(arr(x, "sh_a", 8) / w).tolist(), span=w * Q.TU, **note(x))
def clu(kind, foot, e, seed=1, **o):
    use(NEW); x = NEW[0]; grh(x, **{k: o.pop(k) for k in KG if k in o}); z = W.cluster(kind, foot, e, seed=seed, **{**LAW, **o}); r, m = W5.LAST["r"], W5.LAST["m"]; st, cf = arr(x, "st_now", len(r)), arr(x, "cf_now", len(r))
    return dict(z, settled=[float((m * st)[r < R].sum() / m[r < R].sum()) for R in z["Rs"]], **note(x))
