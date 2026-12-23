"""GWP11 library: a push with a ceiling (FROZEN_CRITERIA.md da01753c52). GWP7's two C programs with their switch taken out: charge where the push's potential would pass y_c = YC s_c(t)^2 is free (no push made, none felt), all other is calm.
The split and the potential are solved on the nodes; the force is minus the slope of min(y, y_c). Nothing acts on the motion, so the plain steps of GWP5 are used. Everything else is GWP7's.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, re, subprocess, sys, ctypes as C; sys.dont_write_bytecode = True; HERE11 = os.path.dirname(os.path.abspath(__file__)); [sys.path.insert(0, os.path.join(HERE11, "..", k)) for k in ("GWP8_heavy_end", "GWP7_everything_on")]
import gwp7_lib as W7, numpy as np; W4, W3, W5, L, T, Q, FT, VS, fine, GG = W7.W4, W7.W3, W7.W5, W7.L, W7.T, W7.Q, W7.FT, W7.VS, W7.fine, W7.GG; ROOT = T.ROOT; BIG = ROOT + "/_external_data/gwp11"; [os.makedirs(BIG + k, exist_ok=True) for k in ("/cl", "/gal", "/heavy")]
END = "GWP11; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"; OWN = 1 / math.sqrt(2)
HEAD = r"""double YC = 1.5, ALLPUSH = 0; /* the ceiling over s_c^2; ALLPUSH 1 is the sabotage: free charge still makes push */
static double nC[NN], gX[NN][3], gH[NN], gHN = -1, FSH[NSH], TOP = 0, RFREE = 0; static int JC = 0; long SWEEPS = 0;
double *share_now(void) { return FSH; } double *node_y(void) { return nY; } double *node_all(void) { return nN; } double top_now(void) { return TOP; } double rfree_now(void) { return RFREE; }
static void grid_(void) { if (gHN == HN) return; gHN = HN; double R1 = RN0, f1 = exp(HN); for (int j = 0; j < NN; j++) { gH[j] = .5 * R1 * (f1 - 1); for (int k = 0; k < 3; k++) gX[j][k] = R1 + gH[j] + (k - 1) * .7745966692414834 * gH[j]; R1 *= f1; } }
#define CELL(j, Q_, a0, Gn, mean, PUSHOF, out) { double s_ = 0; for (int k_ = 0; k_ < 3; k_++) { double x_ = gX[j][k_], D = Gn * ((Q_) - (mean) * x_ * x_ * x_) / ((a0) * x_ * x_); s_ += (k_ == 1 ? 8. / 9 : 5. / 9) * (PUSHOF); } out = (a0) * s_ * gH[j]; }
/* potential at node J_ if the charge through its cell is q0_ and all charge further out is calm */
#define SWEEP(J_, q0_, a0, Gn, mean, PUSHOF, out) { double sum_ = 0, q1_ = (q0_), c0_ = nC[J_]; for (int j_ = (J_); j_ < NND - 1; j_++) { double e_; CELL(j_, q1_ + nC[j_] - c0_, a0, Gn, mean, PUSHOF, e_) sum_ += e_; } out = sum_; SWEEPS++; }
#define WHOLE(n, r, v, m, T2, c2, a0, Gn, mean, PUSHOF) { NND = (int)(log(1e6 / RN0) / HN) + 3; if (NND > NN) NND = NN; grid_(); for (int j = 0; j < NND; j++) nN[j] = 0; \
  for (int i = 0; i < n; i++) { double *w = PW[i]; int j = PJ[i] = place(r[i], w, PD[i]); for (int k = 0; k < 3; k++) nN[j + k] += m[i] * w[k]; } \
  { double s = 0; for (int j = 0; j < NND; j++) nC[j] = s += nN[j]; } \
  double yc_ = YC * (c2), yJ, yI = 0, sh_ = 1; int J = JC < NND - 1 ? JC : NND - 1; SWEEP(J, nN[J], a0, Gn, mean, PUSHOF, yJ) \
  if (yJ <= yc_) { while (J > 0) { SWEEP(J - 1, nN[J - 1], a0, Gn, mean, PUSHOF, yI) if (yI > yc_) break; J--; yJ = yI; } } else do { yI = yJ; J++; SWEEP(J, nN[J], a0, Gn, mean, PUSHOF, yJ) } while (yJ > yc_ && J < NND - 1); \
  JC = J; if (J > 0) { double lo = 0, hi = 1, fl = yJ - yc_, fh = yI - yc_; int sd = 0; for (int g = 0; g < 80; g++) { sh_ = (lo * fh - hi * fl) / (fh - fl); if (!(sh_ > lo && sh_ < hi)) sh_ = .5 * (lo + hi); double z; SWEEP(J - 1, sh_ * nN[J - 1], a0, Gn, mean, PUSHOF, z) z -= yc_; if (fabs(z) < 1e-11 * yc_ || hi - lo < 1e-14) break; if (z > 0) { hi = sh_; fh = z; if (sd == 1) fl *= .5; sd = 1; } else { lo = sh_; fl = z; if (sd == -1) fh *= .5; sd = -1; } } } \
  { double q = 0, s = 0; int P_ = J > 0 ? J - 1 : 0; for (int j = 0; j < NND; j++) { nF[j] = j >= J ? 1 : j == J - 1 ? sh_ : 0; nS[j] = nN[j] * nF[j]; } nY[NND - 1] = 0; for (int j = 0; j < NND - 1; j++) { q += nS[j]; double e_ = 0; if (j >= P_) CELL(j, ALLPUSH > 0 ? nC[j] : q, a0, Gn, mean, PUSHOF, e_) nU[j] = e_; } \
    for (int j = NND - 2; j >= 0; j--) nY[j] = nY[j + 1] + nU[j]; (void)s; TOP = nY[0] / yc_; RFREE = J > 0 ? RN0 * exp(HN * (J - 1)) : 0; } ACT = 0; \
  for (int i = 0; i < n; i++) { int j = PJ[i]; double *w = PW[i], *d = PD[i], p = 0, f = 0; for (int k = 0; k < 3; k++) { p -= nY[j + k] * d[k]; f += w[k] * nF[j + k]; } NPU[i] = p; FSH[i] = f; AL[i] = BE[i] = 0; } }
"""
CC = {"cluster": [("p->sc < 1e8 ? 1 / (1 + p8(sg[i] / SCT)) : 1", "FSH[i]"), ("if (p->sc < 1e8) E /= 1 + p8(sg[i] / SCT);", "E *= FSH[i];"), ("exp(-dt / p->tau / (1 + p8(sg[i] / SCT)))", "exp(-dt / p->tau * FSH[i])")],
      "galaxy": [("if (P->sc < 1e8) FAC = 1 / (1 + pow(SG[i] / SCT, 8));", "FAC = FSH[i];"), ("exp(-h / tau / (1 + pow(SG[i] / SCT, 8)))", "exp(-h / tau * FSH[i])"), ("if (P->sc < 1e8) stir(P, id, R, v, m, L2);", "")]}


def build(k):
    s = open(W7.BIG + "/gwp7_%s.c" % k).read(); a = s.index("#define WHOLE("); b = a
    while True:
        e = s.index("\n", b); b = e + 1
        if s[e - 1] != "\\": break
    s = W3.sub(s[:a] + HEAD + s[b:], CC[k]); left = [l for l in s.split("\n") if ("p8(" in l and "inline" not in l) or "SCT, 8" in l]; assert not left, left
    c, o = BIG + "/gwp11_%s.c" % k, BIG + "/gwp11_%s.dylib" % k
    if not (os.path.exists(o) and os.path.exists(c) and open(c).read() == s): p = str(os.getpid()); open(c + p + ".c", "w").write(s); subprocess.check_call(["clang", "-O3", *(["-ffast-math"] if k == "cluster" else []), "-shared", "-fPIC", "-o", o + p, c + p + ".c", "-lm"]); os.replace(o + p, o); os.replace(c + p + ".c", c)
    return C.CDLL(o)


NEW = build("cluster"), build("galaxy"); NEW[0].gwp_run.restype = C.c_long; NEW[1].slow.argtypes, NEW[1].slow.restype = W7.NEW[1].slow.argtypes, C.c_long; NEW[1].sg_now.restype = C.POINTER(C.c_double)
for x in NEW:
    x.sct_now.restype = C.c_double; x.books_reset.argtypes = [C.c_ulonglong]; x.th_now.restype = C.POINTER(C.c_int)
    for k in ("tr_now", "node_calm", "node_all", "node_y", "share_now"): getattr(x, k).restype = C.POINTER(C.c_double)
    for k in ("books_lost", "books_thrown", "books_pool", "top_now", "rfree_now"): getattr(x, k).restype = C.c_double
arr = lambda f, n: np.ctypeslib.as_array(f(), (n,)).copy()
def take(yc=1.5): W7.NEW = NEW; W7.use(NEW); [setattr(C.c_double.in_dll(x, "YC"), "value", float(yc)) for x in NEW]
def look(s, R_, x):
    """now: potential at the middle over y_c (1 = at the ceiling), radius of the free part, calm share of all charge inside R_"""
    n = len(s.R); f = arr(x.share_now, n); k = s.R <= R_; return [x.top_now(), x.rfree_now(), float((s.m * f)[k].sum() / max(s.m[k].sum(), 1e-9))]
Q.RH.update({3e11: 8 * 3 ** .3})
STEP = 1.                                                                    # share of the ordinary step, one number for every run and the check


def cluster(kind, foot, e, nodes=3., seed=1, tau=2., yc=1.5, sc=None):
    """a cluster or a group (group1: gas alone, group2: stars equal to gas)"""
    take(yc); c = NEW[0]; W7.put(c, HN=math.log(1 + nodes / 100), STP=2.); W7.start(c, 1., seed); o = W4.cluster(GG.body(int(kind[-1])) if kind.startswith("group") else kind, foot, e, "OWN", x=1., tau=tau, scale=2, step=.5 * fine(nodes) * STEP, sc=sc)
    r, m = W5.LAST["r"], W5.LAST["m"]; n = len(r); th = np.ctypeslib.as_array(c.th_now(), (n,)) > 0; i = r < 300.; f = arr(c.share_now, n); o.update(books=W7.books(c), in300=float(m[i & th].sum() / max(m[i].sum(), 1e-9)), rfree=c.rfree_now(), top=c.top_now(), calm300=float((m * f)[i].sum() / max(m[i].sum(), 1e-9))); return o


def galaxy(foot, M, i, nodes=5., seed=1, tau=2., yc=1.5, each=6, y0=.08, j=.35, sc=None, vtf=1.):
    """GWP7's galaxy(): the same body, history, supply and reading of the line"""
    take(yc); g_ = NEW[1]; W7.put(g_, HN=math.log(1 + nodes / 100), STP=2.); W4.fall(1); W7.start(g_, vtf, seed); s, t = Q.grown(foot, M, "HUBBLE", Q.REAL[i], streams=True, j=j, y0=y0, each=each, cdt=.1 * fine(nodes) * STEP); s.p.Ec, s.p.sc, s.p.form = 1e30, sc or OWN * VS[foot], 1; s.met, s.gone = np.zeros(len(s.R)), np.zeros(1); B, R_ = [], Q.edge(M, foot, y0)
    def go(ta, tb): s.steps += g_.slow(C.byref(s.p), ta, tb, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, tau / Q.TU, .05, s.met, s.gone); assert np.isfinite(s.R).all(); B.append([tb * Q.TU] + look(s, R_, g_))
    s.go = go; rr, R, S, tr = Q.follow(s, t, M, foot, y0, 1.); g = S[:, 3].mean(0); d = np.log10(g / (Q.A0[foot] * Q.law(Q.gb(M, rr) / Q.A0[foot]))); n = len(s.R); th = np.ctypeslib.as_array(g_.th_now(), (n,)) > 0; k = s.R <= R; y, w, a = L.on_law(rr, R, d)
    return dict(on=y, worst=w, at=a, R=R, rr=rr.tolist(), d=d.tolist(), g=g.tolist(), band=B, books=W7.books(g_), inR=float(s.m[k & th].sum() / max(s.m[k].sum(), 1e-9)), steps=int(s.steps))


_l = ROOT + "/closure_2026_12_22/LDR1_weighed_ladder/"; _m, _h = json.load(open(_l + "ldr1.json"))["lone by star mass"], json.load(open(_l + "tmp/a4_2650/rival.json"))
HB = {f: _m[f]["H"] for f in FT}; LM = _m["lm"]; MB = {f: [h * 10 ** l for h, l in zip(HB[f], LM)] for f in FT}; COLD = [10 ** v["halo"] * 5.41 / 6.41 for v in _h]; NSIM = {f: [v["N"][i] for v in _h] for i, f in enumerate(FT)}
SUP, WS = (.45, 1., 2.24), (1 / 6, 2 / 3, 1 / 6); HIST = ((.5, (1.5, .3)), (.5, (3., 1.5)), (1., (1.5, .3)), (1., (3., 1.5))); RW = np.geomspace(2., 3000., 64)
for f in FT: Q.RH.update({M: 8 * (M / 1e11) ** .3 for M in MB[f]})          # half-mass radius, kpc


def heavy(f, b, s, h, tau=2., seed=1, nodes=5., yc=1.5, y0=.08):
    """GWP10's heavy(): a galaxy of one of LDR1's bins with the supply counts give: dex above the law from 2 to 60 kpc and to R (last 1 Gyr), and to 3000 kpc (last 0.5 Gyr). Inner wall 1 kpc in the three heavy bins, as there"""
    take(yc); g_ = NEW[1]; M, W = MB[f][b], COLD[b] * SUP[s] / MB[f][b]; assert M in Q.RH; W7.put(g_, HN=math.log(1 + nodes / 100), STP=2.); W4.fall(1); W7.start(g_, 1., seed)
    r, t = Q.grown(f, M, "HUBBLE", (W, *HIST[h]), streams=True, j=.35, y0=y0, each=6, cdt=.1 * fine(nodes) * STEP); r.p.Ec, r.p.sc, r.p.form = 1e30, OWN * VS[f], 1; r.met, r.gone = np.zeros(len(r.R)), np.zeros(1); B, R_ = [], Q.edge(M, f, y0)
    if b > 2: r.p.rmin = 1.
    def go(ta, tb): r.steps += g_.slow(C.byref(r.p), ta, tb, r.R, r.v, r.m, r.reg, r.TD, r.Tw, r.E, r.L2, r.j, tau / Q.TU, .05, r.met, r.gone); assert np.isfinite(r.R).all(); B.append([tb * Q.TU] + look(r, R_, g_))
    te = Q.T0 - 1 / Q.TU; r60, rR = np.geomspace(2., 60., 40), np.geomspace(2., R_, 40)
    for tt in np.append(np.arange(1., te * Q.TU, 1.) / Q.TU, te): go(t, tt); t = tt
    S = [[r.sample(u, t)[3] for u in (r60, rR, RW)]]
    for tt in np.linspace(te, Q.T0, 27)[1:]: go(t, tt); t = tt; S.append([r.sample(u, t)[3] for u in (r60, rR, RW)])
    dex = lambda u, g: np.log10(g / (Q.A0[f] * Q.law(Q.gb(M, u) / Q.A0[f]))); a, c, d = dex(r60, np.mean([v[0] for v in S], 0)), dex(rR, np.mean([v[1] for v in S], 0)), dex(RW, np.mean([v[2] for v in S[13:]], 0))
    i = int(np.abs(a).argmax()); k = r.R <= R_; th = np.ctypeslib.as_array(g_.th_now(), (len(r.R),)) > 0
    return dict(M=M, X=W, R=R_, on=bool(np.abs(a).max() <= .10), worst=float(a[i]), at=float(r60[i]), d60=a.tolist(), dR=c.tolist(), d=d.tolist(), band=B, books=W7.books(g_), inR=float(r.m[k & th].sum() / max(r.m[k].sum(), 1e-9)), own=float(r.m[k].sum() / M))
