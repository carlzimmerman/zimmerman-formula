"""GWP10 library: GWP7's program (whole action and exchange) with the straight switch F(q) = 1 - q/s_c^2, 0 above s_c (FROZEN_CRITERIA.md 15d761fa12). The switch's lines of GWP7's two C programs are replaced, each found exactly once; nothing else changes.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, subprocess, sys, ctypes as C; sys.dont_write_bytecode = True; HERE10 = os.path.dirname(os.path.abspath(__file__)); [sys.path.insert(0, os.path.join(HERE10, "..", k)) for k in ("GWP8_heavy_end", "GWP7_everything_on")]
import gwp7_lib as W7, numpy as np; W4, W3, W5, L, T, Q, FT, VS, fine, GG = W7.W4, W7.W3, W7.W5, W7.L, W7.T, W7.Q, W7.FT, W7.VS, W7.fine, W7.GG; ROOT = T.ROOT; BIG = ROOT + "/_external_data/gwp10"; [os.makedirs(BIG + k, exist_ok=True) for k in ("/cl", "/gal", "/heavy")]
END = "GWP10; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"; OWN = 1 / math.sqrt(2)
FS = "static inline double FS_(double x) { double z = x * x; return z < 1 ? 1 - z : 0; }\n"  # x = random speed over s_c
CH = [("double x = q / (c2), x3 = x * x * x; nF[j] = 1 / (1 + x3 * x); nG[j] = -4 * x3 / (c2) * nF[j] * nF[j];", "double x = q / (c2); nF[j] = x < 1 ? 1 - x : 0; nG[j] = x < 1 ? -1 / (c2) : 0;"), ("double HN = .04879016416943201", FS + "double HN = .04879016416943201")]
CC = {"cluster": CH + [("p->sc < 1e8 ? 1 / (1 + p8(sg[i] / SCT)) : 1", "p->sc < 1e8 ? FS_(sg[i] / SCT) : 1"), ("E /= 1 + p8(sg[i] / SCT)", "E *= FS_(sg[i] / SCT)"), ("exp(-dt / p->tau / (1 + p8(sg[i] / SCT)))", "exp(-dt / p->tau * FS_(sg[i] / SCT))")],
      "galaxy": CH + [("FAC = 1 / (1 + pow(SG[i] / SCT, 8))", "FAC = FS_(SG[i] / SCT)"), ("exp(-h / tau / (1 + pow(SG[i] / SCT, 8)))", "exp(-h / tau * FS_(SG[i] / SCT))")]}
# amendment A1: the loss works against the real speed, dr/dt = p (1 + AL) - BE, and what is handed on or paid is the whole energy, the push field's part included
A1 = [("c = .5 * m[i] * (w * w + l2 - v[i] * v[i] - (SIDE2)); \\", "c = .5 * m[i] * (w * w + l2 - v[i] * v[i] - (SIDE2)) * (1 + AL[i]) - m[i] * BE[i] * (w - v[i]); \\")]
CC["cluster"] = [x if x[1] != "exp(-dt / p->tau * FS_(sg[i] / SCT))" else (x[0], "exp(-dt / p->tau * FS_(sg[i] / SCT) * (1 + AL[i]))") for x in CC["cluster"]] + A1 + [("DE[s] = .5 * m[i] * (v[i] * v[i] - w * w);", "DE[s] = .5 * m[i] * (v[i] * v[i] - w * w) * (1 + AL[i]) - m[i] * BE[i] * (v[i] - w);"), ("DE[s] += .5 * m[i] * L[i] * L[i] * (1 - fi * fi) / (r[i] * r[i]);", "DE[s] += .5 * m[i] * L[i] * L[i] * (1 - fi * fi) / (r[i] * r[i]) * (1 + AL[i]);")]
CC["galaxy"] = [x if x[1] != "exp(-h / tau * FS_(SG[i] / SCT))" else (x[0], "exp(-h / tau * FS_(SG[i] / SCT) * (1 + AL[i]))") for x in CC["galaxy"]] + A1 + [("DE[k] = .5 * m[i] * (v[i] * v[i] - u * u);", "DE[k] = .5 * m[i] * (v[i] * v[i] - u * u) * (1 + AL[i]) - m[i] * BE[i] * (v[i] - u);"), ("double d2 = .5 * m[i] * L2[i] * (1 - fi * fi) / (R[i] * R[i]);", "double d2 = .5 * m[i] * L2[i] * (1 - fi * fi) / (R[i] * R[i]) * (1 + AL[i]);")]


def build(k, back=False):
    """back: the new program with the old switch put back (known answer (a))"""
    s = W3.sub(open(W7.BIG + "/gwp7_%s.c" % k).read(), CC[k]); left = [l for l in s.split("\n") if ("p8(" in l and "inline" not in l) or "SCT, 8" in l]; assert not left, left
    if back: s = W3.sub(s, [(b, a) for a, b in CC[k][:1] + CC[k][2:]])
    n = BIG + "/gwp10_%s%s" % (k, "_old" if back else ""); c, o = n + ".c", n + ".dylib"
    if not (os.path.exists(o) and os.path.exists(c) and open(c).read() == s): p = str(os.getpid()); open(c + p + ".c", "w").write(s); subprocess.check_call(["clang", "-O3", *(["-ffast-math"] if k == "cluster" else []), "-shared", "-fPIC", "-o", o + p, c + p + ".c", "-lm"]); os.replace(o + p, o); os.replace(c + p + ".c", c)
    return C.CDLL(o)


def dress(p):
    p[0].gwp_run.restype = C.c_long; p[1].slow.argtypes, p[1].slow.restype = W7.NEW[1].slow.argtypes, C.c_long; p[1].sg_now.restype = C.POINTER(C.c_double)
    for x in p:
        x.sct_now.restype = C.c_double; x.books_reset.argtypes = [C.c_ulonglong]; x.th_now.restype = C.POINTER(C.c_int); x.tr_now.restype = C.POINTER(C.c_double); x.node_calm.restype = C.POINTER(C.c_double)
        for k in ("books_lost", "books_thrown", "books_pool"): getattr(x, k).restype = C.c_double
    return p


NEW, OLD = (dress((build("cluster", b), build("galaxy", b))) for b in (False, True)); SEVEN = W7.NEW
def take(p=None): W7.NEW = p or NEW; W7.use(W7.NEW)
def galaxy(*a, **k): take(k.pop("prog", None)); return W7.galaxy(*a, **k)
def cluster(*a, **k): take(k.pop("prog", None)); return W7.cluster(*a, **k)


_l = ROOT + "/closure_2026_12_22/LDR1_weighed_ladder/"; _m, _h = json.load(open(_l + "ldr1.json"))["lone by star mass"], json.load(open(_l + "tmp/a4_2650/rival.json"))
HB = {f: _m[f]["H"] for f in FT}; LM = _m["lm"]; MB = {f: [h * 10 ** l for h, l in zip(HB[f], LM)] for f in FT}; COLD = [10 ** v["halo"] * 5.41 / 6.41 for v in _h]; NSIM = {f: [v["N"][i] for v in _h] for i, f in enumerate(FT)}
SUP, WS = (.45, 1., 2.24), (1 / 6, 2 / 3, 1 / 6); HIST = ((.5, (1.5, .3)), (.5, (3., 1.5)), (1., (1.5, .3)), (1., (3., 1.5))); RW = np.geomspace(2., 3000., 64)
for f in FT: Q.RH.update({M: 8 * (M / 1e11) ** .3 for M in MB[f]})  # half-mass radius, kpc


def heavy(f, b, s, h, x=OWN, tau=2., vtf=1., seed=1, nodes=5., push=True, y0=.08):
    """a galaxy of one of LDR1's bins with the supply counts give: dex above the law from 2 to 60 kpc and to R (last 1 Gyr), and to 3000 kpc (last 0.5 Gyr). Inner wall 0.02 kpc as in GWP7; 1 kpc in the three heavy bins and without push (departure D2)"""
    take(); g_ = NEW[1]; M, W = MB[f][b], COLD[b] * SUP[s] / MB[f][b]; assert M in Q.RH; W7.put(g_, HN=math.log(1 + nodes / 100), STP=6 / fine(nodes)); W4.fall(1); W7.start(g_, vtf, seed)
    r, t = Q.grown(f, M, "HUBBLE", (W, *HIST[h]), streams=True, j=.35, y0=y0, each=6, cdt=.1 * fine(nodes)); r.p.Ec, r.p.sc, r.p.form = 1e30, x * VS[f], 1; r.met, r.gone = np.zeros(len(r.R)), np.zeros(1); B, R_ = [], Q.edge(M, f, y0)
    if not push: r.p.push, tau = 0., 1e12
    if b > 2 or not push: r.p.rmin = 1.
    def go(ta, tb): r.steps += g_.slow(C.byref(r.p), ta, tb, r.R, r.v, r.m, r.reg, r.TD, r.Tw, r.E, r.L2, r.j, tau / Q.TU, .05, r.met, r.gone); assert np.isfinite(r.R).all(); B.append([tb * Q.TU] + (W4.band(r, R_) if push else []))
    te = Q.T0 - 1 / Q.TU; r60, rR = np.geomspace(2., 60., 40), np.geomspace(2., R_, 40)
    for tt in np.append(np.arange(1., te * Q.TU, 1.) / Q.TU, te): go(t, tt); t = tt
    S = [[r.sample(u, t)[3] for u in (r60, rR, RW)]]
    for tt in np.linspace(te, Q.T0, 27)[1:]: go(t, tt); t = tt; S.append([r.sample(u, t)[3] for u in (r60, rR, RW)])
    dex = lambda u, g: np.log10(g / (Q.A0[f] * Q.law(Q.gb(M, u) / Q.A0[f]))); a, c, d = dex(r60, np.mean([v[0] for v in S], 0)), dex(rR, np.mean([v[1] for v in S], 0)), dex(RW, np.mean([v[2] for v in S[13:]], 0))
    i = int(np.abs(a).argmax()); k = r.R <= R_; th = np.ctypeslib.as_array(g_.th_now(), (len(r.R),)) > 0
    return dict(M=M, X=W, R=R_, on=bool(np.abs(a).max() <= .10), worst=float(a[i]), at=float(r60[i]), d60=a.tolist(), dR=c.tolist(), d=d.tolist(), band=B, books=W7.books(g_), inR=float(r.m[k & th].sum() / max(r.m[k].sum(), 1e-9)), own=float(r.m[k].sum() / M))
