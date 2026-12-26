"""PLG1: no push on the cold part. Does the law of galaxies still come out by itself, and with which a0? Rules: FROZEN_CRITERIA.md
  python3 -B -W ignore plg1.py check     known answers, no word of the lane
  python3 -B -W ignore plg1.py real      part A: a0 from bent light alone, its error, the four lines, the sabotage
  python3 -B -W ignore plg1.py rows      part A again under each row
  python3 -B -W ignore plg1.py sims      part B: four universes with ordinary gravity and no law
Light: plg1_light.npz (sums per survey, class, ring, patch). Discs: LSP1's 5,611. SPARC: Lelli et al. 2016. No turning speed enters a forecast.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "cold" means cold dark energy, never a particle.
PLG1_LIGHT=_old, _new or _both in front: addendum A1, the light of WLS1's table (plg1_more_light.py)"""
import os, sys, json, math; sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np, pandas as pd; from scipy.special import i0e, i1e, k0e, k1e; from scipy.optimize import minimize; np.seterr(all="ignore")
H = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(os.path.dirname(H)); E_ = os.path.join(TOP, "_external_data"); G = 4.30091e-6; AU = 3.0856775814913673e13          # a0 in m/s^2 times AU = (km/s)^2 per kpc
A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); RHO = 136.; FB = 5.41; EF = np.array([9.6, 9.9, 10.2, 10.4, 10.6, 10.9, 11.2]); UMOFF = .04; GSH = (-.062, .019); OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def save(n, R): n += SET; json.dump(R, open(os.path.join(H, n + ".json"), "w"), indent=1, default=float); open(os.path.join(H, n + ".out"), "w").write("\n".join(OUT) + "\nInformation only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n")
m_ = lambda x: np.log1p(x) - x / (1 + x)
# ---------------------------------------------------------------- light
SET = os.environ.get("PLG1_LIGHT", ""); Z = np.load(os.path.join(H, f"plg1_light{SET}.npz")); RM = Z["RM"]; NR = 10; LM = Z["lm"]; LG = np.arange(9.5, 14.501, .01); ring = lambda y: y.reshape(y.shape[:-1] + (NR, 2)).mean(-1); STAR = ring((1 / (np.pi * RM ** 2) / 1e6)[None])[0]
def cmr(lM, dc=0.): return 10 ** (.905 - .101 * (lM - 12 + np.log10(.7)) + dc)      # concentration of simulated halos, Dutton and Maccio 2014, today
def r200(M): return (M / (4 / 3 * np.pi * 200 * RHO)) ** (1 / 3)
def nfwlight(M, c):
    """excess surface density of an NFW halo at RM (kpc), Msun/pc^2"""
    rs = r200(M) / c; x = RM[None] / rs[:, None]; s = np.sqrt(np.abs(1 - x * x) + 1e-12); f = np.where(x < 1, np.arccosh(np.maximum(1 / x, 1)) / s, np.arccos(np.minimum(1 / x, 1)) / s); sg = 2 * (1 - f) / (x * x - 1 + 1e-12); mb = 4 * (np.log(x / 2) + f) / x ** 2; return (M / (4 * np.pi * rs ** 2 * m_(c)))[:, None] * (mb - sg) / 1e6
_T = {}
def table(dc):
    if dc not in _T: _T[dc] = ring(nfwlight(10 ** LG, cmr(LG, dc)))
    return _T[dc]
def signal(leave=None, src=None):
    """excess surface density and weight per survey, class, ring; leave = (survey, patch) taken out"""
    q = {k: (src or Z)[k].copy() for k in ("S0", "S2", "R0", "R2")}
    if leave is not None:
        for k in q: q[k][leave[0], ..., leave[1]] = 0
    s = {k: v.sum(-1) for k, v in q.items()}; return s["S0"] / s["S2"] - s["R0"] / s["R2"], s["S2"]
D0, W0 = signal(); _p = Z["S0"] / Z["S2"] - (Z["R0"].sum(-1) / Z["R2"].sum(-1))[..., None]; KV = np.array([np.mean([(Z["S2"][n, i, r] * (_p[n, i, r] - D0[n, i, r]) ** 2).sum() / 19 for i in range(6) for r in range(2, 7)]) for n in (0, 1)])      # variance = KV / weight, from the patches
def heavy(D, W, o):
    """log halo mass of each class by least squares, its error, the smallest chi-square, and the whole chi-square curve"""
    a, b = o["rings"]; T = table(o["dc"])[:, a:b]; w = np.stack([W[n, :, a:b] / KV[n] * (n in o["skies"]) for n in (0, 1)]); lm, el, c2, cv = np.empty(6), np.empty(6), np.empty(6), np.empty((6, len(LG)))
    for i in range(6):
        y = D[:, i, a:b] - 10 ** MB(LM[i]) * STAR[a:b]; c = (w[:, i, None] * (y[:, None] - T[None]) ** 2).sum((0, 2)); j = int(np.clip(np.argmin(c), 1, len(c) - 2)); p = np.polyfit(LG[j - 1:j + 2] - LG[j], c[j - 1:j + 2], 2); lm[i] = LG[j] - np.clip(p[1] / 2 / p[0], -.01, .01); c2[i] = c.min(); u = np.flatnonzero(c < c.min() + 1); el[i] = max((LG[u[-1]] - LG[u[0]]) / 2, .02); cv[i] = c
    return lm, el, c2, cv
def line(lm, el, cv):
    """the straight line that fits the light of all six classes at once: their chi-square curves added (D1: through six points weighted by their own errors it came out biased on made-up skies)"""
    x = LM - 10.4; f = lambda q: sum(np.interp(q[0] + q[1] * x[i], LG, cv[i]) for i in range(6)); q = np.polyfit(x, np.clip(lm, 10.5, 13.5), 1, w=1 / np.maximum(el, .05)); r = minimize(f, [q[1], q[0]], method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-4, initial_simplex=[[q[1], q[0]], [q[1] + .1, q[0]], [q[1], q[0] + .3]])); return r.x[0], r.x[1]
# ---------------------------------------------------------------- discs
def disc(r, M, h): y = r / 2 / h; return 2 * G * M / h * y * y * (i0e(y) * k0e(y) - i1e(y) * k1e(y))
S = pd.read_pickle(os.path.join(E_, "lsp1", "spinners.pkl")); RAD = (S.kind == "radio").values; B = np.where(RAD, 1.10 * 10 ** (.506 * S.lmhi.fillna(9).values - 3.293) / 2, S.rk.fillna(5).values); LV = np.where(RAD, S.lv, S.lvo); LMD, LMS = S.lmd.values, S.lms.values; MBD = S.mb.values; CL = np.digitize(LMD, EF) - 1; CL[(LMD < EF[0]) | (LMD >= EF[-1])] = -1
_q = [np.polyfit(LMD[k & (LMD > 9.4)] - 10.4, MBD[k & (LMD > 9.4)], 2) for k in (RAD, ~RAD)]
def MB(lm): return np.mean([np.polyval(q, np.asarray(lm) - 10.4) for q in _q], 0)      # log ordinary mass of a lens of that star mass: the discs' own
def own(dms=0., light=False):
    """square of the speed that a disc's own stars and gas give at its ring, (km/s)^2"""
    m = (LMD if light else LMS) + dms; return np.where(RAD, G * (1.12 * 10 ** m + 1.28 * 1.33 * 10 ** S.lmhi.fillna(9).values) / B, disc(B, 10 ** m, S.h.fillna(3).values) + disc(B, 10 ** S.lmg.fillna(9).values, 2 * S.h.fillna(3).values))
def lawv(vb, la, b=None): b = B if b is None else b; g = vb / b; a = 10 ** la * AU; return .5 * np.log10(b * (g + np.sqrt(g * g + 4 * a * g)) / 2)
def middle(y, use, kinds): return np.mean([np.median(y[use & k]) for k in kinds])
def read(lv, vb, use, kinds):
    """log a0 at which the law's middle speed is right, radio and DESI discs half each"""
    f = lambda la: middle(lv - lawv(vb, la), use, kinds); x0, x1 = -10.2, -9.8; f0, f1 = f(x0), f(x1)
    for _ in range(30):
        if abs(x1 - x0) < 1e-6 or f1 == f0: break
        x0, f0, x1 = x1, f1, float(np.clip(x1 - f1 * (x1 - x0) / (f1 - f0), -14, -7)); f1 = f(x1)
    return x1
def halo(lM, r, vb, dc, squeeze):
    """square of the speed from the halo; squeezed: Cautun et al. 2020, eq. 11"""
    M = 10 ** lM; c = cmr(lM, dc); v = G * M * m_(c * r / r200(M)) / m_(c) / r; return v * (.45 + .38 * (FB * vb / v + 1.16) ** .53) if squeeze else v
# ---------------------------------------------------------------- SPARC
def sparc():
    D = os.path.join(TOP, "real_research", "data"); M, o = {}, []
    for l in open(os.path.join(D, "SPARC_Lelli2016c.mrt")):
        q = l.split()
        if len(q) >= 18 and q[0] not in M:
            try: M[q[0]] = dict(inc=float(q[5]), L=float(q[7]) * 1e9, Q=int(q[17]))
            except ValueError: pass
    for n, m in M.items():
        f = os.path.join(D, "sparc_data", n + "_rotmod.dat"); x = np.log10(.5 * m["L"]) - .284
        if not os.path.exists(f) or m["Q"] > 2 or m["inc"] < 30 or not EF[0] <= x <= EF[-1]: continue
        d = np.loadtxt(f, ndmin=2); r, V, e = d[:, 0], d[:, 1], d[:, 2]; vb = d[:, 3] * abs(d[:, 3]) + .5 * d[:, 4] * abs(d[:, 4]) + .7 * d[:, 5] * abs(d[:, 5]); k = (r > 0) & (V > 0) & (e < .1 * V) & (vb > 0); o += [(n, x, a, b, c) for a, b, c in zip(r[k], V[k], vb[k])]
    return pd.DataFrame(o, columns=["n", "x", "r", "V", "vb"])
Q = sparc(); QG = np.log10(Q.V.values ** 2 / Q.r.values); QB = np.log10(Q.vb.values / Q.r.values); QW = 1 / Q.groupby("n").r.transform("size").values
def best(lg, w=None):
    """best a0 of a set of pulls against the ordinary pull (rms in log pull), and the spread about it"""
    w = np.ones(len(lg)) if w is None else w; gb = 10 ** QB; f = lambda la: math.sqrt(np.sum(w * (lg - np.log10((gb + np.sqrt(gb * gb + 4 * 10 ** la * AU * gb)) / 2)) ** 2) / w.sum()); g = np.arange(-11.2, -8.6, .02); j = int(np.argmin([f(a) for a in g])); h = np.arange(g[j] - .03, g[j] + .0301, .001); y = [f(a) for a in h]; i = int(np.argmin(y)); return h[i], y[i]
BEST = best(QG)
# ---------------------------------------------------------------- part A
STD = dict(rings=(2, 7), skies=(0, 1), dc=0., modes=(False, True), kinds="both", light=False, own_halo=False)
ALL = np.ones(len(S), bool)
def lm_of(x, h, o):
    if not o["own_halo"]: return h["A"] + h["B"] * (x - 10.4)
    return np.interp(x, LM, h["lm"]) + h["B"] * (np.minimum(x - LM[0], 0) + np.maximum(x - LM[-1], 0))
def gas_slope(y, use=None):
    """slope with log gas over stars at equal ordinary mass: own level for each quarter step of log ordinary mass, one common slope with mass inside the steps (GSH1's), radio discs"""
    k = RAD & (MBD >= 9.) & (MBD < 11.5) if use is None else use; s = np.floor(MBD[k] / .25).astype(int); X = np.stack([S.x.values[k], MBD[k] - (s + .5) * .25] + [(s == j).astype(float) for j in np.unique(s)], 1); w = np.ones(k.sum())
    for _ in range(25): c = np.linalg.solve((X.T * w) @ X, (X.T * w) @ y[k]); r = y[k] - X @ c; t = 1.345 * 1.4826 * np.median(abs(r)) + 1e-9; w = np.minimum(1, t / np.maximum(abs(r), 1e-12))
    return c[0]
def one(h, o, dms=0., four=True):
    """everything read from one set of halo masses: log a0 (all discs; per class), gas slope, SPARC, for each way of the halo (bare, squeezed)"""
    kinds = dict(both=(RAD, ~RAD), radio=(RAD,), desi=(~RAD,))[o["kinds"]]; vb = own(dms, o["light"]); use = ALL if not o["own_halo"] else CL >= 0; r = dict(a=[], cl=[], g=[], sp=[])
    for sq in o["modes"]:
        v = .5 * np.log10(vb + halo(lm_of(LMD, h, o), B, vb, o["dc"], sq)); a = read(v, vb, use, kinds); r["a"].append(a)
        if four: r["cl"].append([read(v, vb, CL == i, kinds) for i in range(6)]); r["g"].append(gas_slope(v - lawv(vb, a))); r["sp"].append(np.log10(10 ** QB + halo(lm_of(Q.x.values, h, o), Q.r.values, Q.vb.values, o["dc"], sq) / Q.r.values))
    return {k: np.array(v) for k, v in r.items()}
def spin(o, dms=0., kinds=None): k = kinds or dict(both=(RAD, ~RAD), radio=(RAD,), desi=(~RAD,))[o["kinds"]]; vb = own(dms, o["light"]); u = ALL if not o["own_halo"] else CL >= 0; return read(LV, vb, u, k), np.array([read(LV, vb, CL == i, k) for i in range(6)])
XC = np.array([np.mean([np.median(MBD[(CL == i) & k]) for k in (RAD, ~RAD)]) for i in range(6)]); climb = lambda y: np.polyfit(XC - XC.mean(), y, 1)[0]
def weigh(o, leave=None, D=None, W=None, flip=False):
    if D is None: D, W = signal(leave)
    lm, el, c2, cv = heavy(D, W, o); lm, el, cv = (lm[::-1], el[::-1], cv[::-1]) if flip else (lm, el, cv); A_, B_ = line(lm, el, cv); return dict(lm=lm, el=el, c2=c2, A=A_, B=B_)
def partA(o, flip=False, say=True, err=True):
    p = P if say else (lambda *_: None); h = weigh(o, flip=flip); R = one(h, o); s, sc = spin(o); mid = lambda r: (r["a"].mean(), climb(r["cl"].mean(0)), r["g"].mean()); m0 = mid(R); d = m0[0] - s; L2 = m0[1] - climb(sc); L3 = m0[2]
    E = {}
    if err:
        J = [mid(one(weigh(o, (n, j), flip=flip), o)) for n in o["skies"] for j in range(20)]; J = np.array(J); N = len(J); E["patches"] = np.sqrt((N - 1) / N * ((J - J.mean(0)) ** 2).sum(0))
        c = [mid(one(weigh(dict(o, dc=o["dc"] + q), flip=flip), dict(o, dc=o["dc"] + q))) for q in (.05, -.05)]; E["concentration"] = abs(np.array(c[0]) - np.array(c[1])) / 2
        E["bare or squeezed"] = np.array([abs(R["a"][0] - R["a"][-1]) / 2, abs(climb(R["cl"][0]) - climb(R["cl"][-1])) / 2, abs(R["g"][0] - R["g"][-1]) / 2])
        t = []
        for q in (.1, -.1): x, (y, yc) = mid(one(h, o, q)), spin(o, q); t.append([x[0] - y, x[1] - climb(yc), x[2]])
        E["star masses"] = abs(np.array(t[0]) - np.array(t[1])) / 2; u = [spin(o, kinds=(k,)) for k in (RAD, ~RAD)]; E["radio or DESI"] = np.array([abs(u[0][0] - u[1][0]) / 2, abs(climb(u[0][1]) - climb(u[1][1])) / 2, 0.]) if o["kinds"] == "both" else np.zeros(3)
        e = np.sqrt(sum(np.square(v) for v in E.values()))
    else: e = np.full(3, np.nan)
    e3 = math.hypot(e[2], GSH[1]); g = R["sp"].mean(0); bf = best(g); q1 = bf[1] / BEST[1]; direct = math.sqrt(np.mean((QG - g) ** 2)); q2 = direct / BEST[1]
    st = lambda z: "pass" if z <= 2 else "fail" if z >= 3 else "between"; L = dict(L1=st(abs(d) / e[0]), L2=st(abs(L2) / e[1]), L3=st(abs(L3 - GSH[0]) / e3), L4="fail" if q2 > 1.5 else "pass" if q1 <= 1 and q2 <= 1.25 else "between"); L["L1"] = "between" if L["L1"] == "pass" and e[0] > .20 else L["L1"]
    oth = [L[k] for k in ("L2", "L3", "L4")]; word = "DOES NOT COME OUT" if L["L1"] == "fail" or oth.count("fail") >= 2 else "THE LAW COMES OUT BY ITSELF" if L["L1"] == "pass" and oth.count("pass") == 3 else "IN PART" if L["L1"] == "pass" and "pass" in oth else "CANNOT TELL"
    p("  halo mass per class (log M200): " + " ".join(f"{a:.2f}+-{b:.2f}" for a, b in zip(h["lm"], h["el"])) + f" | smallest chi-square for {(o['rings'][1] - o['rings'][0]) * len(o['skies']) - 1} " + " ".join(f"{c:.1f}" for c in h["c2"]) + f" | line {h['A']:.3f} + {h['B']:.2f} (log star mass - 10.4)")
    p(f"  a0 from light {10 ** m0[0]:.3e} (bare {10 ** R['a'][0]:.3e}, squeezed {10 ** R['a'][-1]:.3e}); from the spin {10 ** s:.3e} | L1: d {d:+.3f} +- {e[0]:.3f} ({abs(d) / e[0]:.1f} errors): {L['L1']}")
    p("  by class, log ordinary mass " + " ".join(f"{x:.2f}" for x in XC) + " | light " + " ".join(f"{10 ** x / 1e-10:.2f}" for x in R["cl"].mean(0)) + " | spin " + " ".join(f"{10 ** x / 1e-10:.2f}" for x in sc) + f" (1e-10) | climb: light {m0[1]:+.2f}, spin {climb(sc):+.2f} | L2: {L2:+.3f} +- {e[1]:.3f} ({abs(L2) / e[1]:.1f}): {L['L2']}")
    p(f"  gas share at equal ordinary mass: forecast over law {L3:+.4f} +- {e[2]:.4f}; measured {GSH[0]} +- {GSH[1]} | L3: {abs(L3 - GSH[0]) / e3:.1f} errors apart: {L['L3']} (the law: {abs(GSH[0]) / GSH[1]:.1f})")
    p(f"  SPARC, {Q.n.nunique()} galaxies, {len(Q)} points: forecast's own best a0 {10 ** bf[0]:.3e}, spread {bf[1]:.4f}; measured {10 ** BEST[0]:.3e}, {BEST[1]:.4f}, ratio {q1:.2f}; measured about the forecast {direct:.4f} (mean {np.mean(QG - g):+.3f}), ratio {q2:.2f} | L4: {L['L4']}")
    if err: p("  errors of d, climb, gas slope: " + "; ".join(f"{k} " + " ".join(f"{x:.3f}" for x in v) for k, v in E.items()))
    k = {f: .5 * 10 ** m0[0] / a for f, a in A0.items()}; p("  kappa from light: " + ", ".join(f"{f} {x:.3f} (x/ {10 ** e[0]:.2f})" for f, x in k.items()) + f" -> {word}")
    return dict(word=word, lines=L, d=d, e=e.tolist(), errors={a: np.asarray(b).tolist() for a, b in E.items()}, a_light=10 ** m0[0], a_bare=10 ** R["a"][0], a_squeezed=10 ** R["a"][-1], a_spin=10 ** s, L2=L2, L3=L3, sparc=dict(best=10 ** bf[0], spread=bf[1], measured=10 ** BEST[0], mspread=BEST[1], direct=direct, mean=float(np.mean(QG - g))), kappa=k, halo={a: np.asarray(b).tolist() for a, b in h.items()}, cl_light=R["cl"].mean(0).tolist(), cl_spin=sc.tolist(), x=XC.tolist())
# ---------------------------------------------------------------- part B
def inv(q, x):
    """c of the NFW curve whose mass inside x (in units of the outer radius) is the share q of the whole"""
    lo, hi = np.full(len(q), -2.), np.full(len(q), 3.)
    for _ in range(45): c = (lo + hi) / 2; k = m_(10 ** c * x) / m_(10 ** c) < q; lo, hi = np.where(k, c, lo), np.where(k, hi, c)
    return 10 ** ((lo + hi) / 2)
def at200(M, R, c):
    """the same curve's mass inside 200 times today's critical density (the light's definition), and its radius over R"""
    lo, hi = np.full(len(M), -1.), np.full(len(M), 1.)
    for _ in range(40): u = (lo + hi) / 2; k = M * m_(c * 10 ** u) / m_(c) / (4 / 3 * np.pi * (R * 10 ** u) ** 3) > 200 * RHO; lo, hi = np.where(k, u, lo), np.where(k, hi, u)
    return M * m_(c * 10 ** lo) / m_(c)
def ums():
    import pickle; g, h = pickle.load(open(os.path.join(E_, "wfi7", "um.pkl"), "rb")); return g
VU = (250 / .678) ** 3
def ranked(ms, V, al):
    o = np.argsort(-ms); y = np.empty(len(ms)); y[o] = np.interp(np.arange(1, len(ms) + 1) * VU / V, np.arange(1, len(al) + 1), al, right=0.); return y
def cos200(M, R, vm): x = np.linspace(2.17, 80, 6000); t = np.sqrt(.2162 * x / m_(x)); return np.interp(np.clip(vm / np.sqrt(G * M / R), t[0], t[-1]), t, x)
def universe(name, al, opt=""):
    """centrals: star mass on UniverseMachine's scale by number, the dark curve (mass and radius, concentration), size, halo mass in the light's definition"""
    if name == "UniverseMachine":
        g = UM; x = np.log10(g["obs_sm"].astype(float)); k = (g["upid"] == -1) & (np.log10(np.maximum(g["obs_sfr"].astype(float), 1e-9)) - x > -11); z = .1865; e2 = .307 * (1 + z) ** 3 + .693; om = .307 * (1 + z) ** 3 / e2; dv = 18 * np.pi ** 2 + 82 * (om - 1) - 39 * (om - 1) ** 2; M = g["m"][k].astype(float) / .678; R = (M / (4 / 3 * np.pi * dv * RHO * (.678 / .7) ** 2 * e2)) ** (1 / 3); c = cos200(M, R, g["v"][k].astype(float)); return dict(lm=x[k], M=M * FB / (1 + FB), R=R, c=c, size=np.zeros(k.sum()), M2=at200(M, R, c), n=int(k.sum()))
    if name == "Simba":
        import h5py; f = h5py.File(os.path.join(E_, "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5"), "r"); g, h = f["galaxy_data"], f["halo_data/dicts"]; i = g["parent_halo_index"][:]; ms = g["dicts/masses.stellar"][:].astype(float); q = lambda n: h[n][:].astype(float)[i]; M, R = q("virial_quantities.m200c"), q("virial_quantities.r200c") / 1.19202867; sh = q("masses.dm") / q("masses.total"); lm = np.log10(ms) if "as listed" in opt else ranked(ms, 147.0588 ** 3, al); sf = g["sfr"][:].astype(float) / ms > 1e-11; d = g["dicts/masses.dm_30kpc"][:].astype(float); r1 = 30 / (1.19202867 if "comoving" in opt else 1.); k = g["central"][:].astype(bool) & (M > 0) & (d > 0) & (lm > 9.) & (sf | ("all" in opt)); Md = M * sh; R3 = (3 * M / (4 * np.pi * 200 * RHO * (.68 / .7) ** 2 * (.3 * 1.19202867 ** 3 + .7))) ** (1 / 3); c = inv((d / Md)[k], (r1 / R3)[k]); return dict(lm=lm[k], M=Md[k], R=R3[k], c=c, size=g["dicts/radii.stellar_half_mass"][:].astype(float)[k], M2=at200(M[k], R3[k], c) - ms[k], n=int(k.sum()), rr=float(np.median(R[k] / R3[k])))
    L, sn, a = {"TNG100": (75000., 99, 1.), "TNG300": (205000., 99, 1.), "TNG100 at z 0.19": (75000., 84, 1 / 1.1973)}[name]; h = .6774; d = np.load(os.path.join(E_, "tng1", f"{name[:6]}-1_{sn}.npy")); d = d[d["Subhalo_Flag"]]; g = lambda n: d[n].astype(float); ms = g("Subhalo_MassInRadType_stars") * 1e10 / h; lm = np.log10(ms) if "as listed" in opt else ranked(ms, (L / 1e3 / h) ** 3, al); M, R, r1, dk = g("Group_M_Crit200") * 1e10 / h, g("Group_R_Crit200") * a / h, 2 * g("Subhalo_HalfmassRadType_stars") * a / h, g("Subhalo_MassInRadType_dm") * 1e10 / h; k = (d["Subhalo_id"] == d["Group_FirstSub"]) & (M > 0) & (dk > 0) & (lm > 9.); Md = M * FB / (1 + FB); c = inv((dk / Md)[k], (r1 / R)[k]); return dict(lm=lm[k], M=Md[k], R=R[k], c=c, size=r1[k] / 2, M2=at200(M[k], R[k], c) - ms[k], n=int(k.sum()))
def carry(U, x, b, f=None, big=False, rng=None, n=100):
    """middle dark mass inside b of the n galaxies nearest in star mass, one galaxy drawn from them, and their middle halo mass. f: factor on halo mass at the same shape"""
    o = np.argsort(U["lm"]); q = {k: U[k][o] for k in ("lm", "M", "R", "c", "size", "M2")}; j = np.clip(np.searchsorted(q["lm"], x) - n // 2, 0, len(o) - n)[:, None] + np.arange(n)[None]; F = np.ones(len(x)) if f is None else f; md = np.log10(F[:, None] * q["M"][j] * m_(q["c"][j] * b[:, None] / (q["R"][j] * F[:, None] ** (1 / 3))) / m_(q["c"][j])); w = q["size"][j] >= np.median(q["size"][j], 1, keepdims=True) if big else np.ones(j.shape, bool); y = np.where(w, md, np.nan); return np.nanmedian(y, 1), (md[np.arange(len(x)), rng.integers(0, n, len(x))] if rng is not None else None), np.median(np.log10(np.maximum(q["M2"][j], 1e6)), 1)
def faded(M, R, vm):
    """LSP1's concentration from the top speed: a halo that fades beyond its edge (Baltz et al. 2009, tau 2.6), used only to repeat LSP1's number"""
    x = np.exp(np.linspace(np.log(2.3), np.log(60), 300)); f = np.empty(300)
    for i, c in enumerate(x): r = np.geomspace(1e-4, c, 3000); t = (2.6 * c) ** 2; q = (t / (t + r * r)) ** 2 / (r * (1 + r) ** 2); w = q * r ** 3; m = np.r_[0, np.cumsum(.5 * (w[1:] + w[:-1]) * np.diff(np.log(r)))]; f[i] = np.sqrt((m / r).max() / (m[-1] / r[-1]))
    return np.interp(np.clip(vm / np.sqrt(G * M / R), 1.0001, 2.5), f, x)
def full_um(conc):
    """LSP1's own after-the-reading check, its conventions: middle halo of simulated star-forming galaxies, whole mass, undisturbed"""
    g = UM; x = np.log10(g["obs_sm"].astype(float)); k = (g["upid"] == -1) & (np.log10(np.maximum(g["obs_sfr"], 1e-6)) - x > -11); eb = np.arange(9., 11.61, .2); M = np.array([np.median(g["m"][k & (x >= a) & (x < a + .2)] / .7) for a in eb[:-1]]); V = np.array([np.median(g["v"][k & (x >= a) & (x < a + .2)]) for a in eb[:-1]]); m = LMD + UMOFF; ok = (m > 9.5) & (m < 11.3); lM, lV = np.interp(m, eb[:-1] + .1, np.log10(M)), np.interp(m, eb[:-1] + .1, np.log10(V)); R = (10 ** lM / (4 / 3 * np.pi * 332 * .307 * RHO)) ** (1 / 3); c = conc(10 ** lM, R, 10 ** lV); d = .5 * np.log10(own() + G * 10 ** lM * m_(c * B / R) / m_(c) / B) - LV; return np.median(d[ok & RAD]), np.median(d[ok & ~RAD])
if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "check":
        BAD = []
        def ck(n, ok, t): P(f"{'PASS' if ok else 'FAIL'} {n}: {t}"); BAD.append(n) if not ok else None
        rng = np.random.default_rng(1225); vb = own(); lv = lawv(vb, np.log10(1.2e-10)) + rng.normal(0, .05, len(S)); a = read(lv, vb, ALL, (RAD, ~RAD)); ck("a", abs(a - np.log10(1.2e-10)) < .01, f"speeds made with 1.2e-10 (and 0.05 dex of noise) read as {10 ** a:.3e}")
        h = dict(A=11.9, B=1.2, lm=11.9 + 1.2 * (LM - 10.4)); o = STD; T = table(0.); true = np.array([[np.interp(h["lm"][i], LG, T[:, r]) + 10 ** MB(LM[i]) * STAR[r] for r in range(NR)] for i in range(6)]); ref = one(h, o, four=False)["a"].mean(); d, ln = [], []
        for _ in range(100): D = true[None] + rng.normal(size=D0.shape) * np.sqrt(KV[:, None, None] / W0); w = weigh(o, D=D, W=W0); ln.append((w["A"], w["B"])); d.append(one(w, o, four=False)["a"].mean() - ref)
        ck("b", abs(np.mean(d)) < .03, f"light made from a line 11.90 + 1.20 with the real errors, 100 skies: a0 back within {np.mean(d):+.4f} dex on average, {np.std(d):.3f} sky to sky; line {np.mean(ln, 0)[0]:.3f} + {np.mean(ln, 0)[1]:.3f}")
        UM = ums(); u, u2 = full_um(faded), full_um(cos200); ck("c", abs(u[0] - .059) < .015 and abs(u[1] - .032) < .015, f"UniverseMachine less measured speed, LSP1's conventions: radio {u[0]:+.3f} (+0.059), DESI {u[1]:+.3f} (+0.032); with the plain NFW curve that the frozen page asks for: {u2[0]:+.3f}, {u2[1]:+.3f}")
        ck("d", 1e-10 <= 10 ** BEST[0] <= 1.6e-10, f"SPARC, {Q.n.nunique()} galaxies, {len(Q)} points: best a0 {10 ** BEST[0]:.3e}, spread {BEST[1]:.4f} dex")
        P(f"spread per weight: KiDS {KV[0]:.3e}, DECADE {KV[1]:.3e}; cross signal, chi-square for 30 per survey: " + " ".join(f"{np.sum(Z['S1'].sum(-1)[n, :, 2:7] ** 2 / Z['S2'].sum(-1)[n, :, 2:7] / KV[n]):.1f}" for n in (0, 1))); P(f"checks failed: {BAD or 'none'}"); save("plg1_check", dict(failed=BAD))
    if mode == "real":
        P("PLG1 part A as frozen"); R = dict(main=partA(STD)); P("sabotage: the classes' halo masses in reverse order"); R["sabotage"] = partA(STD, flip=True); P(f"sabotage {'caught' if R['sabotage']['word'] != 'THE LAW COMES OUT BY ITSELF' else 'NOT CAUGHT'}")
        rng = np.random.default_rng(7); s0 = spin(STD)[0]; vb = own(); t = [read(LV, vb, ALL, (RAD, ~RAD))]; bt = []
        for _ in range(100):
            i = rng.integers(0, len(S), len(S)); y = LV[i]; v, b, k = vb[i], B[i], RAD[i]; f = lambda la: np.mean([np.median((y - lawv(v, la, b))[q]) for q in (k, ~k)]); lo, hi = -11., -9.
            for _ in range(22): c = (lo + hi) / 2; lo, hi = (c, hi) if f(c) > 0 else (lo, c)
            bt.append(lo)
        P(f"shown: discs drawn again move the spin's a0 by {np.std(bt):.3f} dex; radio alone {10 ** spin(STD, kinds=(RAD,))[0]:.3e}, DESI alone {10 ** spin(STD, kinds=(~RAD,))[0]:.3e}"); save("plg1_real", R)
    if mode == "rows":
        V = {"KiDS alone": dict(skies=(0,)), "DECADE alone": dict(skies=(1,)), "rings 65 to 300": dict(rings=(3, 7)), "rings 45 to 205": dict(rings=(2, 6)), "bare halos alone": dict(modes=(False,)), "squeezed alone": dict(modes=(True,)), "radio discs alone": dict(kinds="radio"), "DESI discs alone": dict(kinds="desi"), "stars on DESI's lighter scale": dict(light=True), "each class its own halo": dict(own_halo=True), "concentration 0.1 up": dict(dc=.1), "concentration 0.1 down": dict(dc=-.1)}; R = {}
        sel = list(V)[int(sys.argv[2]):int(sys.argv[3])] if len(sys.argv) > 3 else list(V)
        for n in sel: r = R[n] = partA(dict(STD, **V[n]), say=False); P(f"{n:30s} a0 light {r['a_light']:.2e} spin {r['a_spin']:.2e} d {r['d']:+.3f} +- {r['e'][0]:.3f} {r['lines']['L1']:7s} | climb {r['L2']:+.2f} +- {r['e'][1]:.2f} {r['lines']['L2']:7s} | gas {r['L3']:+.3f} {r['lines']['L3']:7s} | SPARC {r['sparc']['spread'] / r['sparc']['mspread']:.2f} {r['sparc']['direct'] / r['sparc']['mspread']:.2f} {r['lines']['L4']:7s} -> {r['word']}")
        save("plg1_rows" + ("_" + sys.argv[2] if len(sys.argv) > 3 else ""), R)
    if mode == "sims":
        UM = ums(); al = np.sort(np.log10(UM["obs_sm"].astype(float)))[::-1]; k = LMD + UMOFF >= 9.3; x, b, vb = LMD[k] + UMOFF, B[k], own()[k]; kd = (RAD[k], ~RAD[k]); use = np.ones(k.sum(), bool); rng = np.random.default_rng(2512); rd = lambda lv, vb=vb: (lambda f: f)(read_on(lv, vb, b, kd)); R = {}
        def read_on(lv, v, b, kd):
            lo, hi = -13., -7.
            for _ in range(30): c = (lo + hi) / 2; lo, hi = (c, hi) if np.mean([np.median((lv - lawv(v, c, b))[q]) for q in kd]) > 0 else (lo, c)
            return lo
        s = rd(LV[k]); P(f"PLG1 part B: {k.sum()} discs ({kd[0].sum()} radio, {kd[1].sum()} DESI) with log star mass at least {9.3 - UMOFF:.2f} (the tables' lower end); their spin asks for a0 {10 ** s:.3e}"); h = weigh(STD); lt = lambda h_: h_["A"] + h_["B"] * (LMD[k] - 10.4)
        e_sp = abs(read_on(LV[k][kd[0]], vb[kd[0]], b[kd[0]], (np.ones(kd[0].sum(), bool),)) - read_on(LV[k][kd[1]], vb[kd[1]], b[kd[1]], (np.ones(kd[1].sum(), bool),))) / 2; Hj = [weigh(STD, (n, j)) for n in (0, 1) for j in range(20)]; Hc = [weigh(dict(STD, dc=q)) for q in (.05, -.05)]
        def go(name, opt="", big=False, full=True):
            U = universe(name, al, opt); md, dr, M2 = carry(U, x, b, big=big, rng=rng); v = .5 * np.log10(vb + G * 10 ** md / b); a = rd(v); y = .5 * np.log10(vb + G * 10 ** dr / b) - lawv(vb, a, b); q = np.percentile(y, [16, 84]); sp = (q[1] - q[0]) / 2; d = a - s; w = ("RIGHT" if abs(d) <= .15 else "NEAR" if abs(d) <= .48 else "FAR") + ("" if abs(d) <= .15 else " HIGH" if d > 0 else " LOW"); r = dict(a=10 ** a, d=d, word=w, spread=sp, rms=float(np.std(y)), B1=bool(abs(d) <= .48 and sp <= .08), n=U["n"], c=float(np.median(U["c"])))
            if full:
                f = 10 ** (lt(h) - M2); A = lambda f_, v_=vb: read_on(.5 * np.log10(v_ + G * 10 ** carry(U, x, b, f_, big)[0] / b), v_, b, kd); a2 = A(f); J = np.array([A(10 ** (lt(q) - M2)) for q in Hj]); ep = math.sqrt(39 / 40 * ((J - J.mean()) ** 2).sum()); ec = abs(np.diff([A(10 ** (lt(q) - M2)) for q in Hc])[0]) / 2; tt = []
                for q in (.1, -.1): v2 = own(q)[k]; tt.append(A(f, v2) - read_on(LV[k], v2, b, kd))
                e = math.sqrt(ep ** 2 + ec ** 2 + (abs(tt[0] - tt[1]) / 2) ** 2 + e_sp ** 2); r.update(a2=10 ** a2, d2=a2 - s, e2=e, over=float(np.median(M2 - lt(h))), one=bool(abs(a2 - s) <= 2 * e and abs(a2 - s) < abs(d)))
            P(f"{(name + ' ' + opt + (' larger half' if big else '')).strip():34s} {U['n']:6d} centrals | a0 {10 ** a:.2e}, d {d:+.3f}: {w:9s} | spread halo to halo included {sp:.3f} (rms {r['rms']:.3f}): people there {'WOULD' if r['B1'] else 'would NOT'} have found the law" + (f" | halos over the light's {r['over']:+.2f} dex; with the light's masses a0 {10 ** a2:.2e}, d {a2 - s:+.3f} +- {e:.3f}: {'mended' if r['one'] else 'not mended'}" if full else "")); return r
        for n in ("UniverseMachine", "Simba", "TNG100", "TNG300"): R[n] = go(n)
        c = sum(R[n]["one"] for n in R); P(f"B2: {c} of 4 mended -> {'ONE CAUSE' if c >= 3 else 'NOT ONE CAUSE'}"); P("shown:")
        for n, o, bg in (("Simba", "as listed", False), ("TNG100", "as listed", False), ("TNG300", "as listed", False), ("Simba", "all", False), ("Simba", "comoving", False), ("TNG100", "", True), ("TNG300", "", True), ("TNG100 at z 0.19", "", False)): R[(n + " " + o + (" larger half" if bg else "")).strip()] = go(n, o, bg, full=False)
        R["spin"] = 10 ** s; save("plg1_sims", R)
