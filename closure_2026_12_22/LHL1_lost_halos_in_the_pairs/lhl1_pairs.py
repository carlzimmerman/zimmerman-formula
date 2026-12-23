"""LHL1, the lone pairs in a mended sky: OPR12's programs with the lost galaxies' speeds at any t and their number at q(d). FROZEN_CRITERIA.md.
  NPROC=6 python3 -W ignore -B lhl1_pairs.py sky          the simulated sky's speeds, five t, four q, OPR12's rows and seeds
  NPROC=6 python3 -W ignore -B lhl1_pairs.py move         the moved pairs under every clock of OPR12
  python3 -W ignore -B lhl1_pairs.py check [MUTATE]       (a): OPR12's three skies come back; the wrong twin must fail
  python3 -W ignore -B lhl1_pairs.py score                the words, with t from lhl1_simba_real.json and lhl1_sky_real.json (once)
Big files in _external_data/lhl1. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, time; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP); EXT = os.path.join(REPO, "_external_data"); LS = EXT + "/lhl1"; A = sys.argv[1:]
for a, b in (("MGP1_SCRATCH", EXT + "/ktp1/sc"), ("WGH1_TREE", EXT + "/kwh1/tree/closure_2026_12_22/MGP1_many_galaxy_pairs")): os.environ.setdefault(a, b)
sys.argv = ["x"]; sys.path[:0] = [UP + "/OPR12_what_the_clock_verdicts_assume", HERE]; import opr12_pairs as O; from opr12_pairs import ML, KP, WS, X, FT, T8, CL, JM, SIMR, cut; from lhl1_simba import QS; sys.argv = ["x"] + A
import numpy as np; from concurrent.futures import ProcessPoolExecutor
MUT = "MUTATE" in A; SM = LS + ("/mut" if MUT else ""); TT = (0., .5, 1., 1.5, 2.); QN = ("one", "main", "half", "none"); os.makedirs(SM + "/mv", exist_ok=True); LG = []; BAD = []
qw = lambda q, d: np.zeros(len(d)) if q == "none" else QS[q](d)
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s): P(("PASS " if ok else "FAIL ") + s); BAD.append(0 if ok else 1)
_g = {}
def prep():
    if not _g:
        z = np.load(EXT + "/opr12/prep.npz"); _g["z"] = {k: z[k] for k in z.files}; _g["b"] = ML.simbase()
        if MUT: g = _g["b"]; z = _g["z"]; r = np.random.default_rng(3).permutation(len(z["orp"])); z["orp"] = z["orp"][r]                 # wrong twin: the marks sit on other galaxies
    return _g["z"], _g["b"]
def sky(j):
    nm, k = j; p = f"{SM}/sky_{list(WS.DR).index(nm)}_{k}.json"
    if os.path.exists(p): return
    z, g = prep(); D = {a: b for a, b in np.load(f"{EXT}/opr12/desi_{list(WS.DR).index(nm)}.npz").items()}; D["W"] = float(D["W"]); sb = ML.simbase; out = {}
    cell = lambda T: np.clip(((np.log10(10 ** T["l1"] + 10 ** T["l2"]) - 10.8) / .2).astype(int), 0, 5) + 6 * np.digitize(T["R"], ML.RG[1:-1]); a = np.bincount(cell(D), minlength=24)
    for t in TT:
        h = dict(g, V=g["V"] + (z["V"] - g["V"]) * t if t else g["V"]); ML.simbase = lambda: h; S = ML.sim(seed=max(k, 1), **SIMR[nm]); o = z["orp"][S["a"]] | z["orp"][S["b"]]
        for q in QN: w = np.where(o, qw(q, S["d"]), 1.); b = np.bincount(cell(S), w, 24); w = w * np.divide(a, b, out=np.zeros(24), where=b > 0)[cell(S)]; out[f"{q}|{t:g}"] = ML.widths(S, w)[0][0].tolist()
    ML.simbase = sb; json.dump(out, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
def project(T, w, seed, nd=6, W=1000.):
    """MGP1's projection, weights carried along"""
    rng = np.random.default_rng(seed); out = []; d2 = (T["r"] ** 2).sum(1)
    for _ in range(nd): u = rng.normal(size=T["r"].shape); u /= np.sqrt((u * u).sum(1))[:, None]; z = (T["r"] * u).sum(1); vz = (T["v"] * u).sum(1) + rng.normal(0, 15, len(z)); R = np.sqrt(np.maximum(d2 - z * z, 0)); k = (R >= ML.RG[0]) & (R < ML.RG[-1]) & (np.abs(vz) < W); out.append((R[k], vz[k], T["l1"][k], T["l2"][k]) + tuple(x[k] for x in w))
    c = [np.concatenate(x) for x in zip(*out)]; return dict(R=c[0], dv=c[1], l1=c[2], l2=c[3], W=W), c[4:]
def move(j):
    f, nm, (kd, m), al = j; p = f"{SM}/mv/{f}_{nm.replace(' ', '-')}_{kd}_{m:g}_{al:g}.json"
    if os.path.exists(p): return
    z, _ = prep(); K = ("r", "v", "l1", "l2", "M1", "M2", "Rv1", "Rv2"); o = z["o"]; n = len(o); i = np.flatnonzero(~o); e, E = np.flatnonzero(o), np.arange(n, len(z["l1"])); T = {k: np.concatenate([z[k][i]] + [z[k][e] if k != "v" else z["v"][e] + t * (z["v"][E] - z["v"][e]) for t in TT]) for k in K}; d0 = np.sqrt((z["r"][np.r_[i, e]] ** 2).sum(1))
    T = dict(T, M1=T["M1"] * al, M2=T["M2"] * al, Rv1=T["Rv1"] * al ** (1 / 3), Rv2=T["Rv2"] * al ** (1 / 3)); op = dict(WS.FR[nm]); b = op.pop("back", False); T = ML.run(T, T8, dt=.004, back=True) if b else T
    q = ML.run(T, T8, mu=None, foot=f, dt=.004) if kd == "none" else ML.run(T, T8, mu=m, foot=f, dt=.004, **op) if kd == "one" else KP.runW(T, T8, m, f, .5, **op) if kd == "kwh" else X.runX(T, T8, f, "own", m, **op); out = {}; ln = len(i); w = [np.r_[np.ones(ln), qw(c, d0[ln:])] for c in QN]
    for a, t in enumerate(TT):
        s = np.r_[np.arange(ln), ln + a * len(e) + np.arange(len(e))]; Q = {k: q[k][s] for k in ("r", "v", "l1", "l2")}
        for k in WS.SD:
            pr, ww = project(Q, w, 5 if k == 0 else 4 + k)
            for c, x in zip(QN, ww): out.setdefault(f"{c}|{t:g}", []).append(ML.widths(pr, x)[0][0].tolist() if c != "none" or a == 0 else out["none|0"][list(WS.SD).index(k)])      # without the lost ones t changes nothing
    json.dump(out, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
# ---------------------------------------------------------------- scores
import tempfile; L_ = {}
def at(d, q, t):
    """ln speeds at any t, a smooth curve through the five"""
    from scipy.interpolate import CubicSpline; y = np.log(np.array([d[f"{q}|{x:g}"] for x in TT])); return np.exp(CubicSpline(TT, y)(np.clip(t, TT[0], TT[-1])))
def load():
    if not L_:
        L_["S"] = {(n, k): json.load(open(f"{SM}/sky_{i}_{k}.json")) for i, n in enumerate(WS.DR) for k in WS.SD}; L_["M"] = {j: json.load(open(f"{SM}/mv/{j[0]}_{j[1].replace(' ', '-')}_{j[2][0]}_{j[2][1]:g}_{j[3]:g}.json")) for j in JM if os.path.exists(f"{SM}/mv/{j[0]}_{j[1].replace(' ', '-')}_{j[2][0]}_{j[2][1]:g}_{j[3]:g}.json")}
        L_["Z"] = np.load(EXT + "/wgh1/score.npz"); L_["S0"] = np.load(EXT + "/opr12/sky.npz")["w"]; L_["KL"] = json.load(open(UP + "/KWH1_whole_halo_of_the_soft_clock/kwh1_light_real.json"))["light"]; L_["OL"] = json.load(open(UP + "/OPR11_two_more_clocks/opr11_light_real.json"))["light"]
        import re; f = None; C = {}
        for l in open(UP + "/KWH1_whole_halo_of_the_soft_clock/kwh1_joint.out"):                                      # as opr12_clusters.py reads KWH1's cluster numbers
            m = re.match(r"(canonical|alt): theta, mu", l); f = m.group(1) if m else f; q = [x.strip() for x in l.split("|")]
            if len(q) >= 5 and f: a = re.findall(r"[-\d.]+", q[0]); C.setdefault((f, float(a[1])), float(re.findall(r"[\d.]+", q[4])[0])) if len(a) == 2 and a[0] == "0.5" else None
        L_["C"] = C
    return L_
OF = {"one": 1., "main": None, "half": None, "none": .9909}; OLD = (("main", .876, .127), ("blindalpha", .852, .112)); NEW = (("main", .8784, .1114), ("blindalpha", .874, .098))
def score(q, t, al=NEW, clocks=CL[1:]):
    """OPR12's score for the sky (q, t): dict clock -> pairs, with light, with clusters, raw main row"""
    L = load(); D = L["Z"]["D"].copy(); i0 = list(WS.DR); fac = 1 / .9909 if q == "none" else 1.
    s = np.array([[at(L["S"][n, k], q, t) for k in WS.SD] for n in WS.DR]); D[:, :, 0] += np.log(L["S0"][:, :, 0]) - np.log(s); R0 = lambda f, n, c, a: at2(L["M"][f, n, c, a], q, t)
    def at2(d, q, t): from scipy.interpolate import CubicSpline; y = np.log(np.array([d[f"{q}|{x:g}"] for x in TT])); return np.exp(CubicSpline(TT, y)(np.clip(t, TT[0], TT[-1]))).tolist()
    p = np.array(L["Z"]["p"], float)
    for a, n in enumerate(WS.FR): p[:, a, 0] = np.array(R0("canonical", "back first" if n == "back first" else "main", ("none", 0), 1.))
    e0, a0 = KP.EXT, KP.ALPHA; d = tempfile.mkdtemp(); os.makedirs(d + "/wgh1"); np.savez(d + "/wgh1/score.npz", D=D, p=p); KP.EXT = d; KP.ALPHA = tuple((n, x * fac, e) for n, x, e in al); out = {}; a_, e_ = .5 * math.log(KP.ALPHA[0][1]), .5 * KP.ALPHA[0][2] / KP.ALPHA[0][1]; nn = [WS.score(D[0, k, 0], D[0, k, 1], np.zeros(4), a_, e_) for k in WS.SD]
    for f in FT:
        for c in clocks:
            R = {(f, n, c, 1., 0, False): R0(f, n, c, 1.) for n in WS.FR}
            for (_, x0, _e), (_, x1, _f) in zip(O.ALPHA, KP.ALPHA): R[f, "main", c, x1, 0, False] = R0(f, "main", c, x0); R["canonical", "main", None, x1, 0, False] = R0("canonical", "main", ("none", 0), x0)
            g = KP.grade(R, f, c, 0)[0]; lp = np.log(np.array(R[f, "main", c, 1., 0, False])) - np.log(p[0, 0, 0]); m = [WS.score(D[0, k, 0], D[0, k, 1], lp[k], a_, e_) for k in WS.SD]; li = None if c[0] == "one" else L["KL"][f]["0.5"][KP.MU7.index(c[1])] if c[0] == "kwh" else L["OL"][f][f"{c[1]:g}"][0]; cl = L["C"][f, c[1]] if c[0] == "kwh" else {"canonical": 2.94, "alt": 2.41}[f]
            out[f, c] = dict(S=g[0], raw=min(m[0], float(np.mean(m[1:]))), T=None if li is None else math.hypot(li, g[0]), J=None if li is None else math.hypot(math.hypot(li, g[0]), cl))
    KP.EXT, KP.ALPHA = e0, a0; return dict(o=out, none=(nn[0], float(np.mean(nn[1:]))), speeds=s[0].mean(0))
def least(r, f, kd, key): v = {c: x[key] for (g, c), x in r["o"].items() if g == f and c[0] == kd}; c = min(v, key=v.get); return v[c], c[1]
def one(r, f, m): return r["o"][f, ("one", m)]["raw"]
if __name__ == "__main__":
    NP = int(os.environ.get("NPROC", 4)); t0 = time.time(); md = A[0]
    if md in ("sky", "move"):
        J = [(n, k) for n in WS.DR for k in WS.SD] if md == "sky" else [j for j in JM if not MUT or (j[2][0] == "kwh" and j[2][1] in (5., 6.3)) or j[2][0] == "none"]
        with ProcessPoolExecutor(NP) as ex: list(ex.map(sky if md == "sky" else move, J))
        print(f"{md} done, {time.time() - t0:.0f} s"); sys.exit()
    if md == "check":
        W = json.load(open(UP + "/OPR12_what_the_clock_verdicts_assume/opr12_score.json")); big = 0; cs = [c for c in CL[1:] if ("canonical", "main", c, 1.) in load()["M"]]
        for s, q, t in (("ASIS", "one", 0.), ("FAST", "one", 1.), ("OUT", "none", 0.)):
            r = score(q, t, OLD, cs); v = [(abs(r["o"][f, c][k] - W[f"{s}|{f}|{c[0]}|{c[1]:g}"][k]), f, c, k) for f in FT for c in cs for k in ("S", "raw")]; b = max(v); big = max(big, b[0]); P(f"{s} as q {q}, t {t:g}: speeds {np.round(r['speeds']).astype(int).tolist()}; KWH1's clock least with light " + " ".join(f"{least(r, f, 'kwh', 'T')[0]:.2f}" for f in FT) + f"; largest difference from OPR12 {b[0]:.3f} ({b[1]} {b[2][0]} {b[2][1]:g} {b[3]})")
        ck(big < .1, f"(a) OPR12's three skies come back to 0.1: largest difference {big:.3f}"); P("LHL1; information only"); open(HERE + f"/lhl1_pairs_check{'_MUTATE' if MUT else ''}.out", "w").write("\n".join(LG) + "\n"); sys.exit(sum(BAD) > 0)
