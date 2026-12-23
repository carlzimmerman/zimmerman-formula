"""GWP8: the measured ladder of LDR1 again, with its draws, and what a model pull needs on the same hosts (FROZEN_CRITERIA.md 4dcaa7a34c). LDR1's code is imported, not changed.
  python3 -W ignore -B gwp8_ladder.py N              -> _external_data/gwp8/ladder_<row>_<variant>.npz
Rows: M lone by magnitude, S lone by star mass. Variants: main, r200 (companions 30 to 200 kpc), b+ and b- (orbits +-0.25). Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); LD = os.path.join(ROOT, "closure_2026_12_22", "LDR1_weighed_ladder"); BIG8 = os.path.join(ROOT, "_external_data", "gwp8"); sys.path.insert(0, LD)
import ldr1_core as K, numpy as np, json; from multiprocessing import Pool
VAR = {"main": {}, "r200": dict(rmax=200.), "b+": dict(beta=.25), "b-": dict(beta=-.25)}; ROW = {"M": "mag", "S": "mass"}
def path(row, var): return os.path.join(BIG8, "ladder_%s_%s.npz" % (row, var))
def build(a):
    """one row and one variant: draws of ln N and ln H as in ldr1_real.py, the law's table, and the places of the hosts' companions (first draw)"""
    row, var = a; c, p, h = K.data(); S = K.pick(c, p, h, by=ROW[row]); sel = K.bins(S, True); kw = VAR[var]; got = []; law0 = K.law
    def rec(j): got.append(j); return law0(j)
    K.law = rec; o = [K.need(S, x, full=False, **kw) for x in sel]; K.law = law0
    if row == "M" and var == "main":                                  # LDR1 redraws the law's table for this row only
        with Pool(4) as pool: o = [K.need(S, x, pool=pool, full=True, **kw) for x in sel]
    H = [q["H"][np.isfinite(S["S"][q["H"]])] for q in o]; L = np.array([q["lm"] for q in o]); C = np.array([q["C"] for q in o]).T; infl = np.array([max(1., k["scatter"] / k["quoted"]) for k in json.load(open(LD + "/tmp/ka2.json"))]); d = dict(lm=L)
    for g, f in enumerate(K.FT):
        lN = np.log(np.array([q["N"][:, g] for q in o]).T); lN = lN[0] + (lN - lN[0]) * infl; W = K.weighed(f, S, H, red=True, lw=h["lmw"]); d["lN_" + f], d["lH_" + f] = lN, np.log(np.maximum(W + C + K.gas(), .3))
    for b, (n, R, lm, w, beta, ext) in enumerate(got): d.update({"n%d" % b: n, "R%d" % b: R, "l%d" % b: lm, "w%d" % b: w, "T%d" % b: o[b]["T"]})
    d["beta"] = kw.get("beta", 0.); np.savez(path(row, var), **d); return row, var, [round(float(x), 2) for x in np.exp(d["lN_canonical"][0])]
class Ladder:
    """needs of a model on the measured hosts"""
    def __init__(s, row, var="main"): s.d = dict(np.load(path(row, var))); s.beta = float(s.d["beta"]); s.npf = [K.nprof(s.d["n%d" % b], K.ED) for b in range(6)]
    def need(s, f, b, H, r=None, up=None):
        """star masses needed under the law by companions that feel the law of H star masses times up(r); up given at the distances r (kpc)"""
        d = s.d; R, lm, w = d["R%d" % b], d["l%d" % b], d["w%d" % b]; q = np.quantile(lm, [0, .25, .5, .75, 1.]); il = np.clip(np.searchsorted(q[1:-1], lm), 0, 3); v = np.zeros(len(R)); k_ = 1. if up is None else np.interp(np.log(K.RR), np.log(r), up)
        for t in range(4):
            k = il == t
            if k.any(): m = float(lm[k].mean()); v[k] = np.interp(np.log(R[k]), np.log(K.SX), K.slos(K.a_law(H * 10 ** m, 0., K.A0[f]) * k_, s.npf[b], s.beta)) / K.Vh(m, "canonical")
        return float(np.exp(np.interp(.5 * np.log(np.average(v ** 2, weights=w)), d["T%d" % b][K.FT.index(f)], np.log(K.NS_))))
    def chi(s, f, N, own=.15):
        """(chi-square of the model's needs, of the law alone, p of the model) for six numbers"""
        from scipy.stats import chi2; lN, lH = s.d["lN_" + f], s.d["lH_" + f]; cv = np.cov((lN - lH)[1:].T) + .01; x, y = lN[0] - np.log(N), lN[0] - lH[0]; a, l = float(x @ np.linalg.solve(cv + np.eye(6) * own ** 2, x)), float(y @ np.linalg.solve(cv, y)); return a, l, float(chi2.sf(a, 6)), x
if __name__ == "__main__":
    os.makedirs(BIG8, exist_ok=True); J = [(r, v) for v in VAR for r in ROW if not os.path.exists(path(r, v))]; from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for z in ex.map(build, J): print(*z, flush=True)
    print("ladder done")
