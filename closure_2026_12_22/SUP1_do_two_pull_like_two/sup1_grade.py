"""SUP1 step 3 (FROZEN_CRITERIA.md, 46dd81fda5). python3 -B sup1_grade.py checks | real. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, json; os.environ["OPENBLAS_NUM_THREADS"] = "1"; import numpy as np; from scipy.stats import chi2; from scipy.interpolate import RegularGridInterpolator as RGI
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.join(HERE, "..", "..", "_external_data", "sup1"); NP = 20; FT = ("canonical", "alt"); OUT = []; ld = lambda n: {k: v for k, v in np.load(os.path.join(W, n)).items()}
def P(s=""): print(s, flush=True); OUT.append(s)
C, LAW, SIM = ld("cat.npz"), ld("law.npz"), ld("sim.npz"); n = len(C["z"]); ALL = np.ones(n, bool); K = C['fz'].shape[1] // 2; RG = [(3, 6), (6, 9), (9, 10), (10, 11), (11, 12)]; ring = lambda a: np.stack([a[..., i:j].sum(-1) for i, j in RG], -1); je = lambda j: np.sqrt((NP - 1) / NP * ((j - j.mean(0)) ** 2).sum(0))
class Sums:
    def __init__(s, k): F = ld(f"sums{k}.npz"); s.F = F; s.d = {a: ring(F[a]) for a in ("p", "pr", "s", "sr")}
    def esd(s, nm, sel, comp=0, plant=None):
        """rows: all, then without each patch; boost corrected, random points subtracted"""
        O, R, pt, NR = s.d[nm][sel], s.d[nm + "r"][sel], s.F[nm + "patch"][sel], int(s.F[nm + "NR"]); t = lambda x: (lambda p: np.r_[p.sum(0)[None], p.sum(0)[None] - p])(np.array([np.bincount(pt, x[:, i], NP) for i in range(5)]).T)
        if plant is not None: return t(O[:, 2] * plant[sel]) / t(O[:, 2])
        return NR * t(O[:, comp]) / t(R[:, 2]) - t(R[:, comp]) / t(R[:, 2])
    def pair(s, sel, **k): return s.esd("p", sel, **k)
    def summ(s, sel, picks=range(K), members=(0, 1), **k):
        o = 0
        for m in members: q = np.zeros((n, 2 * K), bool); q[:, [K * m + i for i in picks]] = True; o = o + s.esd("s", (q & sel[:, None]).ravel(), **k)
        return o
    def w(s, rings): T = lawsum("canonical", ALL)[1]; v = T * s.d["p"][:, 2].sum(0); x = np.zeros(5); x[list(rings)] = v[list(rings)]; return x
rng = np.random.default_rng(8); o_ = np.argsort(SIM["d"]); i_ = np.clip(np.searchsorted(SIM["d"][o_], C["d"]) + rng.integers(-40, 41, n), 0, len(o_) - 1); DEPTH = np.minimum(SIM["dl"][o_][i_], 1600.)
def lawsum(ft, sel, L="1000"): return np.array([RGI((LAW["DP"], LAW["DL"]), LAW[f"{ft}_{L}"][k])(np.c_[np.clip(C["d"], 20, 300), DEPTH])[sel].mean(0) for k in (0, 1)])
bins = lambda d, l1, l2: np.digitize(d, [100, 200]) + 3 * np.clip(((np.log10(10 ** l1 + 10 ** l2) - 10.8) / .15).astype(int), 0, 5)
def stuff(sel, w, ssel):
    """simulated pairs weighted to the real ones in distance and star mass"""
    a, b = np.bincount(bins(C["d"], C["l1"], C["l2"])[sel], minlength=18), np.bincount(bins(SIM["d"], SIM["l1"], SIM["l2"])[ssel], minlength=18); g = np.divide(a, b, out=np.zeros(18), where=b > 0)[bins(SIM["d"], SIM["l1"], SIM["l2"])] * ssel; f = lambda k: ((SIM["pair"] * (g * k)[:, None]).sum(0) @ w) / ((SIM["sum"] * (g * k)[:, None]).sum(0) @ w); return f(1.), np.std([f(SIM["ax"] == a) for a in range(3)])
ROWS = {"main": {}, "d below 150": dict(c=C["d"] < 150, s=SIM["d"] < 150), "d above 150": dict(c=C["d"] >= 150, s=SIM["d"] >= 150), "|dv| below 300": dict(c=C["dv"] < 300, s=SIM["dv"] < 300), "both red": dict(c=C["r1"] & C["r2"], s=SIM["bothred"]), "not both red": dict(c=~(C["r1"] & C["r2"]), s=~SIM["bothred"]), "log star mass above 10.8": dict(c=np.minimum(C["l1"], C["l2"]) > 10.8, s=np.minimum(SIM["l1"], SIM["l2"]) > 10.8), "rings within 400": dict(r=(0, 1, 2)), "rings beyond 250": dict(r=(2, 3, 4)), "sources behind z + 0.3": dict(k="3"), "old sky": dict(c=~C["fresh"]), "fresh sky": dict(c=C["fresh"])}
def row(S, kw, comp=0): sel = kw.get("c", ALL); w = S[kw.get("k", "2")].w(kw.get("r", range(5))); s = S[kw.get("k", "2")]; return sel, w, s.pair(sel, comp=comp) @ w, s.summ(sel) @ w
def word(Q, e, ql, qs):
    top = min(1., qs); lo, hi = (top - Q) / e, (Q - ql) / e
    return "BETWEEN" if lo >= 2 and hi >= 2 else "LESS THAN THE SUM" if lo >= 3 else "LEANS LESS" if lo >= 2 else "ADDS UP, LAW OUT" if hi >= 3 else "LEANS TO ADDING UP" if hi >= 2 else "CANNOT TELL"
if __name__ == "__main__":
    mode = sys.argv[1]; S = {k: Sums(k) for k in "23"}; s = S["2"]; w = s.w(range(5)); R = {}; P(f"SUP1 {mode}: {n:,} pairs; ring weights {np.round(w / w.sum(), 2)}")
    if mode == "checks":
        T = lawsum("canonical", ALL)[1] / 2; ps = np.tile(T, (2 * K * n, 1))
        for q in (1., .71): pl = np.tile(2 * T * q, (n, 1)); a = s.pair(ALL, plant=pl) @ w / (s.summ(ALL, plant=ps) @ w); P(f"(a) planted {q}: {a[0]:.4f} -> {'PASS' if abs(a[0] - q) < .01 else 'FAIL'}")
        a = (s.summ(ALL, range(K // 2)) @ w) / (s.summ(ALL, range(K // 2, K)) @ w); e = je(a[1:]); P(f"(b) singles, first half of the picks over the second: {a[0]:.3f} +- {e:.3f} -> {'PASS' if abs(a[0] - 1) < 3 * e else 'FAIL'}")
        su = s.summ(ALL); P(f"    sum of singles by ring {np.round(su[0], 2)} +- {np.round(je(su[1:]), 2)} Msun/pc^2; law for 1.3 star masses, canonical {np.round(2 * T, 2)}")
        for nm, x in (("pairs", s.pair(ALL, comp=1)), ("singles", s.summ(ALL, comp=1))): d = x[1:] - x[1:].mean(0); cv = (NP - 1) / NP * d.T @ d; c2 = x[0] @ np.linalg.solve(cv, x[0]) * (NP - 7) / (NP - 1); P(f"(c) cross shear of {nm}: chi-square {c2:.1f} for 5, p {chi2.sf(c2, 5):.2f} -> {'PASS' if chi2.sf(c2, 5) > .01 else 'FAIL'}")
        x = s.pair(ALL, comp=1) @ w / (su @ w); P(f"noise on Q from the cross shear of pairs: {je(x[1:]):.3f} (value {x[0]:+.3f})")
        for nm, kw in ROWS.items(): sel, w_, x, y = row(S, kw, 1); P(f"    {nm}: pairs {sel.sum():,}, noise {je((x / y)[1:]):.2f}")
    LQ = {}
    for nm, kw in ROWS.items():
        sel = kw.get("c", ALL); w_ = S[kw.get("k", "2")].w(kw.get("r", range(5))); LQ[nm] = {f: [float(np.divide(*(lawsum(f, sel, L) @ w_))) for L in ("1000", "500", "3000")] for f in FT}; LQ[nm]["stuff"] = [float(v) for v in stuff(sel, w_, kw.get("s", np.ones(len(SIM["d"]), bool)))]
        if mode == "checks": P(f"forecast {nm}: law canonical {LQ[nm]['canonical'][0]:.3f} (0.5 Mpc {LQ[nm]['canonical'][1]:.3f}, 3 Mpc {LQ[nm]['canonical'][2]:.3f}), alt {LQ[nm]['alt'][0]:.3f}; simulated universe {LQ[nm]['stuff'][0]:.3f} +- {LQ[nm]['stuff'][1]:.3f}")
    if mode == "real":
        for nm, kw in ROWS.items():
            sel, w_, x, y = row(S, kw); q = x / y; Q, e = float(q[0]), float(je(q[1:])); R[nm] = dict(n=int(sel.sum()), Q=Q, e=e, law={f: LQ[nm][f] for f in FT}, stuff=LQ[nm]["stuff"], word={f: word(Q, e, LQ[nm][f][0], LQ[nm]["stuff"][0]) for f in FT}); P(f"{nm}: {sel.sum():,} pairs, Q = {Q:.3f} +- {e:.3f}; law {LQ[nm]['canonical'][0]:.2f} / {LQ[nm]['alt'][0]:.2f}, simulated {LQ[nm]['stuff'][0]:.2f} -> {R[nm]['word']['canonical']} / {R[nm]['word']['alt']}")
        a, b = s.pair(ALL), s.summ(ALL); P(f"by ring, pair {np.round(a[0], 2)} +- {np.round(je(a[1:]), 2)}; sum {np.round(b[0], 2)} +- {np.round(je(b[1:]), 2)}; ratio {np.round(a[0] / b[0], 2)} +- {np.round(je(a[1:] / b[1:]), 2)}"); m = s.pair(ALL) @ w / (s.summ(ALL, members=(0,)) @ w); P(f"(e) MUTATE, one member only in the sum: {m[0]:.3f} +- {je(m[1:]):.3f}, twice Q would be {2 * R['main']['Q']:.3f}"); json.dump(R, open("sup1_real.json", "w"), indent=1)
    open(f"sup1_{mode}.out", "w").write("\n".join(OUT) + "\n")
