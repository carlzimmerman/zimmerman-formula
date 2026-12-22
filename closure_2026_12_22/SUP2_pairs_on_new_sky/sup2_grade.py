"""SUP2 step 3 (FROZEN_CRITERIA.md): systems over the sum of their members, for any number of members. python3 -B sup2_grade.py <part>_<sky> checks|real -> sup2_<part>_<sky>_<mode>.out, .json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing.
Per system: signal of the system = shear sum over the weight that as many random points have; signal of the sum = shear sum of all members' singles (each member's mean) over the SAME weight. So a group of four counts its four members, whatever their number and redshift."""
import os, sys, json; os.environ["OPENBLAS_NUM_THREADS"] = "1"; sys.dont_write_bytecode = True; import numpy as np; from scipy.stats import chi2
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.join(HERE, "..", "..", "_external_data", "sup2"); NP = 20; FT = ("canonical", "alt"); RG = [(3, 6), (6, 9), (9, 10), (10, 11), (11, 12)]; OUT = []; ring = lambda a: np.stack([a[..., i:j].sum(-1) for i, j in RG], -1); je = lambda j: np.sqrt((NP - 1) / NP * ((j - j.mean(0)) ** 2).sum(0))
def P(s=""): print(s, flush=True); OUT.append(s)
class Sample:
    def __init__(s, nm, k="2"):
        O = os.path.join(W, nm); s.m = dict(np.load(os.path.join(O, "mem.npz"))); F = np.load(os.path.join(O, f"sums{k}.npz")); s.n = len(s.m["z"]); s.p, s.pr = ring(F["p"]), ring(F["pr"]) / int(F["pNR"]); s.own = s.m["own"]; s.pt = F["ppatch"]; S, R = F["s"], F["sr"]; s.K = S.shape[1]; s.S = np.stack([ring(S[:, i]) for i in range(s.K)], 1); s.R = np.stack([ring(R[:, i]) for i in range(s.K)], 1) / int(F["sNR"]); s.spt = F["spatch"]; s.sid = np.concatenate(s.m["sid"], 1)
        L = np.load(os.path.join(O, "law.npz")); s.pick, s.v = L["pick"], L["v"]
    def cut(s, x): t = np.bincount(s.pt, x[:, 0] * 0, NP); y = np.array([np.bincount(s.pt, x[:, i], NP) for i in range(5)]).T; return np.r_[y.sum(0)[None], y.sum(0)[None] - y]
    def cuts(s, x, q):
        y = np.array([np.bincount(s.spt.ravel(), (x[..., i] * q).ravel(), NP) for i in range(5)]).T; return np.r_[y.sum(0)[None], y.sum(0)[None] - y]
    def sys(s, sel, comp=0, plant=None):
        w = s.cut(s.pr[:, 2] * sel[:, None]); return s.cut(s.p[:, 2] * plant * sel[:, None]) / s.cut(s.p[:, 2] * sel[:, None]) if plant is not None else (s.cut(s.p[:, comp] * sel[:, None]) - s.cut(s.pr[:, comp] * sel[:, None])) / w
    def summ(s, sel, comp=0, use=None, first=False):
        """use: which singles (member, pick); each member keeps the mean of its own singles that are used"""
        u = np.ones(s.sid.shape, bool) if use is None else use; c = u.sum(1); f = np.divide(1., c, out=np.zeros(len(c)), where=c > 0)
        q = u * f[:, None] * sel[s.own][:, None]
        if first: q = q * (np.r_[-1, s.own[:-1]] != s.own)[:, None]
        # the weight of the systems is spread over patches of the systems, the singles over their own patches, both patches left out together
        return (s.cuts(s.S[:, :, comp], q) - s.cuts(s.R[:, :, comp], q)) / s.cut(s.pr[:, 2] * sel[:, None])
    def lawring(s, f, sel): k = sel[s.pick]; return s.v[k, FT.index(f)].mean(0)
    def w(s, rings=range(5)): v = s.lawring("canonical", np.ones(s.n, bool))[1] * s.p[:, 2].sum(0); x = np.zeros(5); x[list(rings)] = v[list(rings)]; return x
def word(Q, e, ql, qs, qg):
    top = min(1., qs); lo, hi = (top - Q) / e, (Q - ql) / e; return "BETWEEN" if lo >= 2 and hi >= 2 else "LESS THAN THE SUM" if lo >= 3 else "LEANS LESS" if lo >= 2 else ("ADDS UP, WHOLE-FIELD LAW OUT" + (" EVEN WITH HOT GAS" if (Q - qg) / e >= 3 else "")) if hi >= 3 else "LEANS TO ADDING UP" if hi >= 2 else "CANNOT TELL"
def stuff(nm, w, sel=lambda S: np.ones(len(S["n"]), bool)): S = dict(np.load(os.path.join(W, f"{nm[0]}_sim.npz"))); k = sel(S); f = lambda q: (S["pair"][q].sum(0) @ w) / (S["sum"][q].sum(0) @ w); return float(f(k)), float(np.std([f(k & (S["ax"] == a)) for a in range(3)]))
if __name__ == "__main__":
    nm, mode = sys.argv[1:3]; A = Sample(nm); ALL = np.ones(A.n, bool); w = A.w(); red = np.bincount(A.own, ~A.m["red"]) == 0; P(f"SUP2 {nm} {mode}: {A.n:,} systems, {len(A.own):,} members; ring weights {np.round(w / w.sum(), 2)}")
    if mode == "checks":
        T = A.lawring("canonical", ALL)[1]
        for q in (1., .71): a = A.sys(ALL, plant=q * T) @ w / (T @ w); P(f"(a) planted {q}: {a[0]:.4f} -> {'PASS' if abs(a[0] - q) < .01 else 'FAIL'}")
        h = np.random.default_rng(5).random(A.sid.max() + 1) < .5; a, b = (A.summ(ALL, use=u) @ w for u in (h[A.sid], ~h[A.sid])); x = a / b; e = je(x[1:]); P(f"(b2) singles split by galaxy: {x[0]:.3f} +- {e:.3f} -> {'PASS' if abs(x[0] - 1) < 3 * e else 'FAIL'}")
        su = A.summ(ALL); P(f"    sum by ring {np.round(su[0], 2)} +- {np.round(je(su[1:]), 2)} Msun/pc^2; law for 1.3 star masses, canonical {np.round(T, 2)}")
        for t, x in (("systems", A.sys(ALL, 1)), ("singles", A.summ(ALL, 1))): d = x[1:] - x[1:].mean(0); cv = (NP - 1) / NP * d.T @ d; c2 = x[0] @ np.linalg.solve(cv, x[0]) * (NP - 7) / (NP - 1); P(f"(c) cross shear of {t}: chi-square {c2:.1f} for 5, p {chi2.sf(c2, 5):.2f} -> {'PASS' if chi2.sf(c2, 5) > .01 else 'FAIL'}")
        x = A.sys(ALL, 1) @ w / (su @ w); P(f"noise on Q from the cross shear of systems: {je(x[1:]):.3f}")
    n3 = A.m["n"] == 3; ROWS = {"main": {}, "exactly three": dict(c=n3, s=lambda S: S["n"] == 3), "not all red": dict(c=~red, s=lambda S: ~S["red"]), "rings within 400": dict(r=(0, 1, 2)), "rings beyond 250": dict(r=(2, 3, 4)), "sources behind z + 0.3": dict(k="3")} if nm[0] == "B" else {"main": {}}; J = {}
    for r, kw in ROWS.items():
        s = Sample(nm, kw["k"]) if "k" in kw else A; c = kw.get("c", ALL); w_ = s.w(kw.get("r", range(5))); N_ = np.bincount(s.own)[c].mean(); L = {f: float((lambda v: (v[0] @ w_) / (v[1] @ w_))(s.lawring(f, c))) for f in FT}; qs, es = stuff(nm, w_, kw.get("s", lambda S: np.ones(len(S["n"]), bool)))
        if mode == "checks": P(f"forecast {r}: {c.sum()} systems; law {L['canonical']:.3f} / {L['alt']:.3f}, with hot gas {L['canonical'] * N_ ** .15:.3f} / {L['alt'] * N_ ** .15:.3f}; simulated {qs:.3f} +- {es:.3f}"); continue
        x = s.sys(c) @ w_ / (s.summ(c) @ w_); Q, e = float(x[0]), float(je(x[1:])); J[r] = dict(n=int(c.sum()), Q=Q, e=e, law=L, gas={f: L[f] * N_ ** .15 for f in FT}, stuff=[qs, es], word={f: word(Q, e, L[f], qs, L[f] * N_ ** .15) for f in FT}); P(f"{r}: {c.sum()} systems, Q = {Q:.3f} +- {e:.3f}; law {L['canonical']:.2f} / {L['alt']:.2f}, with hot gas {L['canonical'] * N_ ** .15:.2f} / {L['alt'] * N_ ** .15:.2f}, simulated {qs:.2f} -> {J[r]['word']['canonical']} / {J[r]['word']['alt']}")
    if mode == "real":
        a, b = A.sys(ALL), A.summ(ALL); P(f"by ring, system {np.round(a[0], 2)} +- {np.round(je(a[1:]), 2)}; sum {np.round(b[0], 2)} +- {np.round(je(b[1:]), 2)}"); x = a @ w / (A.summ(ALL, first=True) @ w); P(f"(f) MUTATE, one member only in the sum: {x[0]:.3f} +- {je(x[1:]):.3f}"); json.dump(J, open(os.path.join(HERE, f"sup2_{nm}.json"), "w"), indent=1)
    open(os.path.join(HERE, f"sup2_{nm}_{mode}.out"), "w").write("\n".join(OUT) + "\n")
