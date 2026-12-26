"""WBM19: WBM18's sum, tables and fit with the outer orbits' own law of sizes (`wbm19_sizes.py`). argv: counts | part SEED | sum | kicks KIND UC
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "WBM18_a_reading_without_orbit_shapes"))
import wbm18_lib as V, wbm18_fit as F, wbm18_tables as T; from wbm18_fit import *; sys.path.insert(0, str(REPO / "closure_2026_12_25" / "WBM17_pairs_with_a_solved_star")); import wbm17_lib as L
HERE = Path(__file__).resolve().parent; OUT9 = REPO / "_external_data" / "wbm19"; Q_ = np.load(OUT9 / "sizes.npz"); X0, EX = Q_["x"], Q_["ex"]
SIZES9 = {"main": tuple(X0), "steep": tuple(X0 + EX), "flat": tuple(X0 - EX)}
V._N = None; V.OUT = OUT9; T.OUT = OUT9; F.OUT = OUT9; F.SIZES = SIZES9; T.SIZES = SIZES9; F.TAB = None


def counts9():
    f = OUT9 / "counts.npz"; N = Counts(size=SIZES9["main"], n=200_000)
    if not f.exists(): Q = [Counts(size=SIZES9["main"], n=6_000_000, seed=70 + i) for i in range(4)]; np.savez(f, k=np.mean([q.k_ for q in Q], 0), C=np.mean([q.C_ for q in Q], 0))
    z = np.load(f); N.k_, N.C_ = z["k"], z["C"]; return N


V.counts = F.counts = T.counts = counts9
LIB = REPO / "_external_data" / "wbm18"


class Lib9(F.Lib):
    def __init__(self, foot): z = np.load(LIB / ("lib_%s.npz" % foot)); self.d = {k: z[k] for k in z.files}; self.ls = np.log(self.d["s"])
F.Lib = Lib9; F.SIZE = SIZES9["main"]


def sample(errmax=.15, smin=1., smax=30., motion=False):
    D = dict(np.load(OUT9 / "table.npz")); q = (D["err"] < errmax) & (D["s"] > smin) & (D["s"] < smax) & D["new"]
    if motion: z = np.load(OUT9 / "locked_motion.npz"); assert np.array_equal(z["id1"], D["id1"]); D["dv"] = z["dv"]
    return join(L.dress({k: v[q] for k, v in D.items()}))


def made(D, foot, truth, rng, **kw): kw.setdefault("size", SIZES9["main"]); kw.setdefault("k2", 1.17); return F.sky(D, foot, truth, rng, **kw)


def kicks9(D, kind, foot, uc=UC):
    """what one further hidden star does, made-up skies only, with the outer orbits' own law of sizes"""
    Z = []
    for tr in (0, 1):
        g = OUT9 / ("kick_%s_%s%d.npz" % (kind, foot, tr))
        if not g.exists(): h, st, t = kick(D, counts9(), foot, tr, slow=kind == "slow", reps=300, size=SIZES9["main"]); np.savez(g, h=h, st=st, t=t)
        Z.append(np.load(g))
    j = UCS.index(uc); return (np.array([z["h"][j] for z in Z]), np.array([z["st"][j] for z in Z])), np.array([z["t"] for z in Z])


if __name__ == "__main__":
    if sys.argv[1] == "counts": N = counts9(); x = np.array([1, 2, 5, 15, 30]); print("k at 1, 2, 5, 15, 30 kAU", np.round(N.k(x), 2), "C", np.round(N.C(x), 3))
    if sys.argv[1] == "part": T.part(int(sys.argv[2]))
    if sys.argv[1] == "sum":
        P_ = sorted(OUT9.glob("part_*.npz")); Z = [np.load(f) for f in P_]; S = lambda q: T.finish(sum(z["H"] for z in q), sum(z["Y"] for z in q)); A = S(Z); a, b = S(Z[::2]), S(Z[1::2]); np.savez(OUT9 / "tables.npz", T=A, LX=T.LX, RM=T.RM); m = (T.LX > np.log(.1)) & (T.LX < np.log(4)); print("parts", len(P_), "halves differ (rms): Newton's level %.4f, boost can %.4f, alt %.4f" % tuple(np.sqrt(np.mean((f(a) - f(b))[:, m] ** 2)) for f in (lambda t: t[0, 0, 0], lambda t: t[1, 0, 0] / t[0, 0, 0], lambda t: t[2, 0, 0] / t[0, 0, 0])))
        for x in (.3, 1, 2): i = np.argmin(abs(T.LX - np.log(x))); print("s/r_M %.1f: boost can %s alt %s (four shapes)" % (x, np.round(A[1, 0, :, 3, i] / A[0, 0, :, 3, i] - 1, 3), np.round(A[2, 0, :, 3, i] / A[0, 0, :, 3, i] - 1, 3)))
    if sys.argv[1] == "kicks": D = sample(); [kicks9(D, sys.argv[2], f) for f in ("can", "alt")]; print("kicks", sys.argv[2], "ready")
