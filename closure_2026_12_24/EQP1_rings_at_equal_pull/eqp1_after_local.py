"""EQP1 after the word, no votes: at equal ordinary pull, do rings fall short by how much of the pull there comes from GAS? What plain errors would make of it, and what other models say.
python3 -W ignore -B eqp1_after_local.py   Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.argv = [sys.argv[0], "x"]
import eqp1 as Q; from eqp1 import *
from eqp1_after import redo, none
from eqp1_after_places import avg
Q.OUT.clear(); sg = sig(); G = Q.U.A
def local(D, a0, err=True, keep=None):
    """c: miss = own level + one curve in pull + mass term + c x (gas's part of the ring's ordinary pull)"""
    Z = table(D, a0, keep=keep); b = np.maximum(D["st"] + D["gs"], 1.)
    if keep is None: Z["t"] = avg(D, a0, D["gs"] / b)
    else:
        full = table(D, a0); W = avg(D, a0, D["gs"] / b); ids = lambda k: np.flatnonzero(np.bincount(D["id"].astype(int), minlength=len(D["ms"])) > 0); have = good(D, a0); Z["t"] = W[keep[have]]
    Vi = np.linalg.inv(cov(Z, sg)); n0 = none(Z, Vi); Z = dict(Z, x=np.ones_like(Z["x"])); r = gls(Z, design(Z, w="place"), sg, Vi); return r[0][0], redo(r, 0, 300).std() if err else 0., n0[4] - r[4]
def good(D, a0):
    i = D["id"].astype(int); b = np.maximum(D["st"] + D["gs"], 1.); p = L10(b / D["r"] / a0); ok = (D["r"] >= D["Rd"][i]) & (p > LO) & (p < HI) & (b > 1) & (D["V"] > 0); u = np.unique(i[ok] * 100 + np.floor((p[ok] - LO) / STEP).astype(int)) // 100; return np.flatnonzero(np.bincount(u, minlength=len(D["ms"])) >= 2)
def stars(D, d): return dict(D, st=D["st"] * 10 ** d, ms=D["ms"] + d)
def moved(D, F):
    i = D["id"].astype(int); s, g, d = F["es"], F["eg"], F["dd"]; return dict(D, V=F["V"], st=D["st"] * 10 ** (s + d)[i], gs=D["gs"] * 10 ** (g + d)[i], ms=D["ms"] + s + 2 * d, mg=D["mg"] + g + 2 * d, r=D["r"] * 10 ** d[i], Rd=D["Rd"] * 10 ** d, last=D["last"] * 10 ** d)
if __name__ == "__main__":
    for F in ("canonical", "alt"):
        D = get(); a0 = A0[F]; i = D["id"].astype(int); K = D["kind"]; m = L10(10 ** D["ms"] + 10 ** D["mg"]); s = lambda q: "{:+.3f} +- {:.3f}, gained {:+.1f}".format(*q); P(f"== {F}: real discs, gas's part of the ring's pull"); P(f"   all                       {s(local(D, a0))}")
        for lab, k in (("SPARC alone", K == 0), ("fresh alone", K == 1), ("below 10^10.2", m < 10.2), ("above 10^10.2", m >= 10.2)): P(f"   {lab:25s} {s(local(D, a0, keep=k))}")
        for d in (-.1, .1, .2, .3): P(f"   stars {d:+.1f} dex in all      {s(local(stars(D, d), a0))}")
        for lab, k in (("fresh stars +0.1", 1), ("fresh stars +0.2", 1), ("SPARC stars +0.1", 0), ("SPARC stars +0.2", 0)): d = float(lab[-3:]) * (K == k); P(f"   {lab:25s} {s(local(stars(dict(D), 0.) | dict(st=D['st'] * 10 ** d[i], ms=D['ms'] + d), a0))}")
        P("   the same reading on speeds made by a model, no errors:")
        T = dict(r=D["r"], Ms=10 ** D["ms"][i], Mg=10 ** D["mg"][i], st=np.maximum(D["st"], 1.), gs=D["gs"])
        mod = {"law on stars, gas pulls plainly": .5 * L10(np.maximum(A.P.law(np.maximum(D["st"], 1.), D["r"], a0) ** 2 + D["gs"], 1.))}
        for q in ("moster", "behroozi", "lensing"): mod["halo, " + q] = G.D.fore(T, q, a0)
        for lab, v in mod.items(): E = dict(D, V=10 ** v); P(f"   {lab:32s} {local(E, a0, err=False)[0]:+.3f}   (usual reading {reads(table(E, a0), sg)['raw']:+.3f}, by place {reads(table(E, a0), sg)['place']:+.3f})")
    D = get(); a0 = A0["canonical"]; a = json.load(open(os.path.join(HERE, "eqp1_retune_1.json")))["a"]; rng = np.random.default_rng(77); P("made-up skies, 40 each, canonical, every listed error of mass, distance, tilt and speed in them:")
    for t in ("NONE", "PULL", "GASPLACE"): c = np.array([local(moved(D, fake(D, t, rng, sg, a)), a0, err=False) for _ in range(40)]); P(f"   {t:9s} {c[:, 0].mean():+.3f} +- {c[:, 0].std():.3f}, lowest {c[:, 0].min():+.3f}; gained {c[:, 2].mean():.1f}, most {c[:, 2].max():.1f}")
    P(END); open(os.path.join(HERE, "eqp1_after_local.out"), "w").write("\n".join(Q.OUT) + "\n")
