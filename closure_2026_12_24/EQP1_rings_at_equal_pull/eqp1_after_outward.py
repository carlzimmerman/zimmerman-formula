"""EQP1 after the word, no votes: at equal ordinary pull, rings further out are slow in ALL discs. Star masses? One sample? Does gas share still matter beside it?
python3 -W ignore -B eqp1_after_outward.py   Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.argv = [sys.argv[0], "x"]
import eqp1 as Q; from eqp1 import *
from eqp1_after import redo
from eqp1_after_places import avg
from eqp1_after_local import moved, stars
Q.OUT.clear(); sg = sig(); G = Q.U.A
def out(D, a0, share=False, err=True, cut=None):
    """miss = own level + curve in pull + mass term + d x log(ring over disc length) [+ c x gas share x the same]"""
    Z = table(D, a0); mk = Z["mk"]; W = avg(D, a0, L10(D["r"] / D["Rd"][D["id"].astype(int)])) * mk; X = np.concatenate([W[..., None]] + ([(Z["x"][:, None] * W)[..., None]] if share else []) + [design(Z)[..., 1:]], -1); Vi = np.linalg.inv(cov(Z, sg))
    if cut is not None:
        k = cut(Z); Z = {q: (v[k] if isinstance(v, np.ndarray) and len(v) == len(k) else v) for q, v in Z.items()}; X, Vi = X[k], Vi[k]
    n = 2 if share else 1; r = gls(Z, X, sg, Vi); n0 = gls(Z, X[..., n:], sg, Vi); return r[0][:n], redo(r, slice(0, n), 300).std(0) if err else np.zeros(n), n0[4] - r[4]
if __name__ == "__main__":
    for F in ("canonical", "alt"):
        D = get(); a0 = A0[F]; i = D["id"].astype(int); P(f"== {F}: log speed per factor ten in ring over disc length, at equal pull"); s = lambda q: "{:+.3f} +- {:.3f}, gained {:+.1f}".format(q[0][0], q[1][0], q[2])
        for lab, k in (("all", None), ("SPARC alone", lambda Z: Z["kind"] == 0), ("fresh alone", lambda Z: Z["kind"] == 1), ("gas-poor half", lambda Z: Z["x"] < np.median(Z["x"])), ("gas-rich half", lambda Z: Z["x"] >= np.median(Z["x"])), ("below 10^10.2", lambda Z: Z["m"] < 10.2), ("above 10^10.2", lambda Z: Z["m"] >= 10.2)): P(f"   {lab:24s} {s(out(D, a0, cut=k))}")
        for d in (.1, .2, .3): P(f"   stars {d:+.1f} dex in all     {s(out(stars(D, d), a0))}")
        P(f"   a0 0.1 dex lower, stars +0.2 {s(out(stars(D, .2), a0 * 10 ** -.1))}")
        c, e, g = out(D, a0, share=True); P(f"   with gas share beside it: outward {c[0]:+.3f} +- {e[0]:.3f}, gas share x outward {c[1]:+.3f} +- {e[1]:.3f}")
        for d in (.1, .2): c, e, g = out(stars(D, d), a0, share=True); P(f"      the same, stars {d:+.1f} dex: outward {c[0]:+.3f} +- {e[0]:.3f}, gas share x outward {c[1]:+.3f} +- {e[1]:.3f}")
        T = dict(r=D["r"], Ms=10 ** D["ms"][i], Mg=10 ** D["mg"][i], st=np.maximum(D["st"], 1.), gs=D["gs"]); P("   the same on speeds made by a model, no errors:")
        for lab, v in (("law on stars, gas pulls plainly", .5 * L10(np.maximum(A.P.law(np.maximum(D["st"], 1.), D["r"], a0) ** 2 + D["gs"], 1.))), ("halo, moster", G.D.fore(T, "moster", a0)), ("halo, behroozi", G.D.fore(T, "behroozi", a0))): c = out(dict(D, V=10 ** v), a0, share=True, err=False)[0]; P(f"     {lab:32s} alone {out(dict(D, V=10 ** v), a0, err=False)[0][0]:+.3f}; with gas share: outward {c[0]:+.3f}, gas share x outward {c[1]:+.3f}")
    D = get(); a0 = A0["canonical"]; a = json.load(open(os.path.join(HERE, "eqp1_retune_1.json")))["a"]; rng = np.random.default_rng(79); o = np.array([[*out(E, a0, share=True, err=False)[0], out(E, a0, err=False)[0][0]] for E in (moved(D, fake(D, "NONE", rng, sg, a)) for _ in range(40))]); P("40 made-up skies where the law holds, canonical: outward alone {:+.3f} +- {:.3f}; with gas share: outward {:+.3f} +- {:.3f}, gas share x outward {:+.3f} +- {:.3f}".format(o[:, 2].mean(), o[:, 2].std(), o[:, 0].mean(), o[:, 0].std(), o[:, 1].mean(), o[:, 1].std()))
    P(END); open(os.path.join(HERE, "eqp1_after_outward.out"), "w").write("\n".join(Q.OUT) + "\n")
