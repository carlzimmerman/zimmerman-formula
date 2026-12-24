"""EQP1 after the word, no votes: last checks on 'further out is slower at equal pull'. python3 -W ignore -B eqp1_after_checks.py
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.argv = [sys.argv[0], "x"]
import eqp1 as Q; from eqp1 import *
from eqp1_after import redo
from eqp1_after_places import avg
from eqp1_after_outward import out
Q.OUT.clear(); sg = sig()
def only(D, k): return dict(D, **{q: D[q][k] for q in ("id", "r", "V", "eV", "st", "gs")})
if __name__ == "__main__":
    for F in ("canonical", "alt"):
        D = get(); a0 = A0[F]; i = D["id"].astype(int); u = D["r"] / D["Rd"][i]; s = lambda q: "outward {:+.3f} +- {:.3f}, gas share x outward {:+.3f} +- {:.3f}".format(q[0][0], q[1][0], q[0][1], q[1][1]); P(f"== {F}")
        for lab, k in (("all rings", u > 0), ("beyond 1.5 disc lengths", u >= 1.5), ("beyond 2 disc lengths", u >= 2), ("beyond 3 disc lengths", u >= 3), ("last ring left out", D["r"] < D["last"][i] * .999), ("discs of SPARC without a strong inner pull (below 2 a0)", ~np.isin(i, np.unique(i[(u >= 1) & ((D["st"] + D["gs"]) / D["r"] > 2 * a0)])))): P(f"   {lab:56s} {s(out(only(D, k), a0, share=True))}")
        Z = table(D, a0); mk = Z["mk"]; Vi = np.linalg.inv(cov(Z, sg)); W = avg(D, a0, L10(u)) * mk; X = np.concatenate([W[..., None], design(Z)[..., 1:]], -1); r = gls(Z, X, sg, Vi); g = design(Z, free=False)
        two = gls(dict(Z, y=Z["y"] - X[..., [0, *range(2, X.shape[2])]] @ r[0][[0, *range(2, X.shape[2])]]), g, sg, Vi); n0 = gls(Z, design(Z)[..., 1:], sg, Vi); one = gls(dict(Z, y=Z["y"] - design(Z)[..., 2:] @ n0[0][1:]), g, sg, Vi); us = gls(Z, g, sg, Vi)
        P(f"   the usual reading (gas share x fall of pull): law {us[0][0]:+.3f} +- {redo(us, 0, 300).std():.3f}; with the best curve in pull alone {one[0][0]:+.3f}; with curve and distance outward {two[0][0]:+.3f}")
        G_ = np.array([-1.6, -1.2, -.8, -.4, 0.]); B = BSpline.design_matrix(G_, KN, 3).toarray()[:, 1:]; B = B - B[-1]; P("   the curve in pull that then goes with it: " + ", ".join(f"{q:+.1f}: {v:+.3f}" for q, v in zip(G_, B @ r[0][2:])))
    P(END); open(os.path.join(HERE, "eqp1_after_checks.out"), "w").write("\n".join(Q.OUT) + "\n")
