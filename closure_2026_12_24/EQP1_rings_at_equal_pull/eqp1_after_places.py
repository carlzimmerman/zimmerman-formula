"""EQP1 after the word, no votes: WHICH place, and could something plain make it? python3 -W ignore -B eqp1_after_places.py
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.argv = [sys.argv[0], "x"]
import eqp1 as Q; from eqp1 import *
from eqp1_after import redo, none
sg = sig()
def avg(D, a0, arr, rmin=1., drop=False):
    """per disc and step of pull, laid out exactly as table() does"""
    i = D["id"].astype(int); b = np.maximum(D["st"] + D["gs"], 1.); p = L10(b / D["r"] / a0); ok = (D["r"] >= rmin * D["Rd"][i]) & (p > LO) & (p < HI) & (b > 1) & (D["V"] > 0)
    if drop: ok &= D["r"] < D["last"][i] * .999
    key = i[ok] * 100 + np.floor((p[ok] - LO) / STEP).astype(int); u, inv = np.unique(key, return_inverse=True); v = np.bincount(inv, arr[ok]) / np.bincount(inv); di = u // 100; z = np.zeros((len(D["ms"]), 14)); n = np.zeros(len(D["ms"]), int)
    for a, q in zip(di, v): z[a, n[a]] = q; n[a] += 1
    return z[n >= 2]
def one(D, a0, W=None, nox=False, **kw):
    Z = table(D, a0, **kw)
    if W is not None: Z["t"] = avg(D, a0, W, **kw)
    Vi = np.linalg.inv(cov(Z, sg)); n0 = none(Z, Vi)
    if nox: Z = dict(Z, x=np.ones_like(Z["x"]))
    r = gls(Z, design(Z, w="place"), sg, Vi); return r[0][0], redo(r, 0, 300).std(), n0[4] - r[4]
if __name__ == "__main__":
    for F in ("canonical", "alt"):
        D = get(); a0 = A0[F]; i = D["id"].astype(int); r = D["r"]; P(f"== {F}: one gas term at a time on one free curve; misfit gained over no gas term")
        ti = r / D["V"]; ed = np.zeros(len(D["ms"])); np.maximum.at(ed, i, 0.); rh = 10 ** (0.506 * (D["mg"] - math.log10(1.33)) - 3.293) / 2; b = np.maximum(D["st"] + D["gs"], 1.)
        for lab, W, nx in (("gas share x ring over last ring (the one in the rules)", None, 0), ("gas share x log ring over disc length", L10(r / D["Rd"][i]), 0), ("gas share x log ring over hydrogen radius", L10(r / rh[i]), 0), ("gas share x log ring in kpc", L10(r), 0), ("gas share x log time of one turn", L10(ti), 0), ("gas share x fall of pull", -L10(b / r / a0), 0), ("gas's own part of the pull at the ring, no gas share", D["gs"] / b, 1)):
            c, e, g = one(D, a0, W, nox=bool(nx)); P(f"   {lab:56s} {c:+.3f} +- {e:.3f}, gained {g:+.1f}")
        P("   the one in the rules again:")
        for lab, D2, kw in (("last ring left out", D, dict(drop=True)), ("beyond two disc lengths", D, dict(rmin=2.)), ("pressure added, 10 km/s, gas thinning by e in two disc lengths", dict(D, V=np.sqrt(D["V"] ** 2 + 100. * r / (2 * D["Rd"][i]))), {}), ("stars 0.1 dex heavier in all", dict(D, st=D["st"] * 10 ** .1, ms=D["ms"] + .1), {}), ("stars 0.1 dex lighter in all", dict(D, st=D["st"] * 10 ** -.1, ms=D["ms"] - .1), {})):
            c, e, g = one(D2, a0, **kw); P(f"   {lab:64s} {c:+.3f} +- {e:.3f}, gained {g:+.1f}")
        for lab, k in (("SPARC", D["kind"] == 0), ("fresh", D["kind"] == 1)): Z = table(D, a0, keep=k); Vi = np.linalg.inv(cov(Z, sg)); q = gls(Z, design(Z, w="place"), sg, Vi); P(f"   {lab + ' alone':64s} {q[0][0]:+.3f} +- {redo(q, 0, 300).std():.3f}, gained {none(Z, Vi)[4] - q[4]:+.1f}")
    R = pooled(); v = R["PULL|main"]; P(f"frozen skies with one curve for all: by place at or below -0.055 in {np.mean(v['place'] <= -.055):.1%}, better at or below -7.6 in {np.mean(v['better'] <= -7.6):.1%}")
    W = {}
    for f in sorted(glob.glob(os.path.join(HERE, "eqp1_retune_*.json"))):
        for t, u in json.load(open(f))["R"].items(): W.setdefault(t, []).extend(u)
    P("skies tuned to the usual reading seen (-0.060), 180 each; canonical real: equal pull -0.025, by place -0.055, better -7.6")
    for t, u in W.items(): g = lambda k: np.array([q[k] for q in u]); P(f"   {t:9s} equal pull {g('equal').mean():+.3f} +- {g('equal').std():.3f}, at or above -0.025 in {np.mean(g('equal') >= -.025):.0%} | by place {g('place').mean():+.3f} +- {g('place').std():.3f}, at or below -0.055 in {np.mean(g('place') <= -.055):.0%} | both of these in {np.mean((g('equal') >= -.025) & (g('place') <= -.055)):.1%}")
    P(END); open(os.path.join(HERE, "eqp1_after_places.out"), "w").write("\n".join(Q.OUT) + "\n")
