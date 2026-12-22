#!/usr/bin/env python3
"""GOC1, after the fact (the blind program found that the two innermost shells trade off and go negative): the same fit with no gas share below zero, faded edges cut, zero level measured.
    python3 goc1_nonneg.py -> goc1_nonneg.out (about 25 s).   Changes no word."""
import goc1_edge as G; from goc1_edge import *; from scipy.optimize import nnls
def run(S, lev, turb=False, cf=1.0, m=1.0, n=400, seed=21, core=True, free=False):
    """least squares with every gas share >= 0 and the neighbours' amplitude >= 0; the map's level is taken off beforehand, or left free (free: 1 is added to data and level, so that either sign can come out)"""
    T = S.T - lev / C["A"][S.i][:, None]; D = Stack(C, S.i, T, S.w); c5 = cf * c500(S.M, S.z); rs = np.random.default_rng(seed); K = [rs.integers(len(S.w), size=len(S.w)) for _ in range(n)]; Bt = np.array([D.mean(k) for k in K]); a0 = 0 if core else 2; Bt = Bt[:, a0:]; Lc = np.linalg.cholesky(np.linalg.inv(np.cov(Bt.T))).T; dm = np.diff(nfwm(np.array(SHELLS["frozen"], float), c5)); w = S.w / S.w.sum(); fx = float(w @ S.fx) / CB / m                       # m = true mass over catalogue mass: the X-ray gas stays, its share of the true mass moves
    def one(d, k=slice(None)): X = D.design(k, c5=c5, turb=turb, m=m)[:, a0:]; X, d = (X, d + 1.0) if free else (X[:-1], d); a, r = nnls((Lc @ X.T), Lc @ d); return np.array([(a[:3] * dm[:3]).sum(), a[3], a[4], a[0], a[1], a[2]]), r * r
    q, x2 = one(D.mean()[a0:]); b = np.array([one(Bt[j], K[j])[0] for j in range(n)]); fxb = np.array([(S.w[k] @ S.fx[k]) / S.w[k].sum() for k in K]) / CB / m; return dict(q=q, b=b, x2=x2, fx=fx, fxb=fxb, N=len(S.w))
def rise(o): return o["q"][1] / o["fx"], (o["b"][:, 1] / o["fxb"]).std()
def say(n, o, xray=True, inside=True):
    q, b = o["q"], o["b"]; e = b.std(0); D = q[1] - q[0]; eD = (b[:, 1] - b[:, 0]).std(); t = f"  {n:42s} N {o['N']:4d}  s_out {q[1]:.3f} +- {e[1]:.3f}  s_far {q[2]:.2f} +- {e[2]:.2f}"
    if inside: t += f"  s_in {q[0]:.3f} +- {e[0]:.3f} (shells {q[3]:.2f} {q[4]:.2f} {q[5]:.2f})  out - in {D:+.3f} +- {eD:.3f} ({D / eD:.1f} sigma)"
    if xray: X = q[1] - o["fx"]; eX = (b[:, 1] - o["fxb"]).std(); XN = q[1] - 1.26 * o["fx"]; eN = (b[:, 1] - 1.26 * o["fxb"]).std(); t += f"  against the X-ray gas inside {o['fx']:.3f}: {X:+.3f} ({X / eX:.1f} sigma); against 1.26 times it (the rise X-COP finds in heavy clusters): {XN:+.3f} ({XN / eN:.1f} sigma)"
    P(t + f"  chi2 {o['x2']:.1f}")
if __name__ == "__main__":
    OUT.clear(); P("Written after goc1.out and the blind program were read. Changes no word. No gas share below zero; pixels within 90 arcmin of blank areas cut; zero level -2.81e-7 measured on empty places (goc1_edge.out).")
    with Pool(6) as p: S_, ra, de = tree(p)
    bl = S_ < 1e-7; ii, jj = np.where(bl); BP = xyz(ra[jj], de[ii]); near = cKDTree(xyz(*np.meshgrid(ra, de))[~bl].reshape(-1, 3)); BP = BP[near.query(BP)[0] < math.radians(.4)]
    with Pool(6, initw, (BP,)) as p: keep = np.zeros(len(C["ra"]), bool); keep[IS] = p.map(onplace, IS, chunksize=40)
    LEV = -2.81e-07
    def cutS(kind, lab, **k): S = stack(kind, lab, **k); g = keep[S.i]; return Stack(C, S.i[g], S.T[g], S.w[g])
    R = {}
    for lab in BINS: R[lab] = o = run(cutS("real", lab), LEV); say(lab, o)
    o = run(cutS("real", "light", lohi=(.5e14, 2.5e14)), LEV); say("light and middle together", o); rr = {**{l: rise(R[l]) for l in BINS}, "light and middle": rise(o)}
    P("  outer share over the X-ray gas inside (the catalogue's mass scale nearly drops out): " + ", ".join(f"{l} {a:.2f} +- {b:.2f}" for l, (a, b) in rr.items()) + "; light and middle minus heavy " + (lambda a, b: f"{a[0] - b[0]:+.2f} +- {math.hypot(a[1], b[1]):.2f} ({(a[0] - b[0]) / math.hypot(a[1], b[1]):.1f} sigma)")(rr["light and middle"], rr["heavy"]))
    r = {l: R[l]["q"][0] / R[l]["fx"] for l in BINS}; e = {l: (R[l]["b"][:, 0] / R[l]["fxb"]).std() for l in BINS}; Q = r["light"] / r["heavy"]; eQ = Q * math.sqrt((e["light"] / r["light"]) ** 2 + (e["heavy"] / r["heavy"]) ** 2 + (.05 * math.log(10) * 5 / 3) ** 2); P("  weighed over X-ray gas inside R500: " + ", ".join(f"{l} {r[l]:.2f} +- {e[l]:.2f}" for l in BINS) + f"; light over heavy {Q:.2f} +- {eQ:.2f} (1.38 if light clusters' X-ray gas were read 0.14 dex too low: {(1.38 - Q) / eQ:.1f} sigma away)")
    P("Light bin, variations"); L_ = cutS("real", "light")
    for n, k in (("turbulence bracket", dict(turb=True)), ("concentration x 0.7", dict(cf=.7)), ("concentration x 1.4", dict(cf=1.4)), ("true mass 0.75 of catalogue", dict(m=.75)), ("true mass 1.1 of catalogue", dict(m=1.1)), ("rings inside 0.5 R500 left out", dict(core=False)), ("level one error up", dict(up=1)), ("level left free", dict(free=True))): k = dict(k); lv = LEV + 1e-8 * k.pop("up", 0); say(n, run(L_, lv, **k), inside=k.get("core", True))
    Dd = cutS("dust", "light"); say("dust-deprojected map, same level", run(Dd, LEV)); say("dust-deprojected map, level left free", run(Dd, 0.0, free=True)); o = run(L_, LEV, m=.75); a_, b_ = rise(o); P(f"  outer share over the X-ray gas inside if the true mass is 0.75 of the catalogue's: {a_:.2f} +- {b_:.2f}")
    P("Empty places, the same fit (one draw; the blind program made 100): should give no gas"); say("light, empty places", run(cutS("random", "light"), LEV), xray=False); say("middle, empty places", run(cutS("random", "middle"), LEV), xray=False); open(os.path.join(HERE, "goc1_nonneg.out"), "w").write("\n".join(OUT) + "\n")
