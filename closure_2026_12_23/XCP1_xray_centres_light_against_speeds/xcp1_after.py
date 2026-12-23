"""XCP1, AFTER both readings, no vote: is the chance error of ln S honest? The jackknife values one by one, the width of the speed mixture with them, and the same with that width held at the twins' value.
python3 -B -W ignore xcp1_after.py -> xcp1_after.out"""
import sys; sys.argv = ["x"]; from xcp1_data import *; from scipy.optimize import minimize; L_ = []
def say(s): P(s); L_.append(s)
def fixed(H, H2, s2, wid):
    """the speed fit with the width of the mixture held"""
    H, H2 = H[:, :100], H2[:, :100]; h = H * (H.sum() / H2.sum()); E = F.VB[:101]
    def ll(q): sg = np.sqrt(np.exp(q[0]) * s2 + 450.); d = wid * LT; t = sg[:, None] * np.exp(d * F.GX - d * d)[None]; c = (F.erf(E[None, None] / (t[..., None] * 2 ** .5)) * F.GW[None, :, None]).sum(1); p = np.diff(c, axis=1) / c[:, -1:]; f = (1 / (1 + np.exp(-q[1:])))[:, None]; return -(h * np.log((1 - f) * p + f / 100)).sum() + (q[1:] ** 2).sum() * 1e-4
    return minimize(ll, np.r_[0., np.full(5, -2.)], method="L-BFGS-B", bounds=[(-4, 4)] + [(-9, 5)] * 5).x[0]
if __name__ == "__main__":
    Z = json.load(open(HERE + "/zero.json")); NZ = json.load(open(HERE + "/new_zero.json")); out = {}; base = dict(first=.5 * (Z["um"]["main"] + Z["tng"]["main"]), new=.5 * (NZ["um"]["main"]["lnS"] + NZ["tng"]["main"]["lnS"]))
    for t, S, sk in (("first", sky(), ""), ("new", sky(MAIN, "decade", "_sdss"), "_sdss")):
        r = reduce(S, S["w"], S["grp"]); b = solve(r); n = len(r["L"]); J = [solve(r, (np.arange(n) != p) * 1., MAIN, b["q"], e=b["e"]) for p in range(n)]; j = np.array([[q["lnS"], q["q"][1], np.log(q["M"])] for q in J]); se = lambda a: np.sqrt((n - 1) / n * ((a - a.mean()) ** 2).sum()); say(f"{t}: ln S {b['lnS']:+.3f}, mixture {b['q'][1]:.3f} dex; jackknife error of ln S {se(j[:, 0]):.3f}, of the light mass {se(j[:, 2]):.3f}; largest single shifts of ln S {np.round(np.sort(j[:, 0] - b['lnS'])[[0, 1, 2, -3, -2, -1]], 3).tolist()}; widths of the mixture {j[:, 1].min():.3f} to {j[:, 1].max():.3f}")
        th = json.load(open(HERE + ("/new_thin.json" if sk else "/thin.json"))); w0 = {}
        for nm in ("um", "tng"): C = box(nm, S, thin=np.array(th[nm]), sky_=sk); R = reduce(C, C["w"], C["grp"]); w0[nm] = (solve(R, e=b["e"]), R)
        wid = np.mean([w0[nm][0]["q"][1] for nm in w0]); f = lambda r, q, w: (lambda s: fixed(s(r["H"]), s(r["H2"]), q["s2"], wid))(lambda x: np.tensordot(w, x, 1)); s0 = np.mean([f(w0[nm][1], w0[nm][0], np.ones(len(w0[nm][1]["L"]))) for nm in w0]); y = f(r, b, np.ones(n)); jj = np.array([f(r, J[p], (np.arange(n) != p) * 1.) for p in range(n)]); out[t] = (y - s0, se(jj)); say(f"   width held at the twins' {wid:.3f} dex: S0 {np.exp(s0):.3f}, ln S' {y - s0:+.3f} +- {se(jj):.3f} (chance)")
    y, e = (np.array([out[t][i] for t in ("first", "new")]) for i in (0, 1)); m, s = (y / e ** 2).sum() / (e ** -2.).sum(), (e ** -2.).sum() ** -.5; E = np.hypot(s, .094); say(f"join with the width held: ln S' {m:+.3f} +- {s:.3f} (chance), with the common 0.094 E {E:.3f}, {m / E:.2f} errors"); open(HERE + "/xcp1_after.out", "w").write("\n".join(L_) + "\n")
