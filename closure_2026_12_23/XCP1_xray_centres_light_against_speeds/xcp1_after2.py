"""XCP1, AFTER both readings, no vote: how much of ln S' hangs on where the galaxies are (their number profile), which missing redshifts in crowded centres could change.
python3 -B -W ignore xcp1_after2.py -> xcp1_after2.out"""
import sys; sys.argv = ["x"]; from xcp1_data import *; L_ = []
def say(s): P(s); L_.append(s)
if __name__ == "__main__":
    s1 = lambda r, k: r[k].sum(0); tot = {}
    for t, S, sk in (("first", sky(), ""), ("new", sky(MAIN, "decade", "_sdss"), "_sdss")):
        r = reduce(S, S["w"], S["grp"]); b = solve(r); th = json.load(open(HERE + ("/new_thin.json" if sk else "/thin.json"))); T = {}
        for nm in ("um", "tng"): C = box(nm, S, thin=np.array(th[nm]), sky_=sk); R = reduce(C, C["w"], C["grp"]); T[nm] = (R, solve(R, e=b["e"]))
        den = lambda q: (lambda N: (N[:, 0] - N[:, 1]) / (np.pi * np.diff(q["er"] ** 2)))(s1(q, "N")); d0 = den(r); say(f"{t}: number of galaxies per area, sky over twins, rings {np.round(ER, 2).tolist()} R200X, scaled to 1 over all")
        for nm in T: d = den(T[nm][0]); a = np.diff(ER ** 2); q = (d0 / (d0 * a).sum()) / (d / (d * a).sum()); say(f"   {nm}: {np.round(q, 2).tolist()}")
        say(f"   profile (inner slope, kpc of the bend) sky {b['nu'][0]:.2f} {b['nu'][1]:.0f}; twins " + ", ".join(f"{T[n][1]['nu'][0]:.2f} {T[n][1]['nu'][1]:.0f}" for n in T)); s0 = np.mean([T[n][1]["lnS"] for n in T]); f = lambda M, c, nu: F.speedfit(s1(r, "H"), s1(r, "H2"), F.spread2(nu, M * MR, c, 0., 0., r["ev"]), 4, F.MAIN)[0][0]
        y = {"as read": b["lnS"] - s0, "galaxies placed as in the twins": np.mean([f(b["M"], b["c"], T[n][1]["nu"]) for n in T]) - s0, "inner ring slope: no fibre correction": None}
        S3 = dict(S, cp=np.ones(len(S["I"]))); y["inner ring slope: no fibre correction"] = solve(reduce(S3, S["w"], S["grp"]))["lnS"] - s0; S4 = dict(S, cp=S["cp"] * np.where(S["R"] < .3, .7, 1.)); y["three galaxies in ten more missing inside 0.3 R200X"] = solve(reduce(S4, S["w"], S["grp"]))["lnS"] - s0; tot[t] = y; [say(f"   {k}: ln S' {v:+.3f}") for k, v in y.items()]
        say("   speeds alone, plain spread by ring (galaxies within 2.5 V200X less a flat floor), over V200X: " + "; ".join(f"{n} {np.round((lambda H: np.sqrt((((H - H[:, 75:].mean(1)[:, None]) * (F.VB[:-1] + 20) ** 2)[:, :62]).sum(1) / (H - H[:, 75:].mean(1)[:, None])[:, :62].sum(1)) / V0)(s1(q, 'H')), 3).tolist()}" for n, q in (("sky", r), ("um", T["um"][0]), ("tng", T["tng"][0]))))
    e = np.array([.090, .245]); w = e ** -2 / (e ** -2.).sum(); say("join (weights of the reading): " + "; ".join(f"{k} {w[0] * tot['first'][k] + w[1] * tot['new'][k]:+.3f}" for k in tot["first"])); open(HERE + "/xcp1_after2.out", "w").write("\n".join(L_) + "\n")
