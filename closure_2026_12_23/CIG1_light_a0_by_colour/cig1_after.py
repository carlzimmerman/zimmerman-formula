"""CIG1 after the fact, no vote: is the shift of the blue star masses a better mass or a side effect of how the lenses were picked? Third star masses (Wisconsin, GAMA) and weighed masses (MaNGA JAM) from WFI14's table, both CHI2 halves, a0 on Wisconsin's masses.
python3 -W ignore -B cig1_after.py masses|a0 -> cig1_after_<what>.out"""
import sys; from cig1_lib import *; import numpy as np
what = sys.argv[1]; OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
c = catalogue(); R = match(REAL); new = R["lm"]; T = np.load(os.path.join(EXT if "EXT" in globals() else W.EXT, "wfi14", "masses.npz")); n = len(c["lm"]); third = {}
for k in ("B", "C", "J"): third[k] = np.full(n, np.nan); third[k][T["row"]] = T[k]
own = (c["fl"] == 0) & (c["z"] > .05) & (c["z"] < .30); old_ = c["lm"]; lens = np.zeros(n, bool)
for nm in SKIES: lens[sky(nm).k] = True
def m(x): x = x[np.isfinite(x)]; return f"{np.median(x):+.3f} +- {1.25 * 1.4826 * np.median(np.abs(x - np.median(x))) / math.sqrt(len(x)):.3f} ({len(x):,})" if len(x) > 20 else f"few ({len(x)})"
if what == "masses":
    P("CIG1 after the fact (no vote). Medians in dex, number of galaxies in brackets. old: DESI group catalogue (FastSpecFit), new: CIGALE. Galaxies with DESI's own redshift, z 0.05 to 0.30")
    P("\n1. New less old, all galaxies of the catalogue, picked in three ways. If the shift were only a different scale it would be the same in all three; if it were only scatter of the old masses it would turn round when picked by the new")
    for q, cn in ((0, "blue"), (1, "red")):
        g = own & (c["q"] == q) & np.isfinite(new)
        for lab, x in (("old", old_), ("mean of both", (old_ + new) / 2), ("new", new)): P(f"   {cn:4s} picked by {lab:12s} " + " | ".join(f"{a} to {b}: {m((new - old_)[g & (x >= a) & (x < b)])}" for a, b in ((10., 10.3), (10.3, 10.6), (10.6, 10.9), (10.9, 11.2), (11.2, 11.7))))
    P("\n2. Third masses round our own lenses (picked by the old mass). Zero points of the scales differ, so read blue against red")
    for k, kn in (("B", "Wisconsin"), ("C", "GAMA")):
        for q, cn in ((0, "blue"), (1, "red")): g = lens & (c["q"] == q) & np.isfinite(new) & np.isfinite(third[k]); P(f"   {kn:9s} {cn:4s}: less old {m((third[k] - old_)[g])}; less new {m((third[k] - new)[g])}")
    P("\n3. Weighed galaxies (MaNGA, stars and whatever dark matter lies inside one half-light radius), whole catalogue, log weighed mass 10.4 to 11.7, z below 0.15")
    for q, cn in ((0, "blue"), (1, "red")):
        g = (c["fl"] == 0) & (c["q"] == q) & np.isfinite(new) & np.isfinite(third["J"]) & (third["J"] > 10.4) & (third["J"] < 11.7); d, e = (old_ - third["J"])[g], (new - third["J"])[g]; s = lambda x: np.subtract(*np.percentile(x, [84, 16])) / 2; P(f"   {cn:4s}: old less weighed {m(d)}, scatter {s(d):.3f}; new less weighed {m(e)}, scatter {s(e):.3f}")
    P("\n4. The two halves of the lenses by CHI2 of the CIGALE fit")
    for q, cn in ((0, "blue"), (1, "red")):
        g = np.flatnonzero(lens & (c["q"] == q) & np.isfinite(new)); md = np.median(R["x2"][g])
        for lab, h in (("below", R["x2"][g] < md), ("above", R["x2"][g] >= md)): k = g[h]; P(f"   {cn:4s} {lab} {md:.2f}: z {np.median(c['z'][k]):.3f}, magnitude {np.median(c['ap'][k]):.2f}, old mass {np.median(old_[k]):.2f}, new less old {m((new - old_)[k])}, Wisconsin less new {m((third['B'] - new)[k])}")
else:
    P("CIG1 after the fact (no vote): a0 in 1e-10 with other masses and other halves; red star masses times 1.0; same light, same fit")
    L = Light("real"); by = lambda v: {nm: v[sky(nm).k] for nm in SKIES}; hb = {nm: np.isfinite(third["B"][sky(nm).k]) & np.isfinite(new[sky(nm).k]) for nm in SKIES}
    def go(lab, mass, keep=None):
        b, r = fit(L, mass, "blue", keep), fit(L, mass, "red", keep); a = ask(b, r); P(f"   {lab:58s} blue {sum(b['n'].values()):6,d}: {10 ** b['la']:.2f} (log error {b['s']:.3f}) | red {sum(r['n'].values()):6,d}: {10 ** r['la']:.2f} ({r['s']:.3f}) | red less blue {a['D']:+.3f} +- {a['sD']:.3f}")
    go("new masses, all matched (the reading)", by(new)); go("old masses, same lenses", by(np.where(np.isfinite(new), old_, np.nan)))
    go("lenses with a Wisconsin mass: new", by(new), hb); go("lenses with a Wisconsin mass: old", by(old_), hb); go("lenses with a Wisconsin mass: Wisconsin", by(third["B"]), hb)
    md = {q: np.median(R["x2"][lens & (c["q"] == q) & np.isfinite(new)]) for q in (0, 1)}; hi = R["x2"] >= np.where(c["q"] == 1, md[1], md[0]); go("CHI2 above the median of the colour (the other half)", by(new), {nm: hi[sky(nm).k] for nm in SKIES}); go("CHI2 below the median", by(new), {nm: ~hi[sky(nm).k] for nm in SKIES})
    go("CHI2 below the median, old masses", by(old_), {nm: ~hi[sky(nm).k] & np.isfinite(new[sky(nm).k]) for nm in SKIES}); go("CHI2 above the median, old masses", by(old_), {nm: hi[sky(nm).k] & np.isfinite(new[sky(nm).k]) for nm in SKIES})
P("\nCIG1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."); open(os.path.join(os.path.dirname(os.path.abspath(__file__)), f"cig1_after_{what}.out"), "w").write("\n".join(OUT) + "\n")
