"""DFE1 after the word, no votes: does the fitted model make the whole spread of widths that is seen? Strays switched off beside it, since they could hide slow galaxies.
python3 -W ignore -B dfe1_fitcheck.py canonical|alt      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import dfe1 as D, numpy as np; ft = sys.argv[1]; P = lambda s="": print(s, flush=True); t = D.load(ft); U, O, OS = D.groups(t)
i0 = np.interp(0, D.UG, np.arange(len(D.UG))); i = int(i0); f_ = i0 - i; edge = t["T"][0][2][:, i] * (1 - f_) + t["T"][0][2][:, i + 1] * f_; y = np.log10(t["W50"]) - edge; T = OS & (t["mue"] > 24.3) & (t["rh"] > 1.5); bx = (abs(t["ms"] - 8.02) < .4) & (abs(t["mg"] - 9.12) < .3) & (t["mue"] > 24.2) & (t["mue"] < 25.4) & (t["rh"] > 1.8) & (t["rh"] < 4.7); m = (t["ms"] > 7.62) & (t["ms"] < 8.42) & (abs(t["mg"] - 9.12) < .3)
def model(k, lev, sc, sig, q0, g, follow, n=60):
    """middle and low shares of y on made-up copies of group k; tilt weight q^g; found at 6.5 as in the fit"""
    rg = np.random.default_rng(2); j = np.repeat(np.flatnonzero(k), n); a = min(int((sig - 4) / 2), 3); h = (sig - 4) / 2 - a; q = np.sqrt(D.CI ** 2 * (1 - q0 ** 2) + q0 ** 2); w = q ** g; w /= w.sum(); out = np.full(len(j), np.nan); todo = np.arange(len(j))
    for _ in range(30):
        if not len(todo): break
        c = np.clip(rg.choice(D.CI, len(todo), p=w) + rg.uniform(-.5, .5, len(todo)) / D.NI, 0, .9999); c = np.where(rg.random(len(todo)) < follow, c, rg.random(len(todo)) * .9999); d = lev + sc * rg.normal(size=len(todo)); jj = j[todo]; u = d + .5 * np.log10(np.maximum(1 - t["adc"][jj] * sig ** 2 * 10 ** (-2 * d), .05)) + .5 * np.log10(1 - c * c); W = 10 ** D.at((1 - h) * t["T"][0][a][jj] + h * t["T"][0][a + 1][jj], u[:, None])[:, 0]; x = W + np.hypot(t["eW"][jj], .05 * W) * rg.normal(size=len(todo)); ok = (t["snc"][jj] / np.sqrt(W) + rg.normal(size=len(todo)) > 6.5) & (x > 12); out[todo[ok]] = np.log10(x[ok]) - edge[jj[ok]]; todo = todo[~ok]
    return out[np.isfinite(out)]
q = lambda a: " ".join(f"{v:+.2f}" for v in np.percentile(a, [5, 16, 50, 84])); P(f"== {ft}. y at 5, 16, 50, 84 per cent; share below -0.35")
for lab, k in (("listed", U), ("others as diffuse", T), ("all diffuse", (U & ~(t["mue"] <= 24.3)) | T), ("twins' box, both", (U | OS) & bx), ("bright, box's stars and gas", OS & m & (t["mue"] < 23.7)), ("all others, box's stars and gas", O & m)):
    P(f"   {lab:32s} n {k.sum():3d} seen {q(y[k])}; {np.mean(y[k] < -.35):.2f}")
    for nm, fx in (("random tilts", dict(follow=0.)), ("random tilts, no strays", dict(follow=0., stray=0.)), ("shapes, no strays", dict(stray=0.))):
        r = D.fit(D.Group(t, k, []), 5, dict(fix=fx), nw=28, nstep=400, burn=200); v = {a: b[1] for a, b in r["nuis"].items()}; s = model(k, r["mid"][0], v["scatter"], v["turb"], v["thick"], v["lean"] if "random" not in nm else 0., v["follow"]); P(f"        {nm:24s} level {r['mid'][0]:+.3f} +- {r['sd'][0]:.3f}, spread {v['scatter']:.2f}, strays {v['stray']:.2f}, follow {v['follow']:.2f}, lean {v['lean']:+.1f}: makes {q(s)}; {np.mean(s < -.35):.2f}")
P(D.END)
