"""Step 2: controls. Only shuffled u is used; no real slope is computed or printed."""
from s_lib import *
d, z = load(); Y = split(d, z["y"]); L = split(d, z["lone"]); allin = {s: np.ones(len(Y[s]), bool) for s in SETS}
for foot in A0:
    O = build(d, foot); rng = np.random.default_rng(7)
    for nm, I in (("all", allin), ("LONE", L)):
        H = {s: shuffles(O[s], Y[s], I[s], 100, rng) for s in SETS}; w = np.array([1/H[s].var() for s in SETS]); w /= w.sum()
        H["joined"] = w @ np.array([H[s] for s in SETS])
        for s in H: m, er = H[s].mean(), H[s].std()/10; print(f"{foot} {nm} shuffles {s:6s} mean {m:+.4f} +- {er:.4f} ({m/er:+.1f} errors), one-shuffle spread {er*10:.4f}  {'PASS' if abs(m)<3*er else 'FAIL'}")
    R = {q: [] for q in (0, -.1, .1)}; base = {s: (O[s].fit.copy(), O[s].sp.copy(), O[s].z.copy(), O[s].g) for s in SETS}
    for _ in range(20):
        for q in R: R[q].append([])
        for s in SETS:
            fit, sp, zz, g = base[s]; order = np.argsort(g, kind="stable"); v = np.empty_like(zz); v[order] = zz[np.lexsort((rng.random(len(g)), g))]
            for q in R: R[q][-1].append(O[s].reclean(fit + sp*v + q*O[s].S*Y[s]).slope(Y[s]))
    for q in (-.1, .1):
        g = (np.array(R[q]) - np.array(R[0])).mean(0)/q; gj = g @ w
        print(f"{foot} planted {q:+.2f}: share that comes back (against the same shuffle, nothing planted) one {g[0]:.3f} edge {g[1]:.3f} cf4 {g[2]:.3f} joined {gj:.3f}  {'PASS' if abs(gj-1)<.1 and max(abs(g-1))<.1 else 'FAIL'}")
