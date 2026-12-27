"""LCC18, for the correction of 2026-12-27 on LCC15's page: do the two number worlds of LCC15 cross moments that its theorems do not reach across? BY NUMBERS.
LCC15's own program (lcc15_world.py, taken as it is) counted only at how many places the flux passes the threshold, where the push sets in. The push's rule has a second bend, at 1 + eps/(1 - D0) thresholds (see lcc18_bends.py). Here both are counted, at 21 moments of the 0.2 / H for which that program follows each world, with the least slope of the flux there, and the heights of the flux's peaks.
A peak that comes down to a bend between two moments makes the count there fall by two, while the slope goes to zero just before.
It proves nothing. Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED; footings never pooled. Run: python3 -B lcc18_bends_lcc15.py"""
import contextlib, io, types
from pathlib import Path
import numpy as np

old = types.ModuleType("lcc15")
with contextlib.redirect_stdout(io.StringIO()): exec(compile((Path(__file__).resolve().parent.parent / "LCC15_worlds_made_of_flat_sheets/lcc15_world.py").read_text(), "lcc15_world", "exec"), old.__dict__)   # its own tests run too; their lines are in lcc15_world.out
crossed = {}
for name, (kw, start) in old.cases.items():
    W = old.World(48, **kw); s = old.start(W, **start); z = W.slice(s); second = 1 + kw["eps"] / (1 - kw["th"]); y = np.arange(6000) * W.A / 6000; at = W.at(y); before = None; crossed[name] = []
    print(f"{name}: a0 {kw['a0']}, D0 {kw['th']}, eps {kw['eps']}; second bend at {second:.3f} thresholds")
    for i in range(21):
        D = 4 * np.pi * old.G * np.abs(at @ z["p"]) / kw["a0"] / kw["th"]; g = np.abs(np.gradient(D, W.A / 6000)); row = []
        for lev in (1, second): e = np.nonzero((D > lev) != (np.roll(D, -1) > lev))[0]; row.append((len(e), g[e].min() if len(e) else np.nan))
        top = np.nonzero((D > np.roll(D, 1)) & (D >= np.roll(D, -1)) & (D > 1))[0]
        print(f"  t = {i / 100:.2f}/H: the flux passes the threshold at {row[0][0]} places, least slope {row[0][1]:.2f}; the second bend at {row[1][0]}" + (f", {row[1][1]:.2f}" if row[1][0] else "") + "; peaks, in thresholds: " + ", ".join(f"{D[j]:.3f} at height {y[j]:.2f}" for j in top))
        if before and row[0][0] != before[0]: crossed[name].append(("the threshold", (i - 1) / 100, i / 100))
        if before and row[1][0] != before[1]: crossed[name].append(("the second bend", (i - 1) / 100, i / 100))
        before = (row[0][0], row[1][0])
        if i < 20: s, z = old.follow(W, s, 0.01, 1)[:2]
for name, c in crossed.items(): print(f"{name}: " + ("no peak comes to a bend between these moments" if not c else "; ".join(f"a peak sinks through {b} between {p:.2f}/H and {q:.2f}/H" for b, p, q in c)))
