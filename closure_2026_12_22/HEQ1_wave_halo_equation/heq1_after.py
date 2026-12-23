#!/usr/bin/env python3
"""HEQ1, added after the words, no vote: (1) the Milky Way's halo inside the usual scatter of halo masses, (2) what a0 the measured discs themselves ask for, small to large, beside what these halos give.
    NWT33_DIR=<scratch mirror> python3 -B heq1_after.py  -> heq1_after.out.   Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math
HERE = os.path.dirname(os.path.abspath(__file__)); s = open(os.path.join(HERE, "heq1_tight.py")).read(); a = s.index("for f in N.FEET:\n    W["); exec(compile(s[:a].replace('P("HEQ1 A1', 'P("HEQ1 after the words. Same functions as A1'), os.path.join(HERE, "heq1_tight.py"), "exec"))
W["pub"] = W["R"].published() + BR; S_ = W["S"]
P("1. Milky Way (tightened halo) by halo mass, 0 = the counted mean for its ordinary mass; the usual scatter is 0.15 to 0.2 dex")
for d in (-0.4, -0.3, -0.2, -0.1, 0.0, 0.1):
    m = o["milky"]("canonical", cs=10 ** d); P(f"  {d:+.1f} dex: {m['word']}; V(8.1), V(20) {', '.join(f'{x:.0f}/{y:.0f}' for x, y in m['V'])}; against: {m['against'] or 'none'}")
P("2. Best a_e (m/s^2) in g^2/(a_e + g) = g_ordinary, star scale 0.5 for every galaxy, the grader's weights; error from 200 redraws of the galaxies"); go = 10 ** S["GO"]; gt = o["felt"](S["GB"], N.GC1, 1e-10)[:, k]; mb = np.log10(S["Mb"][:, k]); gal = np.repeat(np.arange(len(S["i0"])), np.diff(np.append(S["i0"], len(S["GO"])))); rng = np.random.default_rng(1)
for lo, hi in ((0, 9.5), (9.5, 10.5), (10.5, 20), (0, 20)):
    q = ok & (mb >= lo) & (mb < hi); ids = np.unique(gal[q]); w0 = S["W"][:, k]; t = []
    pts = {i: np.where(q & (gal == i))[0] for i in ids}; av = np.linspace(-11.2, -9.2, 401); C = np.array([[float(np.sum(w0[p] * (S["GO"][p] - np.log10(law(b[p], 10 ** x))) ** 2)) for x in av] for p in pts.values()])
    boot = [av[int(np.argmin(C[rng.integers(0, len(ids), len(ids))].sum(0)))] for _ in range(200)]; ob = own(go[q], b[q], w0[q]); h = own(gt[q], b[q], w0[q])
    P(f"  log ordinary mass {lo} to {hi} ({len(ids)} galaxies): measured {ob[0]:.2e} (log error {np.std(boot):.3f}, spread {ob[1]:.3f}); halos tightened {h[0]:.2e}")
open(os.path.join(HERE, "heq1_after.out"), "w").write("\n".join(OUT) + "\n")
