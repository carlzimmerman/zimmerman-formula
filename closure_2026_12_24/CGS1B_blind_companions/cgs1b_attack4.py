#!/usr/bin/env python3
"""CGS1B step 6, after the word: is the change of b with loneliness more than chance? The same redraws of galaxies through all nested samples; and b round the hosts that a stricter cut throws out.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os; sys.dont_write_bytecode = True
import numpy as np, cgs1b_lib as L, cgs1b_attack as A
out = []; say = lambda *a: (print(*a, flush=True), out.append(" ".join(map(str, a)))); RAD = (300., 500., 700., 1000., 1500.); HC = [L.hosts(lone=r) for r in RAD]; fs = [A.fitb(h, c) for h, c in HC]; P = [f.run(tol=1e-5) for f in fs]; b = np.array([p[f.ib] for p, f in zip(P, fs)]); rng = np.random.default_rng(6); B = []
for _ in range(120): w = rng.poisson(1, 383620).astype(float); B.append([f.run(w[h["row"]][f.i])[f.ib] for f, (h, c) in zip(fs, HC)])
B = np.array(B); say("nothing heavier within", RAD, "kpc: b", b.round(4), "+-", B.std(0).round(4))
for j in (0, 2, 3, 4): say(f"   {RAD[j]:.0f} against 500 kpc: {b[j] - b[1]:+.4f} +- {(B[:, j] - B[:, 1]).std():.4f}")
h, c = HC[1]; i = c["h"]
for r in (2, 3, 4): k = np.isin(h["row"][i], HC[r][0]["row"]); f, g = A.fitb(h, c, k), A.fitb(h, c, ~k); q, e, d = A.boot([f, g], len(h["mb"])); say(f"   hosts of the main sample with nothing heavier within {RAD[r]:.0f} kpc: b {q[0]:+.4f} +- {e[0]:.4f} (n {k.sum()}); with something heavier between 500 and {RAD[r]:.0f} kpc: {q[1]:+.4f} +- {e[1]:.4f} (n {(~k).sum()})")
h, c = HC[3]; a = c["am"]; q, e, d = A.boot([A.fitb(h, c, a < 4), A.fitb(h, c, a >= 4)], len(h["mb"])); say(f"   lone within 1000 kpc: companions at 3 to 4 arcmin {q[0]:+.4f} +- {e[0]:.4f}, beyond 4 {q[1]:+.4f} +- {e[1]:.4f}")
open(os.path.join(L.HERE, "cgs1b_attack_4.out"), "w").write("\n".join(out) + A.END)
