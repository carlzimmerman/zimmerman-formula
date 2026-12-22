#!/usr/bin/env python3
"""NWT14 check of the certificates, written apart from the solver: takes the stored vectors y (certificates.npz), recomputes each floor with plain
loops, and throws random members of each class at it (none may fall below). Also the true law (reading A) with random thin shells holding the whole share.
    nice -n 10 python3 -B nwt14_check.py   -> nwt14_check.out ; exit 0 iff all hold. Information only; kappa = 1/2, 5.41 and L* FITTED."""
import json, math, os, sys
import numpy as np
from nwt14_core import Prob, FEET, NA, NR, RG, LGA, MB, HERE, spread, law
C = np.load(os.path.join(HERE, "certificates.npz")); J = json.load(open(os.path.join(HERE, "nwt14.json"))); out = []; ok = True; rng = np.random.default_rng(2)
def say(n, good, t): global ok; ok &= bool(good); l = f"{'PASS' if good else 'FAIL'}  {n}: {t}"; print(l, flush=True); out.append(l)
for q, f in enumerate(FEET):
    P = Prob(q); kt = [int(np.sum(RG <= P.rta[a])) for a in range(NA)]; w = P.w
    # B, strict set, any shells: h = sum over masses of 5.41 x the largest gain of any shell inside r_ta
    y = C[f"{f}|B|any shells P0"]; h = 0.0
    for a in range(NA): h += 5.41 * max(0.0, max(float(np.dot(y, P.A[a][:, k])) for k in range(kt[a])))
    fl = 2 * float(y @ w) - float(y @ y) - 2 * h; st = J[f]["B"]["any shells P0"]["floor"]; low = 1e9
    for _ in range(300):
        m = np.zeros(48)
        for a in range(NA): k = rng.integers(0, kt[a]); m += 5.41 * rng.uniform() * P.A[a][:, k]
        low = min(low, float(((w - m) ** 2).sum()))
    say(f"{f} B strict, any shells", abs(fl - st) < 1e-6 and low >= fl, f"floor {fl:.3f} (stored {st:.3f}); lowest of 300 random members {low:.1f}")
    # B, strict set, smooth: the gain of each (mass node, radius bin) by hand
    for nm, dex in (("smooth 0.30 dex P0", 0.3), ("smooth 0.15 dex P0", 0.15), ("smooth 0.05 dex P0", 0.05)):
        y = C[f"{f}|B|{nm}"]; nodes = [9.0 + 0.5 * i for i in range(7)]; h = 0.0; nb = 0
        while 10 ** (-dex * (nb + 1)) >= 0.06 - 1e-9: nb += 1
        for g, n in enumerate(nodes):
            gain = 0.0
            for j in range(nb):
                hi, lo = 10 ** (-dex * j), 10 ** (-dex * (j + 1)); c = 0.0
                for a in range(NA):
                    t = max(0.0, 1 - abs(LGA[a] - n) / 0.5) if n < 12.0 or LGA[a] < 12.0 else 1.0
                    if t > 0: c += t * float(y @ (P.A[a] @ spread(lo * P.rta[a], hi * P.rta[a])))
                gain = max(gain, c)
            h += 5.41 * gain
        fl = 2 * float(y @ w) - float(y @ y) - 2 * h; st = J[f]["B"][nm]["floor"]; say(f"{f} B {nm}", abs(fl - st) < 1e-6, f"floor {fl:.3f} (stored {st:.3f}), {'above' if fl > 73.68 else 'under'} the line")
    # A, whole share inside r_ta: the true law on random shells
    st = J[f]["A"]["fraction"]["1.0"]["floor"]; low = 1e9
    for t in range(300):
        m = np.zeros(48); s = rng.uniform(0.05, 1)
        for a in range(NA):
            z = np.zeros(NR); p = rng.dirichlet(np.ones(4)) * 5.41
            for v in p: z[min(kt[a] - 1, int(np.searchsorted(RG, P.rta[a] * rng.uniform(s, 1))))] += v
            m += P.A[a] @ np.diff(law(1 + np.cumsum(z), RG, P.qu / MB[a]) - P.F0[a], prepend=0.0)
        low = min(low, float(((w - m) ** 2).sum()))
    say(f"{f} A whole share inside r_ta", low >= st, f"floor {st:.2f}; lowest of 300 random true members {low:.1f}")
open(os.path.join(HERE, "nwt14_check.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if ok else 1)
