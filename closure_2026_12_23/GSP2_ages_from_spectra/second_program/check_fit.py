#!/usr/bin/env python3
"""GSP2, blind second program: counts, and the fit on planted slopes. No real speed is used. Run: python3 -B check_fit.py"""
from common import *

say = Say()
R = {}
for i, w in enumerate(("fashi", "alfalfa")):
    t = load(w)
    q = t["use"]
    fib = t["fib"] >= 0
    say(f"{w}: {len(q)} discs; a fibre within 3 arcsec and 500 km/s {int(fib.sum())}; kept {int(q.sum())}; one fibre for two discs: {int(fib.sum() - len(set(t['fib'][fib])))}; atlas colour missing among kept {int((t['gra'][q] == 0.6).sum())}")
    p = lambda a: "/".join(f"{b:.2f}" for b in np.percentile(a, (16, 50, 84)))
    say(f"  kept: log ordinary mass {p(t['mb'][q])}, D {p(t['D'][q])} Mpc, Dn4000 {p(t['d'][q])}, its error {p(t['ed'][q])}, signal to noise {p(t['sn'][q])}, colour {p(t['c'][q])}, log size {p(t['s'][q])}")
    say(f"  not kept: log ordinary mass {p(t['mb'][~q])}, D {p(t['D'][~q])}, gas share {p(t['x'][~q])}; kept gas share {p(t['x'][q])}")
    D = Design(t["mb"][q], cols_of(t, q))
    rng = rng_for(1, i)
    plant = np.array([-0.063, -0.09, 0.27, 0.15])
    for bend in (0.0, 0.05, 0.3):
        y0 = plant[0] * t["x"] + plant[1] * t["s"] + plant[2] * t["d"] + plant[3] * t["c"] + bend * (t["mb"] - 10) ** 2
        o = []
        for _ in range(20):
            y = y0 + rng.normal(size=len(q)) * 0.08
            bad = rng.random(len(q)) < 0.05
            y = y + bad * rng.normal(size=len(q)) * 0.5                   # one in twenty is far off
            o.append(D.one("A2", y[q]))
        o = np.array(o)
        say(f"  planted (gas share, size, age, colour) {' '.join(f'{a:+.3f}' for a in plant)}, one in twenty far off, mass trend bent by {bend:.2f} per dex squared; back as " + " ".join(f"{a:+.3f}+-{b:.3f}" for a, b in zip(o.mean(0), o.std(0) / 20 ** 0.5)))
    y = y0 + rng.normal(size=len(q)) * 0.08
    say(f"  one column: this fit {D.one('B0', y[q])[0]:+.5f}, gsh1.beta {S.beta(y[q], t['x'][q], t['mb'][q]):+.5f}")
    n = D.n
    W = rng.integers(0, n, (3, n))
    many = five(D, y[q], W)
    slow = []
    for a in W:
        ii = np.flatnonzero(D.q)[a]
        D2 = Design(t["mb"][q][ii], {f: [c[ii] for c in v] for f, v in cols_of(t, q).items()}, need=1)
        slow.append(five(D2, y[q][ii]))
    say(f"  redraws at once against one by one: largest difference {abs(many - np.array(slow)).max():.1e}")
    x, s, d, c = (a - np.bincount(np.floor((t['mb'][q] - 9) / .25).astype(int), a)[np.floor((t['mb'][q] - 9) / .25).astype(int)] / np.bincount(np.floor((t['mb'][q] - 9) / .25).astype(int))[np.floor((t['mb'][q] - 9) / .25).astype(int)] for a in (t["x"][q], t["s"][q], t["d"][q], t["c"][q]))
    C = np.corrcoef([x, s, d, c])
    say(f"  inside mass steps: spread of gas share {x.std():.3f}, size {s.std():.3f}, Dn4000 {d.std():.3f}, colour {c.std():.3f}; like-with-like share-size {C[0, 1]:+.2f}, share-age {C[0, 2]:+.2f}, share-colour {C[0, 3]:+.2f}, age-colour {C[2, 3]:+.2f}, age-size {C[1, 2]:+.2f}")
say.save("check_fit")
