#!/usr/bin/env python3
"""FRB1, how firm are the numbers: (a) how round must an orbit be for the first-order friction of held charge to vanish? (b) grid, edge and number of
patterns; (c) slowly (three orbits) or quickly (half an orbit) switched on; (d) blur of the cluster in the element runs.
Rates are the charge's friction over world H's on the same orbit. 1.9 kpc in SSC1's galaxy, 1e6 Msun, unless said. Reported, not graded.
kappa = 1/2 FITTED; footings never pooled. Adopts nothing."""
import os
import numpy as np
from frb1_model import SOFT, Gal, drag
from frb1_global import Halo, graded, worlds, orbit
from frb1_elements import go
HERE = os.path.dirname(os.path.abspath(__file__)); out = []; P = lambda *a: (print(*a, flush=True), out.append(" ".join(map(str, a))))
def rate(H, f, ratio, **k):
    c, spin, keep, o = graded(H, f, ratio, **k); w = worlds(H.gal, o, 1e6); L = H.lmax; tail = np.mean(c[L - 5:] * np.arange(L - 5, L + 1)) * np.log(max(1.0, (f * H.gal.Re / w["b0"]) / (L + 0.5))) if ratio > 1 else 0.0; return (c.sum() + tail) / w["H"]
for foot in ("canonical", "alt"):
    g = Gal("UDG", foot); H = Halo(g, lmax=12); P(f"=== {foot}")
    P("(a) farthest over nearest point 1, 1.1, 1.25, 1.5, 2, 3, 5: " + " ".join(f"{rate(H, 1.0, q):.2f}" for q in (1, 1.1, 1.25, 1.5, 2, 3, 5)))
    P("    the same beyond first order (elements, 16,000 for the circle, 32,000 otherwise): " + " ".join(f"{q}: {go(g, 1.0, 1e6, ratio=q, n=16000 if q == 1 else 32000)[1] / worlds(g, graded(H, 1.0, q)[3], 1e6)['H']:.2f}" for q in (1, 1.5, 3)))
    if foot == "canonical":
        for nm, kw in (("as graded", {}), ("360 grid points", dict(N=360)), ("edge at half R_3", dict(edge=g.R3 / 2)), ("edge at 1.5 R_3", dict(edge=1.5 * g.R3)), ("patterns to l = 20", dict(lmax=20))):
            K = Halo(g, **{**dict(lmax=12), **kw}); P(f"(b) {nm}: circle {rate(K, 1.0, 1):.3f}, elongated {rate(K, 1.0, 3):.2f}")
        P(f"(c) orbits 1 to 20 instead of 1 to 10: circle {rate(H, 1.0, 1, norb=20, nt=6000):.3f}, elongated {rate(H, 1.0, 3, norb=20, nt=6000):.2f}; orbits 1 to 5: circle {rate(H, 1.0, 1, norb=5, nt=1500):.3f}, elongated {rate(H, 1.0, 3, norb=5, nt=1500):.2f}")
        for e in (0.02, 0.05): w = drag(g, "H", g.Re, 1e6, soft=e) / g.at(g.Vc, g.Re); P(f"(d) cluster blurred over {e * 1e3:.0f} pc, circle beyond first order over H with the same blur: {go(g, 1.0, 1e6, n=16000, eps=e)[1] / w:.2f}")
        P(f"(e) circle beyond first order, orbits 1 to 5 and 1 to 20: {go(g, 1.0, 1e6, n=16000, norb=5)[1] / (drag(g, 'H', g.Re, 1e6) / g.at(g.Vc, g.Re)):.2f}, {go(g, 1.0, 1e6, n=16000, norb=20)[1] / (drag(g, 'H', g.Re, 1e6) / g.at(g.Vc, g.Re)):.2f}")
open(os.path.join(HERE, "frb1_extra.out"), "w").write("\n".join(out) + "\n")
