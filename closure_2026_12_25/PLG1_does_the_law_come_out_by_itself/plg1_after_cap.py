"""PLG1, after the reading, no vote: how far does a halo that its own galaxy has squeezed pass the cap 5 H V200 c^2/m(c) of a bare one?
    PLG1_LIGHT=_both python3 -B -W ignore plg1_after_cap.py
Rough: all ordinary matter of the middle disc of its class in one exponential disc, its length a quarter of the measured ring's radius, and 1.3 times shorter and longer.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.argv = [sys.argv[0], "none"]; sys.dont_write_bytecode = True
import plg1 as p; from plg1 import *
OUT.clear(); h = weigh(STD); HK = .07; r = np.array([1., 2., 3., 5., 8.]); T = {}; cap = lambda l: 5 * HK * (10 * G * HK * 10 ** l) ** (1 / 3) * cmr(l, 0.) ** 2 / m_(cmr(l, 0.)) / AU
P("pull of the halo over the cap of the bare one, at 1, 2, 3, 5 and 8 kpc")
for s in (9.8, 10.4, 11.0):
    k = np.abs(LMD - s) < .1; mb, b, l = float(np.median(MBD[k])), float(np.median(B[k])), np.full(len(r), h["A"] + h["B"] * (s - 10.4)); f = lambda v, q: (halo(l, r, v, 0., q) / r / AU / cap(l[0])); T[str(s)] = {n: f(disc(r, 10 ** mb, b / 4 * u), True).tolist() for n, u in (("length / 1.3", 1 / 1.3), ("length", 1.), ("length x 1.3", 1.3))}; T[str(s)]["bare"] = f(np.ones(len(r)), False).tolist()
    P(f"  log star mass {s:4.1f}, log ordinary mass {mb:.2f}, disc length {b / 4:.1f} kpc: bare " + " ".join(f"{x:.2f}" for x in T[str(s)]["bare"]) + "".join(f" | squeezed, {n}: " + " ".join(f"{x:.2f}" for x in T[str(s)][n]) for n in ("length / 1.3", "length", "length x 1.3")))
save("plg1_after_cap", T)
