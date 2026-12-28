"""TTG1N: how much faster than the cold component do stars fall in the outer Milky Way? Ratio (pull on stars) / (pull on the cold component) = 1 + g_b W(g_b/a0) / (g_b + g_c) at 20 to 100 kpc for 6e10 Msun of ordinary matter.
Two halos: NWT9's (5.41 times the ordinary mass, scale 20 kpc; must return its 2.0 to 3.3 and 2.1 to 3.5), and the halo that counting gives such a galaxy (ALL17's table), whole and at the smallest share of the paper's Table 4.
The reach term is left out; it can only lower the extra pull, so these are upper values. Run from any folder; a few seconds. Footings never pooled; information only."""
import contextlib, io, math, os, sys; import numpy as np; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "ALL17_one_candidate"))
with contextlib.redirect_stdout(io.StringIO()): import all17_lib as A7
G = 4.30091e-6; S = 1e6 / 3.0857e19                                # kpc (km/s)^2 / Msun ; (km/s)^2/kpc -> m/s^2
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; LEAST = {"canonical": 0.32, "alt": 0.30}; W = lambda y: math.sqrt(0.25 + 1 / y) - 0.5; m = lambda x: math.log(1 + x) - x / (1 + x); MB = 6e10; r = np.geomspace(20, 100, 41); O = []
def P(s): O.append(s); print(s)
Mt = MB * 10 ** np.interp(math.log10(MB), A7.L.LGB, A7.L.LGL - A7.L.LGB); rc = 3 * 0.07 ** 2 / (8 * math.pi * G); c = 5.71 * (Mt / (2e12 / 0.7)) ** -0.084; R2 = (3 * Mt / (800 * math.pi * rc)) ** (1 / 3); Mc = Mt * 5.41 / 6.41; rs = R2 / c
P(f"counted halo of {MB:.0e} Msun: {Mt/MB:.0f} times the ordinary mass in all, cold part {Mc:.2e} Msun inside {R2:.0f} kpc, concentration {c:.1f}")
def ratio(a0, cold): return [1 + (gb := G * MB / x ** 2 * S) * W(gb / a0) / (gb + G * cold(x) / x ** 2 * S) for x in r]
old = lambda x: 5.41 * MB * m(x / 20) / m(10.0); new = lambda x: Mc * m(x / rs) / m(c); ok = True
for f, a0 in A0.items():
    q0, q1, q2 = ratio(a0, old), ratio(a0, new), ratio(a0, lambda x: LEAST[f] * new(x)); w = {"canonical": "2.0 to 3.3", "alt": "2.1 to 3.5"}[f]; ok &= f"{min(q0):.1f} to {max(q0):.1f}" == w
    P(f"[{f}] cold halo 5.41 times the ordinary mass: {min(q0):.1f} to {max(q0):.1f} (NWT9 has {w}); counted halo: {min(q1):.2f} to {max(q1):.2f}; {LEAST[f]} of it: {min(q2):.2f} to {max(q2):.2f}")
P("PASS: NWT9's numbers come back" if ok else "FAIL: NWT9's numbers do not come back"); open(os.path.join(H, "unequal_fall.out"), "w").write("\n".join(O) + "\n"); sys.exit(not ok)
