#!/usr/bin/env python3
"""GOC1, after the fact, order of magnitude only: could the gas a light cluster misses have been pushed out? Energy to lift it in the halo's own potential against what black holes and exploding stars gave off.
    python3 goc1_energy.py -> goc1_energy.out (1 s).   Changes no word. Masses from goc1.out's budget: missing 8.0e12, stars 0.21 of a full share of 1.85e13 M_sun."""
from goc1_lib import *
G, MS, MPC, C2 = 6.674e-8, 1.98841e33, 3.0856776e24, 8.98755e20; OUT = []; P = lambda s: (OUT.append(s), print(s))
M5, z = 1.19e14, .116; c5 = c500(M5, z); E = math.sqrt(.3 * (1 + z) ** 3 + .7); R5 = (M5 / (4 / 3 * math.pi * 500 * 2.775e11 * .49 * E * E)) ** (1 / 3); pot = lambda x: -G * M5 * MS / (R5 * MPC) * np.log1p(c5 * x) / x / (math.log1p(c5) - c5 / (1 + c5))
def mean(a, b): x = np.linspace(a, b, 4000); w = np.gradient(nfwm(x, c5)); return float(w @ pot(x) / w.sum())
miss, stars = 8.0e12, .21 * 1.85e13; P(f"light cluster: M500 {M5:.2e}, R500 {R5:.2f} Mpc, c500 {c5:.2f}; gas missing inside {miss:.1e}, stars {stars:.1e} M_sun")
L = {}
for a, b in ((1, 2), (2, 4), (4, 8)): L[a] = miss * MS * (mean(a, b) - mean(1e-3, 1)); P(f"  lifting it from inside R500 to {a}-{b} R500: {L[a]:.1e} erg")
for f in (.002, .005): W = .1 * f * stars * MS * C2; P(f"  black holes of {f:.3f} of the stars ({f * stars:.0e} M_sun) gave off {W:.1e} erg at 10 % efficiency: the lift needs {100 * L[1] / W:.0f} to {100 * L[4] / W:.0f} % of it")
W = 1.6 * stars / 100 * 1e51; P(f"  exploding stars (one per 100 M_sun formed, 1e51 erg each): {W:.0e} erg in all, {L[1] / W:.1f} to {L[4] / W:.1f} times too little")
P("Models of cluster gas usually let 5 to 15 % of the black holes' output heat the gas, so pushing it out late is possible but takes most of that; pushing it out earlier, from smaller parents, is cheaper."); open(os.path.join(HERE, "goc1_energy.out"), "w").write("\n".join(OUT) + "\n")
