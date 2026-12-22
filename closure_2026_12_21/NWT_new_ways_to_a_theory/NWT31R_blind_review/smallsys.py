#!/usr/bin/env python3
"""NWT31R step 4 (iv): hand estimates for small systems under two readings of "the stronger pull wins". own pulls = the system's own two pulls are compared; total pulls = the pulls of everything there.
Milky Way: baryons 6.5e10 Msun as a round mass at 8.2 kpc and beyond, counted lump (s 1, concentration 0.8, contracted). Point masses, no orbit modelling; good to some tens of per cent. -> smallsys.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from rlib import *
OUT = []
def P(s): print(s, flush=True); OUT.append(s)
cv = 1e6 / KPC                                                       # (km/s)^2/kpc -> m/s^2
MW = 6.5e10; W = lambda y: np.sqrt(.25 + 1 / y) - .5; W3 = lambda y: W(y) - 1 / (6 * y * np.sqrt(.25 + 1 / y))
P(f"Milky Way: counted lump lg M200 {math.log10(m200(MW)):.2f} for 6.5e10 Msun of baryons")
def mw(r, f, k=1.): gb = Gk * MW / r ** 2 * cv; gc = k * Gk * float(cold(MW, np.array([r]), 0.)[0]) / r ** 2 * cv; return gb, gb * (1 + W(gb / A0[f])), gb + gc
for f in FEET:
    for nm, r in (("the Sun, 8.2 kpc", 8.2), ("Segue 1, 28 kpc", 28.), ("Pal 3, 92 kpc", 92.), ("Pal 4, 103 kpc", 103.)):
        b, l, c = mw(r, f); P(f"[{f}] {nm}: baryons {b:.2e}, law {l:.2e}, baryons + cold {c:.2e} m/s2 -> {'law' if l > c else 'cold'} wins, by {100 * (max(l, c) / min(l, c) - 1):.0f} per cent")
    gb, l, c = mw(8.2, f); ye = gb / A0[f]; P(f"[{f}] wide binary, 1.5 Msun, speed over Newton: total pulls, cold wins -> 1.00; total pulls, law wins -> {math.sqrt(1 + W3(ye)):.2f}; own pulls alone -> " + ", ".join(f"{math.sqrt(1 + W(GSI * 1.5 * MS / (s * 1.495979e14) ** 2 / A0[f])):.2f} at {s} kAU" for s in (5, 10, 20)))
    for nm, M, rh, R, meas in (("Pal 4", 1.53e4 * 2, 24., 103., "0.88 measured (record)"), ("Pal 3", 2.3e4, 24., 92., "1.70 +- 0.34 measured (record)"), ("Segue 1", 600., 38., 28., "3.7 measured (literature, from memory)")):
        G3 = Gk * 1e3; sN = math.sqrt(G3 * M / 2 / (3 * rh)); yi = Gk * M / 2 / (rh / 1e3) ** 2 * cv / A0[f]; yt = yi + mw(R, f)[0] / A0[f]
        Ms = [10 ** x for x in (8.5, 9., 9.5, 10.)]; lum = [math.sqrt(G3 * (M / 2 + float(lump(m, np.array([rh / 1e3]), 0., 1., .8)[0])) / (3 * rh)) for m in Ms]
        P(f"[{f}] {nm}: velocity spread (km/s) stars alone, Newton {sN:.2f}; law, own pulls {sN * math.sqrt(1 + W(yi)):.2f}; law, total pulls {sN * math.sqrt(1 + W3(yt)):.2f}; with an own lump of lg 8.5, 9, 9.5, 10: " + ", ".join(f"{x:.2f}" for x in lum) + f"; {meas}")
open(os.path.join(HERE, "smallsys.out"), "w").write("\n".join(OUT) + "\n")
