#!/usr/bin/env python3
"""ENV1 blind, step 1: completeness limits, area, number per volume, star-mass map. No count round any lens. -> b_prep.out"""
from b_lib import *
O = []
def P(s): print(s, flush=True); O.append(str(s))
c = footprint(load_sky()); limits(c); g = load_box()
P(f"targets {len(c['z']):,}, measured {c['me'].mean():.3f}; density inside {c['dens']:.1f} per deg^2, effective area {c['area']:.0f} deg^2; north share {c['north'].mean():.2f}")
P("redshift, red mass limit (95 per cent), smooth curve:\n" + "\n".join("  %.2f %6.2f %6.2f" % tuple(r) for r in c["limtab"][::2]))
for m in (9.7, 10., 10.2, 10.4, 10.6): P(f"  red complete to log M* {m}: z < {float(c['zlim'](m)):.3f}")
for F in (10., 10.4):
    n = number(c, F); zs = float(c["zlim"](F)); lm = match(g["ms"], n); t = table(lm, g["mh"]); s0 = np.interp(np.log(n[::-1] + 1e-12), np.log(np.sort(1e-12 + 0 * n)), n) if 0 else 0
    P(f"floor {F}: z 0.05 to {min(zs, .3):.3f}; number per Mpc^3 above 9.7 10 10.4 11 11.4: " + " ".join(f"{np.interp(m, MG, n):.3e}" for m in (9.7, 10, 10.4, 11, 11.4)))
    P("   box mass that lands on DESI's 9.7 10 10.3 10.4 10.7 11 11.3 11.5: " + " ".join(f"{np.median(g['ms'][np.abs(lm - m) < .01]):.2f}" for m in (9.7, 10, 10.3, 10.4, 10.7, 11, 11.3, 11.5)) + "; lg mean halo mass there: " + " ".join(f"{np.log10(t(m)):.2f}" for m in (9.7, 10, 10.3, 10.4, 10.7, 11, 11.3, 11.5)))
open(os.path.join(HERE, "b_prep.out"), "w").write("\n".join(O) + "\n")
