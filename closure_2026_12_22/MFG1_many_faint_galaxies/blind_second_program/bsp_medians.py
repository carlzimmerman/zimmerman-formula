"""Median projected distance (over the half-light radius) after 10 Gyr in one typical dwarf: 3e7 Msun of stars, 0.7 kpc. No blur."""
import bsp_model as B
import numpy as np

print("Information only: adopts nothing. kappa = 1/2, 5.41 and L* are FITTED. No cluster distance was read.")
m = np.array([6e4, 2e5, 6e5])
lx = np.log(B.X_EDGES)


def med(c):
    if c[0] >= 0.5:
        return "<0.01"
    return f"{np.exp(np.interp(0.5, c, lx)):.2f}"


for foot in ("canonical", "alt"):
    for stall in ("main", "full", "none"):
        o, r = B.forecast_galaxy(np.log10(3e7), np.log10(0.7), np.log10(m), foot, stall=stall)
        for it, ft in ((1, "x 1"), (0, "x 0.67"), (2, "x 1.5")):
            if stall != "main" and it != 1:
                continue
            print(f"\n{foot}, stalling {stall}, friction {ft}: median distance (share that reached the middle)")
            print("world  start |" + "".join(f"  {x:.0e} Msun   " for x in m))
            for w, wd in enumerate(B.WORLDS):
                for s in (0, 2, 3):
                    print(f"{wd:5s}  {B.S_GRID[s]:4g}  |" + "".join(f"  {med(o[w, s, k, it]):>5s} ({r[w, s, k, it]:.2f}) " for k in range(3)))
