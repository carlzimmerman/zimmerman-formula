"""How much do the forecasts change with finer steps, finer orbit grids and by reading them from the grid of galaxies? Needs BSP_CACHE."""
import bsp_model as B
import bsp_grid as GR
import bsp_sample as Q
import numpy as np

print("Information only: adopts nothing. No cluster distance was read.")
lm = np.log10([6e4, 2e5, 6e5])
cuts = np.log([0.15, 0.5, 1.0, 2.0])
lx = np.log(B.X_EDGES)
at = lambda c: np.apply_along_axis(lambda y: np.interp(cuts, lx, y), -1, c)
grid = Q.load("canonical")["cdf"]
follow, orbits = B.follow, B.Shape.orbits
for logM, logRe in ((7.477, -0.155), (8.35, 0.17), (6.6, -0.25)):
    B.follow, B.Shape.orbits = follow, orbits
    B._shape_cache.clear()
    base = at(B.forecast_galaxy(logM, logRe, lm, "canonical", times=[10.0])[0])[:, :, :, 0]
    B.follow = lambda *a, **k: follow(*a, h=0.03, **k)
    fine_t = at(B.forecast_galaxy(logM, logRe, lm, "canonical", times=[10.0])[0])[:, :, :, 0]
    B.follow = follow
    B.Shape.orbits = lambda self: orbits(self, nrc=120, nq=48)
    B._shape_cache.clear()
    fine_o = at(B.forecast_galaxy(logM, logRe, lm, "canonical", times=[10.0])[0])[:, :, :, 0]
    u, w = (logM - GR.LOGM[0]) / 0.3, (logRe - GR.LOGRE[0]) / 0.15
    i, j = int(u), int(w)
    u, w = u - i, w - j
    am = (lm - GR.LOGm[0]) / 0.3
    k = am.astype(int)
    am = (am - k)[:, None]
    t = sum(q * ((1 - am) * grid[i + a, j + b][:, :, k, 1] + am * grid[i + a, j + b][:, :, k + 1, 1])
            for a, b, q in ((0, 0, (1 - u) * (1 - w)), (0, 1, (1 - u) * w), (1, 0, u * (1 - w)), (1, 1, u * w)))
    t = at(t)
    print(f"log M {logM}, log Re {logRe}: largest (mean) change of the cumulative share at 0.15, 0.5, 1, 2: "
          + "; ".join(f"{n} {np.abs(z - base).max():.3f} ({np.abs(z - base).mean():.3f})" for n, z in (("finer steps", fine_t), ("finer orbits", fine_o), ("read from the grid", t))))
