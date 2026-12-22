#!/usr/bin/env python3
"""CLD04 (PLAN.md, e072bfd09f): the neighbours' term used by standard cosmology's rows, in one module for HSC, KiDS and the rival.
ds_lin is ESH1's own source text, executed read only; bias = Tinker 2010 at M200m; cosmology = JCF1's rival at the same h (flat, 0.3, sigma8 0.81, n 0.96).
Radii physical Mpc, masses M_sun, Delta Sigma M_sun / pc^2. kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import math, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
from colossus.cosmology import cosmology
from colossus.lss import bias as hbias, peaks
_T = open(os.path.join(REPO, "closure_2026_11_19", "ESH1_erass1_independent_shear_outer", "esh1_grade.py")).read(); _T = _T[_T.index("_LIN = {}\n"):_T.index("def nfw_model(")]
class Term:
    def __init__(s, h, sigma8=0.81, bias="tinker10", mult=1.0):
        s.h, s.bmodel, s.mult = h, bias, mult; s.name = f"cld04_{h}_{sigma8}"; s.par = dict(flat=True, H0=100 * h, Om0=0.3, Ob0=0.048, sigma8=sigma8, ns=0.96); s.use(); s.ns = {"np": np, "cosmo": s.c}; exec(compile(_T, "esh1_ds_lin", "exec"), s.ns)
    def use(s): s.c = cosmology.setCosmology(s.name, s.par); return s.c
    def rhom(s, z): return float(s.c.rho_m(z)) * s.h ** 2 * 1e9                      # M_sun / Mpc^3, physical
    def m200m(s, r, M, z):
        """largest radius where the mean density inside is 200 x the mean matter density, on a cumulative profile"""
        lr = np.log(np.asarray(r, float)); d = np.log(np.maximum(np.asarray(M, float), 1e-300)) - 3 * lr - math.log(4 / 3 * math.pi * 200 * s.rhom(z)); i = int(np.where(d >= 0)[0].max()); x = lr[i] + d[i] / (d[i] - d[i + 1]) * (lr[i + 1] - lr[i]); R = math.exp(x); return 200 * s.rhom(z) * 4 / 3 * math.pi * R ** 3, R
    def b(s, M200m, z):
        s.use()
        if s.bmodel == "pbs": nu = peaks.peakHeight(M200m * s.h, z); return 1 + (nu * nu - 1) / 1.686          # DR6's peak-background form
        return float(hbias.haloBias(M200m * s.h, z, "200m", model=s.bmodel))
    def ds(s, R, z, b): s.use(); return s.mult * b * s.ns["ds_lin"](np.asarray(R, float), z)      # the rival's term
    def xi(s, r, z): s.use(); x = np.asarray(r, float) * (1 + z) * s.h; return np.interp(np.log(np.clip(x, 1e-2, 300)), *s._xi(z))
    def _xi(s, z):
        k = round(z, 3); s._x = getattr(s, "_x", {})
        if k not in s._x: g = np.logspace(-2, np.log10(300.), 500); s._x[k] = (np.log(g), s.c.correlationFunction(g, k))
        return s._x[k]
    def lin(s, r, z, b): return s.rhom(z) * (1 + b * s.xi(r, z))                        # expected total density around the halo
    def madd(s, r, M, z, b, R200, rta):
        """DR6's C3: mass to add so that the density never falls below the linear expectation beyond R200 (mean density counted inside turnaround only)"""
        r = np.asarray(r, float); rho = np.gradient(M, r) / (4 * math.pi * r ** 2); xi = b * s.xi(r, z); a = np.where(r > rta, s.rhom(z) * xi, np.where(r > R200, np.maximum(0.0, s.rhom(z) * (1 + xi) - rho), 0.0)) * s.mult; dm = 4 * math.pi * r ** 2 * a; return np.r_[0, np.cumsum(0.5 * (dm[1:] + dm[:-1]) * np.diff(r))]
if __name__ == "__main__":
    from colossus.halo import concentration, mass_defs
    for h in (0.7, 0.672, 0.686):
        t = Term(h); M, z = 10 ** 14.44 * h, 0.30; c = concentration.concentration(M, "200c", z, model="diemer19"); M2 = mass_defs.changeMassDefinition(M, c, z, "200c", "200m")[0] / h; b = t.b(M2, z); d = t.ds([1.42, 2., 3.], z, b); print(h, "lg M200m", round(math.log10(M2), 3), "b", round(b, 3), "term", d.round(3), "over DR6", (d / [1.29, 1.44, 1.60]).round(3), "RT20", (d / [1.26, 1.40, 1.54]).round(3), "CAG4", (d / [1.30, 1.45, 1.59]).round(3))
