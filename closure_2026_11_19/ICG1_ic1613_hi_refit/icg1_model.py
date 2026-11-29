"""ICG1: glue between re-derived curves and LGJ1's copied law / statistic code (icg1_law.py). FROZEN_CRITERIA.md section 6.
Radii enter in arcsec; LGJ1's gas_rc expects radii in kpc at 0.7 Mpc and velocities at i 48 (rescaled by sin 48 / sin inc),
so curves are passed already deprojected with inc = 48 (scale factor exactly 1). kappa = 1/2 FITTED; not theory closed."""
import os, sys, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import icg1_law as L
import icg1_tr as T

AS2KPC07 = 700.0 * math.pi / 180 / 3600          # kpc per arcsec at 0.7 Mpc
_HI_CACHE = {}

def hi_for(geom, fixed48=False):
    g = dict(x0=0.0, y0=0.0, pa=T.OH_PA, inc=48.0) if fixed48 else geom
    key = (round(g["x0"], 3), round(g["y0"], 3), round(g["pa"] % 180, 3), round(g["inc"], 3))
    if key not in _HI_CACHE:
        edges = np.arange(0, 1000.01, 12.0)
        prof, S_tot = T.mom0_profile(edges, g)
        Rm = 0.5 * (edges[1:] + edges[:-1])
        _HI_CACHE[key] = dict(R_arcsec=Rm, prof=prof, sig=np.full_like(Rm, 8.0), S_tot=S_tot, beam=T.BEAM)
    return _HI_CACHE[key]

def set_curve(R_arcsec, V, E, geom, fixed48=False):
    L.HI = hi_for(geom, fixed48)
    L.OH = (np.asarray(R_arcsec, float) * AS2KPC07, np.asarray(V, float), np.asarray(E, float))

def cfg(**kw):
    c = L.base_cfg("IC 1613"); c.update(kw); return c

def vpred(R_arcsec, geom, law, foot, c=None, fixed48=False):
    c = cfg() if c is None else c
    set_curve(R_arcsec, np.ones(len(R_arcsec)), np.ones(len(R_arcsec)), geom, fixed48)
    return L.gas_rc(c, law, foot)["Vp"]

def grade(R_arcsec, V, E, geom, law, foot, c=None, fixed48=False):
    c = cfg() if c is None else c
    set_curve(R_arcsec, V, E, geom, fixed48)
    return L.gas_eval(c, law, foot)

def word(ev, ka_ok=True):
    """LGJ1's word() (lgj1.py lines 446-453), copied."""
    lo = ev["Delta"] + 2 * ev["s"] < 0; hi = ev["Delta"] - 2 * ev["s"] > 0
    if not ka_ok: return "NO VERDICT"
    if lo: return "STILL FAILS LOW"
    if hi: return "FAILS HIGH"
    if 2 * ev["s"] > 0.5: return "NO VERDICT"
    if ev["p_shape"] < 1e-3: return "NO VERDICT"
    return "PASSES"
