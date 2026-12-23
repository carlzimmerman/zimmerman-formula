"""LGL1 common parts: paths, footings, rings, lens list, what a galaxy holds, the law's shear table. Lensing loop, units and random points are FSK1's; the held mass is LDR3's (both imported, not changed). kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "cold" means cold dark energy, never a particle"""
import os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(v, "1")
sys.dont_write_bytecode = True; HG = os.path.dirname(os.path.abspath(__file__)); CG = os.path.dirname(HG); RP = os.path.dirname(CG); XG = os.path.join(RP, "_external_data", "lgl1"); LN10 = 2.302585092994046
import numpy as np, ctypes, json
sys.path.insert(0, os.path.join(CG, "FSK1_crowding_on_fresh_sky"))
from fsk1_shear import run, legacy, randoms, patches, DC, KG2SUN, W as WF, ED as EDM; from gap1_lib import A0, dsig_law
FT = ("canonical", "alt"); EB = np.array([10.3, 10.6, 10.9, 11.1, 11.3, 11.8]); NB_ = 5; NPT = 40; ED = EDM * 1e3; RG3 = [0, 3, 6]      # rings of three thin rings each: 60 to 100, 100 to 160, 160 to 250 kpc
def lib(k="0.2"): return ctypes.CDLL(os.path.join(WF, f"loop_{k}.so"))
def lenses(): return {k: v for k, v in np.load(os.path.join(XG, "lenses.npz")).items()}
_H = {}
def held(lm, foot, S=None, nb=0, gas=.9):
    """ln(weighed stars + 0.05 + gas) in units of the galaxy's own star mass, LDR3's; without S the mean over the central speeds of LDR3's sample A at that star mass. Rows: redraws of the weighing"""
    if S is not None: return _core().heldln(dict(lm=lm, S=np.asarray(S, float)), foot, g=gas, nb=nb)
    g = np.arange(10.25, 11.86, .01); k = (foot, nb, gas); T = _H.setdefault(k, _core().heldln(dict(lm=g, S=np.r_[np.nan, np.full(len(g) - 1, 2.2)]), foot, g=gas, nb=nb)); return np.array([np.interp(lm, g, t) for t in T])
def _core():
    global _C
    if "_C" not in globals():
        sys.path.insert(0, os.path.join(CG, "LDR3_loneliest_reds")); import ldr3_core as _C
    return _C
