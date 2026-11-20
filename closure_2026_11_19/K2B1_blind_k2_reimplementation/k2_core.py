#!/usr/bin/env python3
"""K2B1 core: an independent implementation of the candidate rule K2 (NOT ADOPTED), on the record's predictor route (OCS1's ocs1_formb.py).

K2 (from the lane brief only): the cold dark energy is f_c times the record's collisionless zoom profile (ZN3 shapes, here ZN4's
ng 80 table, the one the record's chain reads), normalised so that its mass at the turnaround radius r_ta is the whole patch charge
X x M_b,tot; R2 is the zoom halo's own 200c radius.

Implementation (frozen in FROZEN_CRITERIA.md):
  - M_b,tot = the record's Mbt (gas + stars inside the self-consistent r_ta, from X73's _gc2_ext); r_ta = X30's r_ta_com(Mbt) / (1 + z)
    with X73's native replacements; X = NAT_RRAT; f_c = X / (1 + X). So the target is pp["Mfair"] = X Mbt at r_ta (as the record builds pp).
  - Zoom halo of mass M2 (200c): R2 = (3 M2 / (4 pi 200 rho_c(z)))^(1/3), rho_c(z) as zn1_m200_fs (F3 background h, NAT_OM).
    Shape ln m(x) = ZN3's zn1_shape(log10 M2, z) (mass-interpolated between the 1e13 / 1e14 / 1e15 tags, nearest snapshot); x = r / R2.
  - Beyond the zoom edge x_edge the profile continues as M_e (r / r_e)^s, s = the record's own edge slope d ln m / d ln x
    (ZN1's 8-point estimate at x_edge, the same s that sets ZN1's rho_e). Inside x_edge: the table.
  - Solve f_c M2 m(r_ta / R2) = X Mbt for M2 (brentq in log10 M2 over [10, 17.5]); cold mass f(r) = f_c M2 m(min(r, r_ta) / R2).
  - Footing: the zoom profile does not take a0; the function ignores the footing argument (checked: canonical = alt).
MUTATE (K2B1_COLD=k2_mut): the charge is placed at r_ta / 2 instead of r_ta (f_c M2 m(r_ta / (2 R2)) = X Mbt), truncation still at r_ta.
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, math, json, importlib.util
import numpy as np
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE)
OCS = os.path.join(UP, "OCS1_independent_outer_cluster_shear")
K2STAT = dict(calls=0, ext=0, nroot_multi=0, ratio_m2=[], x_ta=[], lgM2=[])

def load_F():
    spec = importlib.util.spec_from_file_location("ocs1_formb", os.path.join(OCS, "ocs1_formb.py")); F = importlib.util.module_from_spec(spec); spec.loader.exec_module(F)
    return F

def make_k2(F, ta_frac=1.0):
    NZ = F.NZ; X = F.NS["NAT_RRAT"]; fc = X / (1 + X); MS = NZ["MSUNE"]; ZX = NZ["_ZX"]
    def shape_mass(lgM, z, x):
        """m(x) = M(< x R2) / M2 for the zoom halo of log10 M2 = lgM (scalar or array x), with the edge-slope extension."""
        ln, xe = NZ["zn1_shape"](lgM, z); ln = np.asarray(ln, float)
        x = np.asarray(x, float); lx = np.log(np.maximum(x, 1e-300))
        inside = np.where(x >= math.exp(ZX[0]), np.interp(lx, ZX, ln), ln[0] + 2 * (lx - ZX[0]))
        k = int(np.searchsorted(ZX, math.log(xe))); s = float((ln[k] - ln[k - 8]) / (ZX[k] - ZX[k - 8]))
        lne = float(np.interp(math.log(xe), ZX, ln))
        return np.exp(np.where(x <= xe, inside, lne + s * (lx - math.log(xe)))), xe, s
    def k2_fn(foot, tag, pp, z):
        thr = NZ["zn1_m200_fs"](pp["Mb"], z)[2]; rta = float(pp["rta"]); T = float(pp["Mfair"])
        R2of = lambda lgM: (3 * 10 ** lgM * MS / (4 * math.pi * thr)) ** (1 / 3)
        def g(lgM):
            m, _, _ = shape_mass(lgM, z, ta_frac * rta / R2of(lgM)); return math.log(fc * 10 ** lgM * MS * float(m)) - math.log(T)
        grid = np.linspace(10.0, 17.5, 151); gv = np.array([g(a) for a in grid]); sc = np.where(np.sign(gv[:-1]) != np.sign(gv[1:]))[0]
        if len(sc) == 0: raise RuntimeError(f"K2: no root for M2 (g {gv[0]:+.2f} .. {gv[-1]:+.2f})")
        if len(sc) > 1: K2STAT["nroot_multi"] += 1
        i = int(sc[0]); lgM2 = brentq(g, grid[i], grid[i + 1], xtol=1e-12); M2 = 10 ** lgM2 * MS; R2 = R2of(lgM2)
        _, xe, _ = shape_mass(lgM2, z, 1.0)
        K2STAT["calls"] += 1; K2STAT["ext"] += int(rta > xe * R2); K2STAT["x_ta"].append(rta / R2); K2STAT["lgM2"].append(lgM2)
        Mfs = NZ["zn1_m200_fs"](pp["Mb"], z)[0]
        if Mfs is not None: K2STAT["ratio_m2"].append(M2 / Mfs)
        def f(r):
            r = np.minimum(np.asarray(r, float), rta); return fc * M2 * shape_mass(lgM2, z, r / R2)[0]
        return f
    return k2_fn

def install(F, mode):
    """mode 'base': the record's zn1_fn untouched; 'k2': K2; 'k2_mut': the MUTATE (charge at r_ta / 2)."""
    if mode == "base": return F
    F.NZ["_zn1_fn_record"] = F.NZ["zn1_fn"]
    F.NZ["zn1_fn"] = make_k2(F, 0.5 if mode == "k2_mut" else 1.0)
    return F

def k2_summary():
    r = np.array(K2STAT["ratio_m2"]) if K2STAT["ratio_m2"] else np.array([np.nan]); x = np.array(K2STAT["x_ta"]) if K2STAT["x_ta"] else np.array([np.nan])
    return dict(calls=K2STAT["calls"], ext_beyond_zoom_edge=K2STAT["ext"], multi_root=K2STAT["nroot_multi"],
                M2_k2_over_M2_fs_median=float(np.nanmedian(r)), M2_ratio_p16=float(np.nanpercentile(r, 16)), M2_ratio_p84=float(np.nanpercentile(r, 84)),
                rta_over_R2_median=float(np.nanmedian(x)))
