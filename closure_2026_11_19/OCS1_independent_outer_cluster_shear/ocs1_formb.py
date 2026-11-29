#!/usr/bin/env python3
"""OCS1: form B's cluster Delta Sigma(R), built from the record's own code text (read only, exec'd verbatim):
  - F1 (rebuild_2026_10_22/F1_cluster_cores/f1_cluster_cores.py): constants, DM / DA_lcdm, RG / RF grids, dsig_from_sig
  - X2 (X2_cluster_outskirts/x2_cluster_outskirts.py): project_floor
  - X73 (X73_smooth_core_all_measured/x73_all_measured.py): GC2_EXT_CODE (beta-model gas, slope 2.777 beyond R500 to r_ta, x (1 + f*)),
    native constants, and X30's r_ta_com with X73's native replacements
  - ZN1 / ZN3 (zn1_def.py, zn3_def.py): zn1_fn in "fs" mode on ZN4's shapes (zn4_shapes.json): the record's chain (M3A1 / ZN4)
  - OTA1 (closure_2026_11_14/OTA1_outer_share_to_turnaround/ota1_grade.py): OTA_CODE, the cold share counted once to turnaround (mode "rule")
Route E: Newtonian lensing of baryons + cold dark energy share (no law force on the cluster path, as in X73's dvecN).
Footings: in ZN1's "fs" mode the cluster prediction does not take the footing (OTA1: canonical and alt agree), so one profile serves both.
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, re, sys, json, math, numpy as np
from scipy.optimize import brentq
from scipy.interpolate import PchipInterpolator
from astropy.io import fits
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); RB = os.path.join(REPO, "rebuild_2026_10_22")
_trap = getattr(np, "trapezoid", None) or np.trapz
NS = {"np": np, "os": os, "sys": sys, "math": math, "json": json, "PchipInterpolator": PchipInterpolator, "fits": fits, "_trap": _trap, "REPO": REPO, "brentq": brentq}
T1 = open(os.path.join(RB, "F1_cluster_cores", "f1_cluster_cores.py")).read()
def cut(T, a, b): i = T.index(a); j = T.index(b, i); return T[i:j]
_c = cut(T1, "G = 6.674e-11", "# ---------------------------------------------------------------- sources")
_c = _c.replace("sys.path.insert(0, os.path.join(REPO, \"campaign_fresh_gravity\"))\nimport CFG4_common as C4", "").replace(
    'assert abs(C4.A0["canonical"] - A0["canonical"]) < 1e-15 and abs(C4.A0["alt"] - A0["alt"]) < 1e-15', "")
exec(_c, NS)
exec(cut(T1, "RG = np.logspace(-3", "# SIS self-test (K4)"), NS)
T2 = open(os.path.join(RB, "X2_cluster_outskirts", "x2_cluster_outskirts.py")).read()
exec(cut(T2, "def project_floor(", "def sig_bins("), NS)
# wider projected grid for data beyond 3.5 Mpc (same law; values at R <= 3.5 Mpc unchanged up to grid interpolation)
NS["RF"] = np.logspace(np.log10(2e-3), np.log10(12.0), 160)
RG, RM, MPC, MSUN, G, KG_PC2 = NS["RG"], NS["RG"] * NS["MPC"], NS["MPC"], NS["MSUN"], NS["G"], NS["KG_PC2"]; NS["RM"] = RM
# X73 native constants and X30's r_ta_com with X73's native replacements
T73 = open(os.path.join(RB, "X73_smooth_core_all_measured", "x73_all_measured.py")).read()
exec(re.search(r"(NAT_OM, NAT_h, NAT_wb = .*?\nNAT_OB = .*?\n)", T73, re.S).group(1), NS)
T30 = open(os.path.join(RB, "X30_sheet_cluster_profile", "x30_sheet_cluster_profile.py")).read()
_r = cut(T30, "G946, MSUN946, MPC946", "def lnrho_profile(")
for a, b in (("H0_946 = 67.4e3/MPC946", "H0_946 = %r*100e3/MPC946" % NS["NAT_h"]), ("OB946 = 0.0493; OC946 = 5.364*OB946", "OB946 = %r; OC946 = %r*OB946" % (NS["NAT_OB"], NS["NAT_RRAT"]))):
    assert _r.count(a) == 1; _r = _r.replace(a, b)
exec(_r, NS)
GC2 = re.search(r'GC2_EXT_CODE = """(.*?)"""', T73, re.S).group(1)
NS["GC2_SLOPE"] = float(re.search(r'_sl = os.environ.get\("X73_SLOPE", "([0-9.]+)"\)', T73).group(1))
exec(GC2, NS)
# ZN1 / ZN3 on ZN4's shapes, "fs" mode; EM1 constants and F3's background h (A_c2b_refit)
F3 = json.load(open(os.path.join(RB, "F3_growth_audit", "f3_growth_audit_results.json")))["K2"]["A_c2b_refit"]["params"]
os.environ.setdefault("ZN1_SHAPES", os.path.join(RB, "ZN4_cluster_resolution", "zn4_shapes.json")); os.environ.setdefault("ZN1_MODE", "fs")
NZ = {"np": np, "math": math, "json": json, "os": os, "brentq": brentq, "GE": 6.67430e-11, "MSUNE": 1.98847e30, "MPCE": 3.0857e22,
      "BGS": {"A_c2b_refit": {"h": F3["h"]}}, "NAT_OM": NS["NAT_OM"], "NAT_RRAT": NS["NAT_RRAT"], "RM": RM}
def _no_fs(*a): raise RuntimeError("no fair-share R200 (record's A2 item 6 path not ported)")
NZ["ma1_arg"] = _no_fs
exec(open(os.path.join(RB, "ZN1_zooms_to_z0", "zn1_def.py")).read(), NZ)
exec(open(os.path.join(RB, "ZN3_native_shape_at_1e15", "zn3_def.py")).read(), NZ)
TOT = open(os.path.join(REPO, "closure_2026_11_14", "OTA1_outer_share_to_turnaround", "ota1_grade.py")).read()
OTA_CODE = re.search(r"OTA_CODE = r'''(.*?)'''", TOT, re.S).group(1)
def cold_fn(pp, z, rule):
    """the record's zn1_fn (rule False) or OTA1's wrapper on it (rule True: cold share X M_b(< r_ta) counted once)."""
    if not rule: return NZ["zn1_fn"]("canonical", "A_c2b_refit", pp, z)
    W = dict(NZ); W.update(OTA_CFG=dict(mode="rule", S=1.0, slope=None), NX={"MPC": MPC}, SLOPE=NS["GC2_SLOPE"]); exec(OTA_CODE, W)
    return W["zn1_fn"]("canonical", "A_c2b_refit", pp, z)
def formb_profile(Mg500_msun, R500_mpc, z, fstar, rule=False):
    NS["FSTAR_INJ"] = fstar
    Mb, Mbt = NS["_gc2_ext"](Mg500_msun, R500_mpc, z, Mg500_msun * MSUN * (1 + fstar) * 3.0)
    rta = NS["r_ta_com"](Mbt) / (1 + z)
    pp = dict(Mb=Mb, rta=rta, Mfair=NS["NAT_RRAT"] * Mbt, R500=R500_mpc)
    f = cold_fn(pp, z, rule); Mtot = Mb + f(RM)
    rho = np.gradient(Mtot, RM) / (4 * np.pi * RM ** 2)
    Sig = NS["project_floor"](rho); ds = NS["dsig_from_sig"](Sig) / KG_PC2
    return NS["RF"].copy(), ds, dict(rta_mpc=rta / MPC, Mb_rta=Mbt / MSUN)
def qd(z, h):
    """record's conversion of catalogue (LCDM 70 / 0.3) distances to its own DM(z, h)/(1+z)."""
    return (float(NS["DM"](z, h)) / (1 + z)) / NS["DA_lcdm"](z)
def dsig_at(Rp, R, ds):
    return np.exp(np.interp(np.log(R), np.log(Rp), np.log(np.maximum(ds, 1e-30))))
