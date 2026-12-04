#!/usr/bin/env python3
"""MWK1 core: CFG553's sealed Milky Way machinery rebuilt with a chosen kernel, read-only.

Criteria: FROZEN_CRITERIA.md (8156301d95, committed alone). POST HOC information. kappa = 1/2 and 5.41 FITTED. Footings
never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

CFG553's head (cfg553_predict.py up to its 'controls' block; baryon variants, Pred, predict) is executed read-only exactly
as KZD1 does it (closure_2026_12_02/KZD1_vertical_force_self_built/kzd1_predict.py:36-47 @ bae0e6c6e2), including KZD1's
placeholder for the one line of CFG532's head that parses an external compilation (it feeds no model). The kernel is then
swapped by rebinding the name `nu_mono` in the three namespaces whose functions call it:
  cfg553 head  -> Pred (RM-v phantom mass, cfg553_predict.py:124)
  cfg516 head  -> build_PD (QUMOND phantom source, cfg516_mw.py:197): RM-phi and PD
  cfg514 head  -> phi_qumond_sph (spherical boundary potential, cfg514_directional.py:197): RM-phi and PD
Nothing else changes: same baryons, grids, Poisson solver, Jeans integrals. Nothing is written outside this folder.
"""
import os, io, sys, json, copy, contextlib, hashlib
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
import warnings
warnings.filterwarnings("ignore", category=RuntimeWarning)
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
C553 = os.path.join(ROOT, "campaign_fresh_gravity", "CFG553_sealed_gaia_dr4_predictions")
SEALED_PATH = os.path.join(C553, "cfg553_predictions.json")
SEALED_SHA = "f8bea44f44c8117ddd395c08e476315a774aabce7289a36c4e506c6f11ccf4b9"
KZP_PATH = os.path.join(ROOT, "closure_2026_12_02/KZD1_vertical_force_self_built/kzd1_predictions.json")


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


assert sha(SEALED_PATH) == SEALED_SHA
SEALED = json.load(open(SEALED_PATH))
KZP = json.load(open(KZP_PATH))

# ---------------------------------------------------------------- CFG553 head, read-only (KZD1's route)
_src = open(os.path.join(C553, "cfg553_predict.py")).read()
_head = _src.split("\n# ------------------------------------------------------------------ controls\nP(")[0]
assert "class Pred" in _head and "def predict" in _head
_LINE = "CR, CV, CE = parse_compilation(REVIEW_TEX)"
_PH = "CR, CV, CE = np.array([10.0, 20.0]), np.array([220.0, 200.0]), np.array([5.0, 5.0])  # placeholder (KDR4 / KZD1 route)"
assert _head.count("src = open(SRC532).read()") == 1
_head = _head.replace("src = open(SRC532).read()", "src = open(SRC532).read(); assert src.count(_LINE) == 1; src = src.replace(_LINE, _PH)")
NS = {"__file__": os.path.join(C553, "cfg553_predict.py"), "__name__": "cfg553_head", "_LINE": _LINE, "_PH": _PH}
os.environ.pop("CFG553_MUTATE", None)
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(_head, "cfg553_head", "exec"), NS)
N5, N6, N4 = NS["N5"], NS["N6"], NS["N4"]
Pred, predict, VARIANTS, KZ_UNIT, R0 = NS["Pred"], NS["predict"], NS["VARIANTS"], NS["KZ_UNIT"], NS["R0"]
P1_R, P1_Z, S_LIST, S_LAB, G = NS["P1_R"], NS["P1_Z"], NS["S_LIST"], NS["S_LAB"], NS["G"]
MSUNPC3_GEVCM3 = NS["MSUNPC3_GEVCM3"]
CENSUS = [f"B1_{l}" for l in S_LAB]
FOOTS = ("canonical", "alt")
KINDS = ("RMv", "RMphi", "PD")

# ---------------------------------------------------------------- kernels
NU_MONO = N4["nu_mono"]          # the record's own function object (cfg514_directional.py:91-93)
assert NS["nu_mono"] is NU_MONO and N6["nu_mono"] is NU_MONO


def nu_simple(y):
    """form B's law g^2/(a0 + g) = g_N read pointwise: nu = 1/2 + sqrt(1/4 + 1/y)."""
    y = np.maximum(y, 1e-30)
    return 0.5 + np.sqrt(0.25 + 1.0 / y)


def nu_10(y):
    """twin: mu_10(x) = x / (1 + x^10)^(1/10) inverted, nu = [(1 + sqrt(1 + 4 y^-10)) / 2]^(1/10)."""
    y = np.maximum(y, 1e-30)
    return ((1.0 + np.sqrt(1.0 + 4.0 * y ** -10.0)) / 2.0) ** 0.1


KERNELS = {"mono": NU_MONO, "simple": nu_simple, "nu10": nu_10}


def set_kernel(name):
    f = KERNELS[name]
    for ns in (NS, N6, N4, N5):
        ns["nu_mono"] = f


# ---------------------------------------------------------------- CFG553's scalar bands (copied, cfg553_predict.py:282-318 @ 8085f60556)
SCALARS = {
    "P1_Kz11_R0": ("P1", "Kz11_R0"), "P1_nuz2_R0": ("P1", "nuz2_R0"),
    "P2_Vc_R0": ("P2", "Vc_R0"), "P2_V20": ("P2", "V20"),
    "P2_slope_15_22": ("P2", "slope_15_22"), "P2_slope_15_27.5": ("P2", "slope_15_275"),
    "P3_rho_dark_GeV_cm3": ("P3", "rho_dark_GeV_cm3"), "P3_rho_dark_Msun_pc3": ("P3", "rho_dark_Msun_pc3"),
    "P3_Sigma11_true": ("P3", "Sigma11_true_Msun_pc2"), "P3_Sigma11_dark": ("P3", "Sigma11_dark_Msun_pc2"),
    "P3_rho_tot_mid": ("P3", "rho_tot_mid_Msun_pc3"),
    "P4_sigz_thin_R0": ("P4", "thin_R0"),
    "P5_V30": ("P5", "Vc", 0), "P5_V40": ("P5", "Vc", 1), "P5_V50": ("P5", "Vc", 2), "P5_V60": ("P5", "Vc", 3),
    "P5_mean_30_60": ("P5", "mean_30_60"),
    "P5_V60_sph(added)": ("P5", "Vc_sph", 3), "P5_mean_30_60_sph(added)": ("P5", "mean_30_60_sph"),
}


def sval(o, spec):
    v = o[spec[0]][spec[1]]
    return v[spec[2]] if len(spec) > 2 else v


def band(d, spec):
    vals = [sval(d[v], spec) for v in CENSUS]
    varv = [sval(d[v], spec) for v in VARIANTS]
    return dict(central=sval(d["B1_s1"], spec), lo=min(vals), hi=max(vals), env_lo=min(varv), env_hi=max(varv), at_s=vals)


# ---------------------------------------------------------------- KZD1's quantities() (copied, kzd1_predict.py:119-135 @ bae0e6c6e2)
def quantities(pm):
    K = np.array([[pm.Kz(np.full(1, R), np.full(1, z))[0] / KZ_UNIT for z in P1_Z] for R in P1_R])
    k11 = float(pm.Kz(np.array([R0]), np.array([1.1]))[0] / KZ_UNIT)
    k20 = float(pm.Kz(np.array([R0]), np.array([2.0]))[0] / KZ_UNIT)
    out = dict(Kz_grid=K.tolist(), Kz11_R0=k11, Kz20_R0=k20)
    for zt, tag in ((1.1, "11"), (2.0, "20")):
        zc = np.linspace(0.0, zt, 4001); Rc = np.full_like(zc, R0)
        sb = 2 * np.trapz(pm.rho_b(Rc, zc), zc) / 1e6
        sd = 2 * np.trapz(pm.rho_dark(Rc, zc), zc) / 1e6
        out[f"Sigma{tag}_baryon"] = float(sb); out[f"Sigma{tag}_dark"] = float(sd); out[f"Sigma{tag}_true"] = float(sb + sd)
    rs = (out["Sigma20_dark"] - out["Sigma11_dark"]) / (2 * 900.0)
    out["rho_dark_slab_Msun_pc3"] = rs; out["rho_dark_slab_GeV_cm3"] = rs * MSUNPC3_GEVCM3
    return out


# ---------------------------------------------------------------- tables
def tables(name, kinds=KINDS):
    """-> (sealed-like dict with predictions and bands of `kinds` rebuilt in kernel `name`; KZD1-like predictions dict).
    Cached in this folder as mwk1_tables_<name>.json."""
    path = os.path.join(HERE, f"mwk1_tables_{name}.json")
    if os.path.exists(path):
        J = json.load(open(path)); return J["sealed"], J["kzd1"]
    set_kernel(name)
    try:
        S = copy.deepcopy(SEALED); K = copy.deepcopy(KZP)
        S["settings"]["kernel"] = f"MWK1 rebuild: {name}"
        for foot in FOOTS:
            for kind in kinds:
                for var in VARIANTS:
                    pm = Pred(kind, var, foot)
                    S["predictions"][foot][kind][var] = predict(pm)
                    if var in CENSUS:
                        K["predictions"][foot][kind][var] = quantities(pm)
                S["bands"][foot][kind] = {n: band(S["predictions"][foot][kind], sp) for n, sp in SCALARS.items()}
        S["lane"] = "MWK1 (not sealed; a POST HOC rebuild)"; K["lane"] = "MWK1 (not KZD1's frozen file; a POST HOC rebuild)"
    finally:
        set_kernel("mono")
    json.dump(dict(kernel=name, sealed=S, kzd1=K), open(path, "w"), default=float)
    return S, K


def compare(a, b, path=""):
    """max relative deviation between two nested structures of numbers (keys of b)."""
    if isinstance(b, dict):
        return max([compare(a[k], b[k], path + "/" + str(k)) for k in b] or [0.0])
    if isinstance(b, (list, tuple)):
        return max([compare(x, y, path) for x, y in zip(a, b)] or [0.0])
    if isinstance(b, (int, float)) and not isinstance(b, bool):
        if b == 0:
            return abs(a)
        return abs(a / b - 1)
    return 0.0
