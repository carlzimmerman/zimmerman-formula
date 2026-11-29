"""Replay the WLJ2 G-KL1 polished DES shear amplitude with held z=0 transfers.

Usage: python -I -B des_polished.py FITS CUTS [--foot canonical|alt] [--only CASE]
The default uses the historical native projection and nuisance optimizer. With
--reordered the identical shear expression is contracted in a different order
as a numerical sensitivity check. Use --output to store the complete run.
The FITS and cuts URLs and their SHA-256 are in the adjacent des_polished.json.
"""

import argparse
import ast
import json
import math
import os
import sys
import platform
from pathlib import Path
import runpy
from types import SimpleNamespace
from functools import lru_cache

for name in [
    "OMP_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
]:
    os.environ[name] = "1"

import astropy
import scipy
import astropy.io.fits as fits
import numpy as np
from scipy.optimize import minimize
from scipy.special import j0, jv
from scipy.stats import chi2 as CH

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
KL = ROOT / "closure_2026_11_10/KL1_lensing_amplitude_survey_assumptions"
WL = ROOT / "closure_2026_11_14/WLJ2_power_and_lensing_amplitude_exact_junction"
REPLAY = runpy.run_path(str(HERE / "kids1000_replay.py"))
read, sha = REPLAY["read"], REPLAY["sha"]
CO2, NATIVE = REPLAY["CO2"], REPLAY["NATIVE"]
CO1 = CO2.parent / "CO1_form_b_cosmology_computed/co1_hm.json"


def section(s, start, end):
    return s[s.index(start) : s.index(end)]


def functions(src, names, scope):
    nodes = {n.name: n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef)}
    for name in names.split():
        exec(
            compile(ast.Module(body=[nodes[name]], type_ignores=[]), name, "exec"),
            scope,
        )


def base(fitspath, cutspath):
    assert (
        sha(fitspath)
        == "83efa43f6609ff07248b9c4e411b9ab386ec569cba402364fb21edff456e8b76"
    )
    assert (
        sha(cutspath)
        == "92b5f05037cc498614926f5dd4b7723b62f6e0db892d56be0526a6455a2a6a14"
    )
    src = NATIVE.read_text()
    native = src[
        : src.index(
            "# ------------------------------------------------------------------ runs (CFG555 map"
        )
    ]
    native = (
        native[: native.index("DESI = desi_median()")]
        + native[
            native.index(
                "# ------------------------------------------------------------------ ell / Hankel"
            ) :
        ]
    )
    native = native.replace(
        '"KiDS": load_kids(), "DES": load_des()', '"DES": load_des()'
    )
    native = native.replace(
        'os.path.join(WORK, "2pt_NG_final_2ptunblind_02_26_21_wnz_maglim_covupdate.fits")',
        "fitspath",
    )
    native = native.replace(
        'os.path.join(WORK, "cfg", "des-y3-scale-cuts.ini")', "cutspath"
    )
    ns = dict(
        __file__=str(NATIVE),
        __name__="native_des",
        fitspath=fitspath,
        cutspath=cutspath,
    )
    native += section(
        src,
        "def node_P(",
        "# ------------------------------------------------------------------ feedback context",
    )
    exec(compile(native, str(NATIVE), "exec"), ns)
    k, powers, epochs, checks = REPLAY["restore"]()
    alpha, checks["edge"] = REPLAY["response"](k, powers, epochs)
    # The paired realization has identical initial particle positions before evolution.
    initial = read(REPLAY["SNAPSHOT"])["snap"]["zi"]
    np.testing.assert_array_equal(k, initial["k"][: len(k)])
    rr = np.array(initial["P"][: len(k)]) / (initial["D"] ** 2 * ns["P_lin0"](k))
    check = read(CO2 / "co2_posthoc.json")["r_L100"]
    np.testing.assert_array_equal(rr[: len(check["r"])], check["r"])
    w = np.clip(1 - np.log(np.maximum(k, 0.3) / 0.3) / math.log(1 / 0.3), 0, 1)
    co1 = read(CO1)
    kh = np.array(co1["k"])

    def build(ratio, s8, r1):
        B = np.interp(np.log(k), np.log(kh), ratio)
        nodes = {}
        for z, key in ((0.0, "z0"), (0.5, "z0.5"), (1.0, "z1")):
            p = powers[key] / (rr**w if r1 else 1.0) * ((s8 / 0.811) ** 2) ** alpha[z]
            nodes[z] = (p, p)
        return dict(k=k, k_lo=k[0], k_hi=math.pi * 1024 / 400, B=B, nodes=nodes)

    raw = build(np.ones(len(kh)), 0.811, False)
    S = ns["SURV"]["DES"]
    mask = S["pubkeep"] & (ns["support_mask"](S, raw, ns["Pmat"](raw, "S0")) >= 0.9)
    assert S["pubkeep"].sum() == 227 and mask.sum() == 52, (
        S["pubkeep"].sum(),
        mask.sum(),
    )
    ns["Dgrow"] = lru_cache(maxsize=10)(ns["Dgrow"])
    lib = (KL / "kl1_lib.py").read_text()
    a = dict(
        np=np,
        os=os,
        G=ns,
        math=math,
        CH=CH,
        minimize=minimize,
        j0=j0,
        jv=jv,
        ARC=math.pi / (180 * 60),
        LF=ns["LF"],
        DLF=ns["DLF"],
        TAPER=ns["TAPER"],
        MI=ns["MI"],
    )
    a["WL"] = a["LF"] * a["DLF"] * a["TAPER"] / (2 * math.pi)
    a["subset"] = ns["subset"]
    functions((CO2 / "co2_shear.py").read_text(), "lab", a)
    functions(lib, "nuis fit _jbar cell_full gauss_cov xi_nominal", a)
    S["Jp_raw"], S["Jm_raw"], S["Om_bin"] = a["_jbar"](S)
    with fits.open(fitspath) as hdul:
        h = hdul["nz_source"].header
        for key, label in (("sig_e", "SIG_E"), ("ngal", "NGAL")):
            S[key] = np.array([h[f"{label}_{i}"] for i in range(1, 5)])
    return ns, SimpleNamespace(**a), S, mask, build, checks


def make_theory(ns, S, D):
    """Reorder the exact projection; cache each source kernel and row's Hankel contraction."""
    chi, dchi = ns["BG"]["PM"]
    z, ag, wz = ns["ZG"], ns["AG"], ns["_wz"]
    KLEN = np.maximum(0.0, (chi[None, :] - chi[:, None]) / chi[None, :]) * wz[None, :]
    pref = 1.5 * ns["Om"] * (1 / 2997.92458) ** 2 * chi / ag

    @lru_cache(maxsize=2048)
    def kernel(i, shift):
        n = np.interp(z - shift, S["zmid"], S["nz"][i], left=0.0, right=0.0)
        n /= np.trapz(n, z)
        return pref * (KLEN @ n), n / dchi

    hankel = np.where(D["isp"][:, None], S["Hp"][D["ia"]], S["Hm"][D["ia"]])
    cache = [None, None]

    def theory(s, d, par, pm, bg):
        if d is not D:
            return original(s, d, par, pm, bg)
        if cache[0] is not pm:
            cache[:] = [pm, (hankel @ pm) * (dchi * wz / chi**2)[None, :]]
        q, I = zip(*(kernel(i, float(shift)) for i, shift in enumerate(par["dz"])))
        F = -ns["C1RHO"] * ns["Om"] / ns["DZG"] * ((1 + z) / 1.62) ** par["eta"]
        E = np.asarray(q) + par["A"] * np.asarray(I) * F
        t = np.sum(cache[1] * E[d["b1"]] * E[d["b2"]], axis=1)
        return t * (1 + par["m"][d["b1"]]) * (1 + par["m"][d["b2"]])

    original = ns["theory"]
    return theory


def cache_native(ns):
    """Memoize numerically identical native spectra across shear-calibration calls."""
    original = ns["C_ell"]
    cached = {}
    model = [None]

    def spectrum(S, par, pm, bg):
        if pm is not model[0]:
            cached.clear()
            model[0] = pm
        k = (tuple(par["dz"]), par["A"], par.get("eta", 0.0), bg)
        if k not in cached:
            cached[k] = original(S, par, pm, bg)
        return cached[k]

    ns["C_ell"] = spectrum


def run(fitspath, cutspath, foot, only, literal=True):
    ns, lib, S, mask, build, checks = base(fitspath, cutspath)
    D = ns["subset"](S, mask)
    pub = np.flatnonzero(S["pubkeep"])
    kept = np.flatnonzero(mask)
    kp = np.searchsorted(pub, kept)
    gas = read(KL / "kl1c_gas.json")["rows"][foot]
    fid = read(KL / "parts" / f"rows_{foot}.json")["rows"]["A0"]["DES"]["best_sigma8"]
    co1 = read(CO1)

    def pm(ratio, sigma8, r1):
        return ns["Pmat"](build(ratio, sigma8, r1), "F")

    Pf = pm(co1["primary"][foot]["R_tot"], fid, False)
    G1, N1 = lib.gauss_cov(S, pub, lib.cell_full(S, Pf))
    Cp = S["cov"][np.ix_(pub, pub)]
    nd = np.diag(N1) / np.diag(G1) >= 0.8
    area = 1 / np.median(np.diag(Cp)[nd] / np.diag(G1)[nd])
    resid = Cp - G1 / area
    xif = lib.xi_nominal(S, Pf)[kept]
    x0, lo, hi, unpack, prior = ns["nuis_spec"](S, 1.0, True)
    fast = make_theory(ns, S, D)
    for x in (x0, x0 + np.r_[np.full(8, 0.003), -0.6, 0.17]):
        np.testing.assert_allclose(
            fast(S, D, unpack(x), Pf, "PM"),
            ns["theory"](S, D, unpack(x), Pf, "PM"),
            rtol=2e-12,
            atol=3e-20,
        )
    if literal:
        cache_native(ns)
    else:
        ns["theory"] = fast
    s8 = read(KL / "kl1_nu.json")["A1"][foot]["sigma8_nu"]

    def setup(ratio, pz, s):
        assert pz == "R1"
        m = pm(ratio, s, True)
        gm, _ = lib.gauss_cov(S, kept, lib.cell_full(S, m))
        scale = np.clip(lib.xi_nominal(S, m)[kept] / xif, 0.5, 3.0)
        ci = np.linalg.inv(gm / area + resid[np.ix_(kp, kp)] * np.outer(scale, scale))
        return m, ci

    lib.GRID = np.arange(0.70, 0.9001, 0.0125)
    scope = dict(
        np=np,
        math=math,
        minimize=minimize,
        CH=CH,
        S8=s8,
        S=S,
        D=D,
        G=ns,
        BND=list(zip(lo, hi)),
        unpack=unpack,
        prior=prior,
        setup=setup,
        K1=lib,
    )
    functions((KL / "kl1c_polish.py").read_text(), "obj polish scan_polished", scope)
    profiles = read(HERE / "wlj2_sensitivity.json")
    hm = read(WL / "wlj2_hm.json")
    np.testing.assert_array_equal(profiles["native_k_h_per_Mpc"], hm["k"])
    root = np.asarray(hm["cases"][f"ADOPT|{foot}|0.0"]["R_tot"])
    boost = np.asarray(gas["A3_AD"]["R_tot"])
    profiles = profiles["footings"][foot]["native"]
    np.testing.assert_array_equal(
        profiles["baseline"]["R_bar"], profiles["fixed_baryon"]["R_bar"]
    )
    models = {
        "reference": profiles["baseline"]["R_bar"],
        "baseline": profiles["baseline"]["R_tot"],
        "fixed_baryon": profiles["fixed_baryon"]["R_tot"],
        "unified_reference": profiles["unified_cut"]["R_bar"],
        "unified_cut": profiles["unified_cut"]["R_tot"],
    }
    original_path = WL / "parts" / f"wlj2_kl1bx1_{foot}_polish.json"
    original = read(original_path)["rows"]
    result = dict(
        footing=foot,
        target_sigma8=s8,
        n_kept=len(kept),
        kept=kept.tolist(),
        effective_area_sr=area,
        recovery=checks,
        cases={},
        control_errors={},
    )
    inputs = [
        NATIVE,
        KL / "kl1_lib.py",
        KL / "kl1c_polish.py",
        KL / "kl1c_gas.json",
        KL / "kl1_nu.json",
        KL / "parts" / f"rows_{foot}.json",
        CO1,
        WL / "wlj2_hm.json",
        WL / "wlj2_kl1bx1.py",
        CO2 / "co2_posthoc.json",
        CO2 / "co2_shear.json",
        CO2 / "co2_shear.py",
        REPLAY["RATIOS"],
        REPLAY["SNAPSHOT"],
        HERE / "kids1000_replay.py",
        HERE / "wlj2_sensitivity.json",
        original_path,
    ]
    result["source_sha256"] = {str(p.relative_to(ROOT)): sha(p) for p in inputs}
    result["survey_files"] = {
        "maglim_FITS_sha256": sha(fitspath),
        "scale_cuts_sha256": sha(cutspath),
    }
    result["software"] = {
        "python": platform.python_version(),
        "scipy": scipy.__version__,
        "numpy": np.__version__,
        "astropy": astropy.__version__,
        "platform": platform.platform(),
    }
    result["projection"] = (
        "original contraction order" if literal else "equivalent, reordered contraction"
    )
    for name, ratio in models.items():
        if only and name not in only:
            continue
        data = scope["scan_polished"](boost * np.asarray(ratio) / root, "R1")
        result["cases"][name] = data
        if name in ("reference", "baseline"):
            arch = original["GATE|" + ("Ec3" if name == "baseline" else "REF") + "|DES"]
            result["control_errors"][name] = {
                k: data[k] - arch[k]
                for k in ("gap_widths", "target_chi2", "best_sigma8", "width")
            }
        print(
            foot,
            name,
            data["gap_widths"],
            data["target_chi2"],
            result["control_errors"].get(name),
            file=sys.stderr,
            flush=True,
        )
    for case, ref in (
        ("baseline", "reference"),
        ("fixed_baryon", "reference"),
        ("unified_cut", "unified_reference"),
    ):
        if case in result["cases"] and ref in result["cases"]:
            result["cases"][case]["delta_gap_from_own_reference"] = (
                result["cases"][case]["gap_widths"] - result["cases"][ref]["gap_widths"]
            )
    controls = result["control_errors"]
    result["paired_archived_gap_controls_at_0p01"] = {
        "both_present": len(controls) == 2,
        "all_present_pass": bool(controls)
        and all(abs(c["gap_widths"]) <= 0.01 for c in controls.values()),
        "all_pinned_chi2_pass": bool(controls)
        and all(abs(c["target_chi2"]) <= 0.01 for c in controls.values()),
    }
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("fits", type=Path)
    p.add_argument("cuts", type=Path)
    p.add_argument("--foot", choices=["canonical", "alt"], required=True)
    p.add_argument(
        "--only",
        action="append",
        choices=[
            "reference",
            "baseline",
            "fixed_baryon",
            "unified_reference",
            "unified_cut",
        ],
    )
    p.add_argument("--output", type=Path)
    projection = p.add_mutually_exclusive_group()
    projection.add_argument(
        "--literal",
        dest="literal",
        action="store_true",
        help="Use the original projection contraction order (default)",
    )
    projection.add_argument(
        "--reordered",
        dest="literal",
        action="store_false",
        help="Use an algebraically equivalent projection as a precision check",
    )
    p.set_defaults(literal=True)
    args = p.parse_args()
    result = run(args.fits, args.cuts, args.foot, args.only, args.literal)
    output = json.dumps(result, indent=2, allow_nan=False)
    if args.output:
        args.output.write_text(output + "\n")
    else:
        print(output)
