"""Matched held-z=0 shear sensitivities on KiDS-Legacy with recovered P0 reference spectra.

Run with Python including NumPy, SciPy and Astropy. Only the adjacent result is written.
Use --nominal-only to run a quick, fixed-nuisance check without writing the result.
"""
import argparse
import ast
import hashlib
import json
import runpy
import math
import os
from pathlib import Path

for variable in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

import astropy.io.fits as fits
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
from scipy.special import j0, jv
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
EXTERNAL = ROOT.parent / "_external_data"
RELEASE = EXTERNAL / "kl1_kids_legacy_2026_11_10/KiDS_Legacy_cosmic_shear_data_release"
CFG = ROOT / "campaign_fresh_gravity/CFG592_cosmic_shear_likelihood/cfg592_native.py"
KL = ROOT / "closure_2026_11_10/KL1R_blind_legacy_regrade/kl1r_lib.py"
BX = ROOT / "closure_2026_11_10/BX1_fixed_amplitude_reference"
CO2 = ROOT / "closure_2026_11_09/CO2_form_b_amplitude_pinned/co2_shear.json"
WL = HERE / "wlj2_sensitivity.json"
SOURCE = {
    "data/KiDS_Legacy_xipm.fits": "aeedfec802c83f46",
    "data/Nz_covariance.txt": "a84722e6170ddb74",
    "chains_and_config_files/xipm/KiDS_Legacy_priors.ini": "cdcb3e59714a9474",
}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def definitions(code, names, namespace):
    wanted = set(names.split())
    found = {f.name: f for f in ast.parse(code).body if isinstance(f, ast.FunctionDef)}
    for name in wanted:
        exec(compile(ast.Module(body=[found[name]], type_ignores=[]), name, "exec"), namespace)


def libraries():
    """Reuse the campaign's numerical kernels while bypassing unrelated archival data-loading globals."""
    namespace = dict(np=np, math=math, quad=quad, j0=j0, jv=jv, minimize=minimize,
                     fits=fits, os=os, LEGACY=str(RELEASE))
    cfg, kl = CFG.read_text(), KL.read_text()
    for start, stop in (("h = 0.6736", "# ------------------------------------------------------------------ DESI DR2"),
                        ("LN = np.geomspace", "# ------------------------------------------------------------------ surveys")):
        exec(cfg[cfg.index(start):cfg.index(stop)], namespace)
    for line in cfg.splitlines():
        if line.startswith(("C1RHO =", "NODEZ =")):
            exec(line, namespace)
    definitions(cfg, "kernels C_ell theory node_P Pmat subset", namespace)
    namespace["G"] = namespace
    definitions(kl, "load_kidslike _finish legacy_mu load_legacy support_k _runmed5 fit_k", namespace)
    return namespace


def faster_projection(lib, survey, pm):
    """Contract the identical GG+GI+II quadratic form once per z bin and pair."""
    native = lib["C_ell"]
    def projected(s, par, model, bg):
        q, intrinsic, weight = lib["kernels"](s, par["dz"], bg)
        response = -lib["C1RHO"] * lib["Om"] / lib["DZG"]
        effective = q + par["A"] * intrinsic * response
        pair_windows = np.stack([effective[a-1] * effective[b-1] for a, b in s["pairs"]])
        return (pair_windows * weight) @ model.T
    for amplitude in (-1.3, 0., .81):
        par = dict(dz=survey["L"] @ (survey["mu_u"] + .04), A=amplitude)
        np.testing.assert_allclose(native(survey, par, pm, "PM"), projected(survey, par, pm, "PM"), rtol=4e-14, atol=1e-26)
    lib["C_ell"] = projected


def references(paths, k, power):
    """BX1 uses its averaged L200 spectrum below k=0.5 and P0 at larger k."""
    result = {"P0": power}
    low = k < .5
    for pair in ("A", "B"):
        path = BX / f"bx1_splice_pair{pair}_N512.json"
        paths.append(path)
        data = json.loads(path.read_text())["snap"]
        spliced = {name: p.copy() for name, p in power.items()}
        for key in ("z0", "z0.5", "z1"):
            spliced[key][low] = np.exp(np.interp(np.log(k[low]), np.log(data[key]["k"]), np.log(data[key]["P"])))
        result[f"BX1_pair_{pair}_low_k"] = spliced
    return result


def score_models(nominal_only, intersection=False):
    paths = [CFG, KL, WL, CO2]
    for filename, prefix in SOURCE.items():
        path = RELEASE / filename
        assert digest(path).startswith(prefix), path
        paths.append(path)
    lib = libraries()
    survey = lib["load_legacy"]()
    amplitudes = json.loads(CO2.read_text())["P4"]
    wl = json.loads(WL.read_text())
    kwl = np.asarray(wl["native_k_h_per_Mpc"])
    replay_path = HERE / "kids1000_replay.py"
    replay = runpy.run_path(str(replay_path))
    k, power, epochs, checks = replay["restore"]()
    alphas, edge_checks = replay["response"](k, power, epochs)
    paths.extend((replay_path, replay["SNAPSHOT"], replay["RATIOS"], replay["RATIOS"].parent / "cfg917_T1x.json", BX / "bx1_compare.json"))
    reference_models = references(paths, k, power)
    base = dict(k=k, k_lo=k[0], k_hi=math.pi * 1024 / 400, B=np.ones_like(k))

    snapshots = {0.: "z0", .5: "z0.5", 1.: "z1"}
    base["nodes"] = {z: (power[key], power[key]) for z, key in snapshots.items()}
    bare = lib["Pmat"](base, "S0")
    np.testing.assert_array_equal(bare, lib["Pmat"](base, "F"))
    support = lib["support_k"](survey, base, bare)
    keep = survey["pubkeep"] & (support >= .9)
    supports = {}
    for reference_name, reference_power in reference_models.items():
        nodes0 = {z: (reference_power[key], reference_power[key]) for z, key in snapshots.items()}
        reference_run = dict(base, nodes=nodes0)
        supports[reference_name] = lib["support_k"](survey, reference_run, lib["Pmat"](reference_run, "S0"))
    if intersection:
        keep &= np.logical_and.reduce([fraction >= .9 for fraction in supports.values()])
    data = lib["subset"](survey, keep)
    if intersection:
        assert 0 < data["N"] < 173
    else:
        assert data["N"] == 173
    faster_projection(lib, survey, bare)
    cov = survey["cov"][np.ix_(keep, keep)]
    known_mu = survey["mu_u"]
    nominal = dict(A=0., dz=survey["L"] @ known_mu)
    control_path = ROOT / "closure_2026_11_09/CO1_form_b_cosmology_computed/co1_hm.json"
    archived_dir = ROOT / "closure_2026_11_10/KL1_lensing_amplitude_survey_assumptions/parts"
    paths.extend([control_path] + [archived_dir / f"partb_{footing}.json" for footing in ("canonical", "alt")])
    control = json.loads(control_path.read_text())
    assert np.array_equal(kwl,control["k"])
    result = dict(
        dataset="KiDS-Legacy xi+/xi-, six tomographic bins, measured values and published covariance",
        scope="Separate matched-reference sensitivity. Uses the CFG592 PM background and KL1R projection, intrinsic alignment and photo-z model, gravity-only CFG596 P0 spectra recovered on all 127 retained k bins by T1x particle power divided by saved CFG917 particle ratio. Frozen WLJ2 zero-redshift transfers held at all power nodes. BX1 pair A and B sensitivity splices use their stored phase-pair means below k=0.5 and the same P0 amplitude response above and below the splice, as in the original KL1 splice method. The reported p values use the KL1R convention chi2.sf(data-only chi2, N).",
        survey_release_url="https://kids.strw.leidenuniv.nl/sci_data/KiDS_Legacy_cosmic_shear_data_release.tar.gz",
        sources={os.path.relpath(p, ROOT): digest(p) for p in paths},
        support=dict(mask="all_three_at_least_90_percent" if intersection else "archived_P0_at_least_90_percent", published=int(survey["pubkeep"].sum()), total=len(keep), count=data["N"],
                     k_lo=base["k_lo"], k_hi=base["k_hi"], last_retained_bin=base["k"][-1],
                     minimum=float(np.min(support[keep])),
                     row_indices_zero_based=np.flatnonzero(keep).tolist()),
        validation=dict(covariance_min_eigenvalue=float(np.linalg.eigvalsh(cov).min()),
                        native_unity_response_exact=True, recovery=checks, edge_response=edge_checks,
                        accelerated_projection_cross_checked_at_three_alignment_amplitudes=True),
        fits={})
    for reference_name, power in reference_models.items():
        result["fits"][reference_name] = {}
        own_support = supports[reference_name]
        result["support"].setdefault("reference_diagnostics_on_primary_mask", {})[reference_name] = dict(
            minimum=float(own_support[keep].min()), below_90_percent=int(np.sum(own_support[keep] < .9)))

        for footing in ("canonical", "alt"):
            s8 = amplitudes[footing]["sigma8"]
            scaled = {z: power[key] * (s8 / .811) ** (2 * alphas[z]) for z, key in snapshots.items()}
            nodes = {z: (p, p) for z, p in scaled.items()}
            native = wl["footings"][footing]["native"]
            assert np.array_equal(native["baseline"]["R_bar"], native["fixed_baryon"]["R_bar"])
            out, predictions = {}, {}
            result["fits"][reference_name][footing] = dict(sigma8=s8, cases=out)
            if reference_name == "P0" and not intersection:
                archived = json.loads((archived_dir / f"partb_{footing}.json").read_text())["rows"]["B0"]["at_target"]
                reference = np.interp(np.log(base["k"]), np.log(kwl), control["primary"][footing]["R_tot"])
                check_pm = lib["Pmat"](dict(base, nodes=nodes, B=reference), "F")
                archived_par = dict(dz=survey["L"] @ archived["x"][:-1], A=archived["A_IA"])
                residual = data["d"] - lib["theory"](survey, data, archived_par, check_pm, "PM")
                score = float(residual @ data["Cinv"] @ residual) + np.sum(np.square(archived["dz_pulls"]))
                comparison = dict(recorded=archived["chi2"], evaluated_at_archived_nuisances=score)
                assert abs(score - archived["chi2"]) < 1e-7
                if not nominal_only:
                    comparison["refit"] = lib["fit_k"](survey, data, check_pm)["chi2"]
                    assert abs(comparison["refit"] - archived["chi2"]) < 1e-5
                result["fits"][reference_name][footing]["archived_B0_control"] = comparison
            for variant in ("baseline", "fixed_baryon", "unified_cut"):
                for field in ("R_bar", "R_tot"):
                    key = f"{variant}.{field}"
                    if key == "fixed_baryon.R_bar":
                        out[key] = out["baseline.R_bar"].copy()
                        predictions[key] = predictions["baseline.R_bar"]
                        continue
                    transferred = np.interp(np.log(base["k"]), np.log(kwl), native[variant][field])
                    pm = lib["Pmat"](dict(base, nodes=nodes, B=transferred), "F")
                    pred = lib["theory"](survey, data, nominal, pm, "PM")
                    predictions[key] = pred
                    r = data["d"] - pred
                    fit = dict(nominal_chi2=float(r @ data["Cinv"] @ r))
                    if not nominal_only:
                        fit["profile"] = lib["fit_k"](survey, data, pm)
                        fit["profile"]["p_data_KL1R_convention"] = float(chi2.sf(fit["profile"]["chi2_data"], data["N"]))
                        assert fit["profile"]["chi2"] <= fit["nominal_chi2"] + 1e-7
                    out[key] = fit
                total, baryons = out[f"{variant}.R_tot"], out[f"{variant}.R_bar"]
                total["minus_own_baryons_nominal"] = total["nominal_chi2"] - baryons["nominal_chi2"]
                shift = predictions[f"{variant}.R_tot"] - predictions["baseline.R_tot"]
                total["nominal_total_template_separation_squared_from_baseline"] = float(shift @ data["Cinv"] @ shift)
                if not nominal_only:
                    total["minus_own_baryons_profile"] = total["profile"]["chi2"] - baryons["profile"]["chi2"]
                    total["minus_baseline_total_profile"] = total["profile"]["chi2"] - out["baseline.R_tot"]["profile"]["chi2"]
                print(reference_name, footing, variant, "N", data["N"], total, flush=True)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--nominal-only", action="store_true")
    quick = parser.parse_args().nominal_only
    results = score_models(quick)
    if not quick:
        common = score_models(quick, intersection=True)
        results["common_support"] = {key: common[key] for key in ("support", "fits")}
        HERE.joinpath("legacy_shear.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
