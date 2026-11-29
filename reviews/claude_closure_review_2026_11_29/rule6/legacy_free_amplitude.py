"""KiDS-Legacy profiles with sigma8 released on both sides of the comparison.

Run with the same Python environment as legacy_shear.py. Only the adjacent JSON is written.
"""
from pathlib import Path
import json
import math
import runpy

HERE = Path(__file__).resolve().parent
legacy = runpy.run_path(str(HERE / "legacy_shear.py"))
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import chi2


def cached_geometry(lib, survey):
    """Move the native kernel's PM-only geometric coefficients outside the fit."""
    old = lib["kernels"]
    dist, ddz = lib["BG"]["PM"]
    z = lib["ZG"]
    weights = lib["_wz"]
    window = np.where(dist[None, :] > dist[:, None], (dist[None, :] - dist[:, None]) / dist[None, :], 0.) * weights[None, :]
    pref = 1.5 * lib["Om"] * (1 / 2997.92458) ** 2 * dist / lib["AG"]

    def kernels(s, shifts, bg):
        assert bg == "PM"
        distributions = np.stack([np.interp(z - shift, s["zmid"], p, left=0., right=0.)
                                  for shift, p in zip(shifts, s["nz"])])
        normalized = distributions / np.trapz(distributions, z, axis=1)[:, None]
        return (normalized @ window.T) * pref, normalized / ddz, ddz * weights / dist ** 2

    shifts = survey["L"] @ (survey["mu_u"] + .05)
    for a, b in zip(old(survey, shifts, "PM"), kernels(survey, shifts, "PM")):
        np.testing.assert_allclose(a, b, rtol=3e-15, atol=1e-23)
    lib["kernels"] = kernels


def run():
    lib = legacy["libraries"]()
    survey = lib["load_legacy"]()
    replay = runpy.run_path(str(HERE / "kids1000_replay.py"))
    k, power, epochs, _ = replay["restore"]()
    alpha, _ = replay["response"](k, power, epochs)
    base = dict(k=k, k_lo=k[0], k_hi=math.pi * 1024 / 400, B=np.ones_like(k))
    snapshots = {0.: "z0", .5: "z0.5", 1.: "z1"}
    bare_nodes = {z: (power[key], power[key]) for z, key in snapshots.items()}
    bare = lib["Pmat"](dict(base, nodes=bare_nodes), "S0")
    cov = lib["support_k"](survey, base, bare)
    keep = survey["pubkeep"] & (cov >= .9)
    data = lib["subset"](survey, keep)
    pinned_file = HERE / "legacy_shear.json"
    pinned = json.loads(pinned_file.read_text())
    assert data["N"] == 173 and np.array_equal(np.flatnonzero(keep), pinned["support"]["row_indices_zero_based"])
    legacy["faster_projection"](lib, survey, bare)
    cached_geometry(lib, survey)
    root = legacy["ROOT"]
    kl = root / "closure_2026_11_10/KL1_lensing_amplitude_survey_assumptions"
    scan_source = kl / "kl1_lib.py"
    legacy["definitions"](scan_source.read_text(), "scan", lib)
    grid = np.arange(.70, .9001, .0125)
    control_file = root / "closure_2026_11_09/CO1_form_b_cosmology_computed/co1_hm.json"
    wl_file = legacy["WL"]
    wlj = json.loads(wl_file.read_text())
    hq = np.array(wlj["native_k_h_per_Mpc"])
    control = json.loads(control_file.read_text())
    assert np.array_equal(hq, control["k"])
    inputs = [HERE / "legacy_shear.py", HERE / "kids1000_replay.py", pinned_file, wl_file, scan_source, control_file]
    result = dict(
        scope="KiDS-Legacy, 173 primary-mask data points, published covariance, independent sigma8 on numerator and matched baryon reference, six Gaussian redshift-shift priors and one intrinsic alignment amplitude on both sides; no CMB amplitude likelihood included.",
        response="P(k,z;sigma8) = P0(k,z) (sigma8/0.811)^(2 alpha(k,z)), with the original CO2 local time-growth proxy from neighboring particle spectra, clipped running-median alpha(k,z), h/Mpc modes. This is an approximate nonlinear amplitude response, reconstructed on all supported modes; the z=0 WLJ2 transfer is held at each redshift.",
        amplitude_grid=grid.tolist(), profiles={}, comparison={})
    for footing in ("canonical", "alt"):
        native = wlj["footings"][footing]["native"]
        archive_file = kl / "parts" / f"partb_{footing}.json"
        inputs.append(archive_file)
        anchor = json.loads(archive_file.read_text())["rows"]["B0"]
        previous = pinned["fits"]["P0"][footing]
        target = previous["sigma8"]
        assert np.array_equal(native["baseline"]["R_bar"], native["fixed_baryon"]["R_bar"])
        ratios = dict(B0=control["primary"][footing]["R_tot"], baryons=native["baseline"]["R_bar"],
                      historical=native["baseline"]["R_tot"], fixed_baryon=native["fixed_baryon"]["R_tot"])
        profiles = {}
        result["profiles"][footing] = profiles
        for name, ratio in ratios.items():
            boost = np.interp(np.log(k), np.log(hq), ratio)
            cache = {}

            def fit(sigma):
                if sigma not in cache:
                    scaled = {z: power[key] * (sigma / .811) ** (2 * alpha[z]) for z, key in snapshots.items()}
                    nodes = {z: (p, p) for z, p in scaled.items()}
                    pm = lib["Pmat"](dict(base, nodes=nodes, B=boost), "F")
                    f = lib["fit_k"](survey, data, pm)
                    f["p"] = float(chi2.sf(f["chi2_data"], data["N"]))
                    cache[sigma] = f
                return cache[sigma]

            scan = lib["scan"](fit, grid)
            assert not scan["edge_hit"]
            legacy_min = fit(scan["best_sigma8"])
            # KL1's five-point parabolic location and the direct minimizer are recorded separately.
            i = int(np.argmin(scan["chi2"]))
            bracket = scan["sigma8"][i-1], scan["sigma8"][i+1]
            optimum = minimize_scalar(lambda a: fit(a)["chi2"], method="bounded", bounds=bracket, options={"xatol": 1e-6})
            assert optimum.success and optimum.fun <= legacy_min["chi2"] + 1e-6
            total = fit(optimum.x)
            pin = fit(target)["chi2"]
            profiles[name] = dict(scan=scan, project_parabolic_chi2=legacy_min["chi2"], direct_minimum=total,
                                  direct_sigma8=float(optimum.x), pinned_sigma8=target, pinned_chi2=pin)
            if name == "B0":
                delta = np.asarray(scan["chi2"]) - anchor["scan"]["chi2"]
                profiles[name]["max_archived_grid_chi2_difference"] = float(np.max(abs(delta)))
                assert np.max(abs(delta)) < 1e-4
                assert abs(scan["best_sigma8"] - anchor["best_sigma8"]) < 1e-6
                assert abs(legacy_min["chi2"] - anchor["best"]["chi2"]) < 1e-5
            else:
                old_name = {"historical":"baseline.R_tot", "fixed_baryon":"fixed_baryon.R_tot", "baryons":"baseline.R_bar"}[name]
                assert abs(pin - previous["cases"][old_name]["profile"]["chi2"]) < 1e-5
            print(footing, name, "best sigma8", round(optimum.x, 7), "chi2", round(optimum.fun, 7), flush=True)
        ref = profiles["baryons"]
        result["comparison"][footing] = {
            case: dict(free_delta_chi2=profiles[case]["direct_minimum"]["chi2"] - ref["direct_minimum"]["chi2"],
                       pinned_delta_chi2=profiles[case]["pinned_chi2"] - ref["pinned_chi2"])
            for case in ("historical", "fixed_baryon")}
    result["direct_input_sha256"] = {str(p.relative_to(root)): legacy["digest"](p) for p in inputs}
    return result


if __name__ == "__main__":
    output = run()
    HERE.joinpath("legacy_free_amplitude.json").write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
