"""Profile the three-node KiDS-1000 shear models over the original amplitude range."""
import os
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"
import json
import math
from pathlib import Path
import platform

import astropy
import numpy as np
import scipy
from scipy.optimize import minimize_scalar

import kids1000_replay as replay

HERE = Path(__file__).resolve().parent
NODES = {0.: "z0", .5: "z0.5", 1.: "z1"}


def run():
    source = HERE / "kids_redshift_profile.json"
    record = replay.read(source)
    kh = np.array(record["k_h_Mpc"])
    native = replay.native()
    survey = native["SURV"]["KiDS"]
    k, powers, epochs, _ = replay.restore()
    alphas, _ = replay.response(k, powers, epochs)
    def project(weights, sigma):
        amplitude = (sigma / .811)**2
        nodes = {}
        for z, key in NODES.items():
            p = powers[key] * amplitude**alphas[z] * weights[z]
            nodes[z] = (p, p)
        run = dict(k=k, k_lo=k[0], k_hi=math.pi*1024/400, nodes=nodes, B=np.ones_like(k))
        return run, native["Pmat"](run,"F")

    unity = {z: np.ones_like(k) for z in NODES}
    bare, p0 = project(unity, .811)
    support = native["support_mask"](survey, bare, p0)
    keep = survey["pubkeep"] & (support >= .9)
    data = native["subset"](survey, keep)
    assert np.array_equal(np.flatnonzero(keep), record["selected_zero_based"]) and data["N"] == 104
    archive = replay.read(replay.WL / "wlj2_shear.json")["C5_zb"]
    grid = np.linspace(.70, .90, 17)
    result = dict(scope="KiDS-1000 measured xi+/xi-, three halo power nodes at z=0,0.5,1, each with its own Ec3 transfer. Native inter-node interpolation and z>1 extrapolation. Five Gaussian source-redshift priors and one free alignment amplitude; no external CMB amplitude likelihood.",
                  amplitude_response="Recovered CO2 k- and z-dependent response P0 times (sigma8/.811)^(2 alpha), multiplied by the appropriate stored per-node halo ratio. The original local-time growth approximation for amplitude response applies.",
                  mask=dict(count=data["N"], minimum_baseline_support=float(support[keep].min()), k_bounds_h_per_Mpc=[float(k[0]),bare["k_hi"]], original_indices=np.flatnonzero(keep).tolist()),
                  software=[platform.python_version(), np.__version__, scipy.__version__, astropy.__version__], results={})
    for foot in ("canonical", "alt"):
        halo = record["halo_ratios"][foot]
        old = record["nominal_KiDS_fits"][foot]
        profile = {}
        for case, variant, field in (("reference", "baseline", "R_bar"), ("historical", "baseline", "R_tot"),
                                      ("fixed_baryon", "literal", "R_tot")):
            weights = {}
            for z in NODES:
                row = halo[str(z)]
                assert np.array_equal(row["baseline"]["R_bar"], row["literal"]["R_bar"])
                weights[z] = np.interp(np.log(k), np.log(kh), row[variant][field])
            cache = {}
            def fit(sigma):
                sigma = float(sigma)
                if sigma not in cache:
                    _, pm = project(weights, sigma)
                    f = native["fit"](survey, data, pm)
                    cache[sigma] = dict(chi2=f["chi2"], chi2_data=f["chi2_data"], A_IA=f["A_IA"], dz=f["dz"])
                return cache[sigma]
            fiducial = fit(.811)["chi2"]
            expected = old["reference"]["chi2"] if case == "reference" else old["variants"][variant]["unpinned"]["chi2"]
            assert abs(fiducial-expected) < .002
            values = [fit(s)["chi2"] for s in grid]
            index = int(np.argmin(values))
            assert 0 < index < len(grid)-1
            interval = (grid[index-1], grid[index+1])
            minimum = minimize_scalar(lambda s:fit(s)["chi2"], method="bounded", bounds=interval, options={"xatol": 2e-6})
            assert minimum.success and interval[0] < minimum.x < interval[1] and minimum.fun <= values[index]+1e-5
            profile[case] = dict(best_sigma8=float(minimum.x), fit=fit(minimum.x), fiducial_chi2=fiducial,
                                 scanned_sigma8=grid.tolist(), scanned_penalized_chi2=values,
                                 refinement_bounds=list(interval), minimum_on_grid=min(values))
            print(foot,case,'best',minimum.x,minimum.fun,flush=True)
        ref = profile["reference"]
        comparisons = {c:dict(free_delta_chi2=profile[c]["fit"]["chi2"]-ref["fit"]["chi2"],
                              fiducial_delta_chi2=profile[c]["fiducial_chi2"]-ref["fiducial_chi2"])
                       for c in ("historical","fixed_baryon")}
        historic = archive["Ec3|"+foot]
        errors = dict(reference=ref["fiducial_chi2"]-historic["chi2_bar"],
                      historical_delta=comparisons["historical"]["fiducial_delta_chi2"]-historic["d_cold"])
        assert max(abs(v) for v in errors.values()) < .002
        result["results"][foot] = dict(profiles=profile, comparisons=comparisons, archive_C5_errors=errors)
    paths = [Path(__file__), Path(replay.__file__), source, replay.NATIVE, replay.FITS, replay.COV,
             replay.SNAPSHOT, replay.RATIOS, replay.CO2/"co2_shear.json", replay.WL/"wlj2_shear.json"]
    result["sha256"] = {str(p.resolve().relative_to(replay.ROOT)):replay.sha(p) for p in paths}
    return result


if __name__ == "__main__":
    HERE.joinpath("kids_evolving_free.json").write_text(json.dumps(run(), indent=2, allow_nan=False)+"\n")
