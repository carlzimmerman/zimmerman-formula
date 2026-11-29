"""Profile the constant vacuum density against the 15 CFG684 cosmic chronometers.

No CMB, BAO, supernova or H0 likelihood for the expansion. This fit assumes
a flat expanding dust-plus-vacuum GR background. It also checks compressed
galaxy measurements separately from the two fixed project calibrations.
"""
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.constants import c, parsec
from scipy.linalg import solve_triangular
from scipy.optimize import brentq, minimize_scalar

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOURCE = ROOT.parent / "_external_data/cfg684_inputs/cc"
H_FILE = SOURCE / "HzTable_MM_BC03.dat"
SYSTEMATICS = SOURCE / "data_MM20.dat"
LOCAL_GALAXIES = HERE / "sparc_ladder_check.json"
A0 = {"canonical": 9.3603e-11, "alternate": 1.1312e-10}
RATE_TO_SI = 1000 / (1e6 * parsec)


def bounded(function, upper):
    result = minimize_scalar(function, bounds=(0, upper), method="bounded", options={"xatol": 1e-8})
    assert result.success
    return min(((result.fun, result.x), (function(0.), 0.), (function(upper), upper)))


def run():
    z, data, errors = np.loadtxt(H_FILE, delimiter=",", usecols=(0, 1, 2), unpack=True)
    grid, imf, sps = np.loadtxt(SYSTEMATICS, usecols=(0, 1, 4), unpack=True)
    covariance = np.diag(errors ** 2)
    for fractional_percent in (imf, sps):
        vector = data * np.interp(z, grid, fractional_percent) / 100
        covariance += np.outer(vector, vector)
    lower = np.linalg.cholesky(covariance)
    weights = (1 + z) ** 3
    def chi(matter_rate, vacuum_rate):
        prediction = np.sqrt(matter_rate ** 2 * weights + vacuum_rate ** 2)
        diff = solve_triangular(lower, data - prediction, lower=True)
        return float(np.dot(diff, diff))
    def profile(vacuum_rate):
        return bounded(lambda m: chi(m, vacuum_rate), 300.)
    minimum, w = bounded(lambda x: profile(x)[0], 300.)
    _, matter = profile(w)
    assert 0 < w < 300 and 0 < matter < 300 and len(data) == 15
    ranges = {}
    for name, delta in (("delta_chi2_1", 1.), ("delta_chi2_3p841", 3.841)):
        def residual(x):
            return profile(x)[0] - minimum - delta
        lo = 0. if residual(0) <= 0 else brentq(residual, 0, w)
        hi = brentq(residual, w, 300.)
        ranges[name] = [lo, hi]
    kappas = {}
    for name, a0 in A0.items():
        kappa_times_rate = a0 * math.sqrt(8 * math.pi / 3) / (c * RATE_TO_SI)
        at_half = kappa_times_rate / .5
        fixed_chi, fixed_matter = profile(at_half)
        kappas[name] = dict(a0_m_s2=a0, conditional_best=kappa_times_rate/w,
                            intervals={k:[kappa_times_rate/hi, kappa_times_rate/lo if lo > 0 else None]
                                       for k,(lo, hi) in ranges.items()},
                            w_at_half=at_half, chi2_at_half=fixed_chi,
                            delta_chi2_at_half=fixed_chi-minimum, matter_rate_at_half=fixed_matter)
    # The first source quotes marginal posterior percentiles; the second
    # reports a galaxy bootstrap. Both are summaries, not native likelihoods.
    local = json.loads(LOCAL_GALAXIES.read_text())["primary"]
    assert local["n_galaxies"] == 10 and local["n_rings"] == 108
    accelerations = {
        "Desmond_2023_simple_scatter_no_external_field": dict(center=1.070, lower=.031, upper=.032, unit="1e-10 m/s²"),
        "P64_ten_local_distance_galaxies_E2": dict(center=local["median_log10_a0"],
                lower=local["bootstrap_sd_dex"], upper=local["bootstrap_sd_dex"], unit="log10(a0 in m/s²)"),
    }
    joint = {}
    conversion = c * RATE_TO_SI * math.sqrt(3 / (8 * math.pi))
    for name, datum in accelerations.items():
        log_scale = datum["unit"].startswith("log10")
        central_a0 = 10**datum["center"] if log_scale else datum["center"] * 1e-10
        best = central_a0 / (conversion * w)
        def combined(kappa):
            def at_rate(rate):
                prediction = conversion * rate * kappa
                if log_scale and prediction <= 0:
                    return math.inf
                value = math.log10(prediction) if log_scale else prediction / 1e-10
                error = datum["lower"] if value < datum["center"] else datum["upper"]
                return profile(rate)[0] - minimum + ((value - datum["center"]) / error)**2
            return bounded(at_rate, 300.)[0]
        assert abs(combined(best)) < 1e-8
        intervals = {}
        for label, level in (("delta_1",1.), ("delta_3p841",3.841)):
            intervals[label] = [brentq(lambda k: combined(k)-level, .01, best),
                                brentq(lambda k: combined(k)-level, best, 3.)]
        joint[name] = dict(input=datum, kappa_best=best, intervals=intervals,
                           delta_at_half=combined(.5))
    h0 = math.hypot(w, matter)
    return dict(model="H(z)^2 = M^2 (1+z)^3 + W^2; M,W in km/s/Mpc. Profile likelihood with fixed published covariance.",
                source_release="https://gitlab.com/mmoresco/CCcovariance", n=len(z), z_range=[min(z),max(z)],
                sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in (H_FILE, SYSTEMATICS, LOCAL_GALAXIES)},
                chi2_min=minimum, h0=h0, omega_m=(matter/h0)**2, vacuum_rate=w,
                matter_rate=matter, ranges_vacuum_rate=ranges, fixed_accelerations=kappas,
                compressed_galaxy_comparisons=joint)


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
