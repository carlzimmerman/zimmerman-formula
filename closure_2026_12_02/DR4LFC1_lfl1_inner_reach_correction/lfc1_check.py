"""DR4LFC1: the inner Milky Way counterexample, on synthetic velocities only (no Gaia DR4 data, no network).

The computation is the check written on 2026-11-29 in a review kept local (it is not in the repository); this copy
changes only this docstring. It calls the registered scoring functions of lane LFL1 (lfl1_score.py, sha256 pinned
below) on four synthetic curves and asserts the label each one gets. Run from the repo root:
    python3 -B closure_2026_12_02/DR4LFC1_lfl1_inner_reach_correction/lfc1_check.py
It writes no file. kappa = 1/2 FITTED; footings never pooled; nothing here is a measurement."""

import csv
import hashlib
import sys
from pathlib import Path

import numpy as np
import scipy


ROOT = Path(__file__).resolve().parents[2]
LANE = ROOT / "closure_2026_11_28/LFL1_like_for_like_milky_way"
RADII = ROOT / "real_research/data/mw_rc_ou2024_table1.tsv"
sys.path.insert(0, str(LANE))
import lfl1_score as lfl


def minimum_chi_squared(models, observed, error, norm, floor):
    """Profile the supplied model grid using the rank-one covariance inverse."""
    residual = observed - models
    variance = error**2 + (floor * models)**2
    common = norm * observed
    diagonal = np.sum(residual**2 / variance, axis=1)
    projection = np.sum(residual * common / variance, axis=1)
    correction = projection**2 / (1 + np.sum(common**2 / variance, axis=1))
    return np.min(diagonal - correction)


def check_case(sealed, halo, radii, variant, stat_fraction, norm, expected):
    # Generate velocities from the original tabulation, separately from the scorer.
    p2 = sealed.d["predictions"]["canonical"]["RMv"][variant]["P2"]["Vc"]
    velocity = np.interp(radii, sealed.d["grids"]["P2_R"], p2)
    error = velocity * stat_fraction
    sample = {
        "id": "synthetic inner curve",
        "R0_kpc": 8.122,
        "curve": {"R": radii, "V": velocity, "sigma_stat": error, "norm_frac": norm},
    }
    # The release-day CLI requires real DR4 provenance. Use its actual scoring
    # function with an explicitly synthetic input, as in the lane's own checks.
    results = lfl.score(sealed, halo, sample)
    for footing, expected_label in zip(lfl.MW.FOOTS, expected):
        result = results[footing]
        assert result["labels"]["vector"] == expected_label, result["labels"]
        gaps = []
        for solar_radius in lfl.MW.R0_SET:
            r = radii * 8.122 / solar_radius
            assert np.all((r >= sealed.Rc[0]) & (r < 27))
            args = (velocity, error, norm, sealed.floors["P2"])
            form = minimum_chi_squared(sealed.curve("RMv", footing, r), *args)
            rivals = [minimum_chi_squared(halo.curve(str(i), footing, r), *args)
                      for i in range(len(lfl.MASSES))]
            gap = min(rivals) - form
            detail = lfl.one(sealed, halo, sample, footing, solar_radius, lite=True)
            assert np.isclose(gap, detail["delta"], rtol=0, atol=1e-8)
            assert detail["label"] == expected_label
            gaps.append(f"{gap:+.3f}")
        print(footing, ", ".join(gaps), expected_label)


def main():
    pins = {
        LANE / "lfl1_score.py": "32ca3d1f9f3f0f907067975c29e6f97ec588add7e0739e96eb5cd5069ceb1411",
        RADII: "606e399f06f880f130bba304dcf98b20638f46f4de4ef8e399ce8e60904e6fe7",
    }
    for path, digest in pins.items():
        assert hashlib.sha256(path.read_bytes()).hexdigest() == digest, path
    with RADII.open() as stream:
        rows = csv.DictReader((line for line in stream if not line.startswith("#")), delimiter="\t")
        radii = np.array([float(row["R_kpc"]) for row in rows])
    radii = radii[radii < 27]
    assert (len(radii), radii.min(), radii.max()) == (36, 6.27, 25.02)
    sealed = lfl.MW.Sealed(lfl.MW.load_sealed())
    halo = lfl.Halo(sealed)
    print(f"Python {sys.version.split()[0]}, NumPy {np.__version__}, SciPy {scipy.__version__}")
    print("Synthetic curves, 36 radii from 6.27 to 25.02 kpc. Solar radii:", lfl.MW.R0_SET)
    print("Central canonical truth, independent 1% errors, no common error")
    check_case(sealed, halo, radii, "B1_s1", 0.01, 0, ("LEVEL", "LEVEL"))
    print("Interior canonical truth, independent 1% errors, no common error")
    check_case(sealed, halo, radii, "B1_s-/2", 0.01, 0, ("FORM B PREFERRED", "FORM B PREFERRED"))
    print("Lower census endpoint canonical truth, independent 2% errors, 0.5% common")
    check_case(sealed, halo, radii, "B1_s-", 0.02, 0.005, ("FORM B PREFERRED", "FORM B PREFERRED"))
    print("Same interior truth, 3% errors through 22 kpc, 15% beyond, 3% common")
    check_case(sealed, halo, radii, "B1_s-/2", np.where(radii <= 22, 0.03, 0.15),
               0.03, ("LEVEL", "LEVEL"))


if __name__ == "__main__":
    main()
