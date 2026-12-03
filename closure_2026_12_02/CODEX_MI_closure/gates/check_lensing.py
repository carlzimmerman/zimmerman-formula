"""Test the compact-mass shear shape in four bins of the released KiDS Fig. 3."""
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import cholesky, solve_triangular
from scipy.optimize import lsq_linear
from scipy.stats import chi2


DATA = Path("real_research/data/lensing_rar/brouwer2021_rar")
PREFIX = "Fig-3_Lensing-rotation-curves_Massbin"
MASS_EDGES = np.array([8.5, 10.3, 10.6, 10.8, 11.0])


def observations():
    profiles = np.array([np.loadtxt(DATA / f"{PREFIX}-{i}.txt") for i in range(1, 5)])
    radius = profiles[:, :, 0]
    assert radius.shape == (4, 15) and np.allclose(radius, radius[0], rtol=0, atol=0)
    covariance = np.full((60, 60), np.nan)
    for low1, low2, r1, r2, cov, _, bias in np.loadtxt(DATA / f"{PREFIX}s_covmatrix.txt"):
        i, j = [int(np.flatnonzero(MASS_EDGES == m)[0]) for m in (low1, low2)]
        a, b = [int(np.flatnonzero(np.isclose(radius[0], r, rtol=1e-4))[0]) for r in (r1, r2)]
        assert np.isnan(covariance[15*i+a, 15*j+b])
        covariance[15*i+a, 15*j+b] = cov / bias
    assert np.allclose(covariance, covariance.T, rtol=1e-10)
    calibrated_error = (profiles[:, :, 3] / profiles[:, :, 4]).ravel()
    assert np.allclose(np.sqrt(np.diag(covariance)), calibrated_error, rtol=2e-4)
    return radius.ravel(), profiles[:, :, 1:3] / profiles[:, :, 4:5], covariance


def compare(radii, signal, covariance, power, ceiling):
    # One independent amplitude per stellar mass bin. For power 2 the coefficient
    # is the compact mass in units of 1e11 h70^-1 solar masses at fixed distance.
    bin_ids = np.repeat(np.arange(4), len(radii)//4)
    basis = 0.1 / (np.pi * radii[:, None]**power) * np.eye(4)[bin_ids]
    lower = cholesky(covariance, lower=True)
    whiten = lambda x: solve_triangular(lower, x, lower=True)
    x, y = whiten(basis), whiten(signal)
    amplitude, _, rank, _ = np.linalg.lstsq(x, y, rcond=None)
    assert rank == 4
    direct = np.linalg.solve(basis.T @ np.linalg.solve(covariance, basis),
                             basis.T @ np.linalg.solve(covariance, signal))
    assert np.allclose(direct, amplitude, rtol=1e-9, atol=1e-10)
    chi = float(np.sum((y-x@amplitude)**2))
    dof = len(y)-rank
    result = dict(chi2=chi, dof=int(dof), p=float(chi2.sf(chi, dof)),
                  amplitudes=amplitude.tolist())
    if ceiling is not None:
        constrained = lsq_linear(x, y, bounds=(0, ceiling), method="bvls")
        assert constrained.success and np.all(constrained.x <= ceiling+1e-10)
        result["mass_ceiling_chi2"] = float(2 * constrained.cost)
        result["bounded_amplitudes"] = constrained.x.tolist()
    return result


def main(output):
    radius, shear, covariance = observations()
    upper_stars = 10**MASS_EDGES[1:]
    upper_cold = upper_stars * 10**(-0.69*MASS_EDGES[1:] + 6.63)
    ceiling = (upper_stars*(10**0.2 + 1) + upper_cold*10**0.2) / 1e11
    results = {"maximum_compact_mass_1e11": ceiling.tolist(), "windows": {}}
    for r_max in [0.30, 1.10]:
        use = np.flatnonzero((radius > 0.1) & (radius <= r_max))
        subcov = covariance[np.ix_(use, use)]
        tangential = shear[:, :, 0].ravel()[use]
        cross = shear[:, :, 1].ravel()[use]
        # A known compact profile with four unequal amplitudes must be recovered.
        truth = np.repeat([1., 3., 2., 4.], len(use)//4)
        generated = 0.1*truth/(np.pi*radius[use]**2)
        known = compare(radius[use], generated, subcov, 2, None)
        assert known["chi2"] < 1e-18 and np.allclose(known["amplitudes"], [1, 3, 2, 4])
        cross_chi = float(cross @ np.linalg.solve(subcov, cross))
        results["windows"][str(r_max)] = {
            "radii_h70_Mpc": np.unique(radius[use]).tolist(),
            "compact": compare(radius[use], tangential, subcov, 2, ceiling),
            "inverse_radius_control": compare(radius[use], tangential, subcov, 1, None),
            "cross_zero_control": dict(chi2=cross_chi, dof=len(use), p=float(chi2.sf(cross_chi, len(use))))
        }
    output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
