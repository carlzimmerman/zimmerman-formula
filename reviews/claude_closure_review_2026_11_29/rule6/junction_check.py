"""Test the continuum density and projected edge of the adopted spherical junction.

Run with python3 -B junction_check.py > junction_results.json. Imports the XJ1
library prefix only. All calculations use physical kpc and solar masses after
extracting each native halo. No interpolation between halo masses.
"""

import json
import math
import sys
from pathlib import Path

from scipy.integrate import quad


ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface"))
import xj1_lib2 as xj


def evaluate(foot, z, target, zlib):
    f = zlib["F"]
    hubble = f["h"]
    unit_radius = 1000 / ((1 + z) * hubble)
    vstar = xj.X.vstar(foot, z)
    haloes = [h for h in zlib["L"]["HB"] if f["v_vir"](h) <= vstar
              and zlib["regime"](h, foot) == "galaxy"]
    log_mass = lambda h: math.log10(zlib["Mb_fold"](h, foot) / hubble)
    h = min(haloes, key=lambda h: abs(log_mass(h) - target))
    radii, joined, info = xj.exact_fn(foot, z, vstar, xj.COL_K[3])(h)
    assert info["regime"] == "galaxy" and 0 < info["R_set"] < h["rta"]
    r_c = info["R_set"]
    edge = r_c * unit_radius
    outer = h["rta"] * unit_radius
    scale = h["rs"] * unit_radius
    baryons = zlib["Mb_fold"](h, foot) / hubble
    budget = (1 - f["FB"]) * h["Mta"] / hubble
    def native_inner(r):
        return float(f["phantom"](baryons * hubble, r / unit_radius, f["a0c"](foot))) / hubble
    def native_ref(r):
        return (1 - f["FB"]) * float(f["M_L"](h, r / unit_radius)) / hubble
    assert native_inner(outer) >= budget and native_inner(edge) < budget
    # For these rows the interior law is below its cap at the join, and
    # the linear remainder in FRZ1 is zero throughout the interior branch.
    r_m = unit_radius * math.sqrt(f["G"] * baryons * hubble**2 / f["a0c"](foot))
    def nfw(u):
        return math.log1p(u) - u / (1 + u)
    def slope_in(r):
        return baryons / r_m * (r / r_m) / math.sqrt(0.25 + (r / r_m)**2)
    def slope_ref(r):
        u = r / scale
        return budget / (scale * nfw(outer / scale)) * u / (1 + u)**2
    t = (budget - native_inner(edge)) / (budget - native_ref(edge))
    assert abs(t / info["t"] - 1) < 1e-11
    baryon_profile = zlib["Bar"](h, foot, radii)
    at_join = (joined[info["i_set"]] - baryon_profile[info["i_set"]]) / hubble
    assert abs(at_join / native_inner(edge) - 1) < 1e-11
    derivative_errors = []
    for primitive, slope in ((native_inner, slope_in), (native_ref, slope_ref)):
        dr = edge * 1e-5
        numerical = (primitive(edge + dr) - primitive(edge - dr)) / (2 * dr)
        derivative_errors.append(abs(numerical / slope(edge) - 1))
    assert max(derivative_errors) < 2e-9
    def contrast(r):
        return (slope_in(r) - t * slope_ref(r)) / (4 * math.pi * r**2)
    delta = contrast(edge)
    ratio = slope_in(edge) / (t * slope_ref(edge))
    assert abs(ratio - 1) > 0.005
    normalized = []
    for eps in (1e-3, 1e-4, 1e-5):
        b = edge * (1 - eps)
        chord = math.sqrt((edge - b) * (edge + b))
        integral = lambda fn: quad(fn, 0, 1, epsabs=0, epsrel=1e-9)[0]
        radius = lambda u: math.hypot(b, chord * u)
        sigma = 2 * chord * integral(lambda u: contrast(radius(u)))
        # The projected contrast mass outside the cylinder b is integrated
        # from b to R. Substitution r^2=b^2+u^2*chord^2 removes the endpoint root.
        mean_residual = -4 * chord**3 / b**2 * integral(lambda u: u**2 * contrast(radius(u)))
        dsigma = mean_residual - sigma
        normalized.append(dict(one_minus_b_over_R=eps, sigma=sigma/(2*delta*chord),
                               excess=dsigma/(-2*delta*chord)))
    for kind in ("sigma", "excess"):
        err = [abs(n[kind] - 1) for n in normalized]
        assert err[-1] < 0.03 * err[0] and err[-1] < 5e-4
    return dict(foot=foot, z=z, log10_Mb=log_mass(h), R3_kpc=edge, t=t,
                rho_inside_over_outside=ratio, delta_rho_Msun_per_kpc3=delta,
                derivative_relative_errors=derivative_errors, normalized_projection=normalized)


if __name__ == "__main__":
    xj.install()
    zlib = xj.X.rec()
    results = []
    for z, targets in [(0, [9.4, 10.45]), (3, [9.4])]:
        zlib["set_z"](z)
        for foot in xj.FOOTS:
            for target in targets:
                results.append(evaluate(foot, z, target, zlib))
    print(json.dumps(results, indent=2, allow_nan=False))
