"""Check orbital edges and the all-baryon static control on the uncapped XJ1 galaxy grid."""

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[2]
XJ1 = ROOT / "closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface"
sys.path.insert(0, str(XJ1))
import xj1_lib2 as xj


def edge(record, halo, footing, native):
    radii, total, info = native(halo)
    if info.get("regime") != "galaxy" or "i_set" not in info:
        return None
    f = record["F"]
    r, outer, scale = info["R_set"], halo["rta"], halo["rs"]
    supply = (1 - f["FB"]) * halo["Mta"]
    mb = supply / f["Xsh"](footing)
    a0 = f["a0c"](footing)
    law = lambda u: float(f["phantom"](mb, u, a0))
    # Restrict to a true interior caustic and the raw law with no linear remainder.
    if not (0 < r < outer and law(r) < supply <= law(outer)):
        return None
    t = info["t"]
    assert t > 0
    native_cold = total - record["Bar"](halo, footing, radii)
    assert np.isclose(native_cold[info["i_set"]], law(r), rtol=1e-9)
    rm = math.sqrt(f["G"] * mb * f["h"] / a0)
    norm = math.log1p(outer / scale) - outer / (outer + scale)

    def slopes(u):
        # Derivatives of the cold cumulative on each side, in native units.
        x, y = u / rm, u / scale
        left = mb / rm * x / math.hypot(0.5, x)
        right = t * supply / (scale * norm) * y / (1 + y)**2
        return left, right

    left, right = slopes(r)
    step = min(r, outer - r) * 1e-5
    left_fd = (law(r + step) - law(r - step)) / (2 * step)
    right_fd = (t * (1 - f["FB"]) * (f["M_L"](halo, r + step) - f["M_L"](halo, r - step))
                / (2 * step))
    np.testing.assert_allclose((left, right), (left_fd, right_fd), rtol=3e-6, atol=0)
    ratio = left / right
    assert abs(ratio - 1) > 1e-7
    width = None
    if ratio < 1:
        # Isotropy requires rho(inner endpoint) >= rho(outer endpoint).
        def residual(w):
            a, b = r * (1 - w), r * (1 + w)
            return slopes(a)[0] / (1 - w)**2 - slopes(b)[1] / (1 + w)**2

        maximum = min(1 - 1e-7, (outer - r) / r)
        if residual(maximum) >= 0:
            width = brentq(residual, 0., maximum)
    # Zero-stiffness all-polarization control, evaluated at the same join.
    baryons = record["Bar"](halo, footing, r)
    full_cold = float(f["phantom"](baryons, r, a0))
    grav_scale = a0 * r**2 / (f["G"] * f["h"])
    assert baryons > mb and full_cold > law(r)
    assert np.isclose(full_cold * (full_cold + baryons), baryons * grav_scale, rtol=5e-13)
    assert 0 < full_cold / grav_scale < 1
    reference = (1 - f["FB"]) * f["M_L"](halo, r)
    full_t = (supply - full_cold) / (supply - reference)
    assert np.isclose(full_cold + full_t * (supply - reference), supply)
    return dict(ratio=ratio, w_min=width, log_mb=math.log10(mb / f["h"]),
                cold_increase=full_cold / law(r) - 1, supply_fraction=full_cold / supply, full_t=full_t)


def main():
    record = xj.X.rec()
    xj.install()
    results = []
    for z in (0, 2.2, 3, 4.4):
        record["set_z"](z)
        for footing in ("canonical", "alt"):
            vstar = xj.X.vstar(footing, z)
            native = xj.exact_fn(footing, z, vstar, xj.COL_K[3])
            active = [h for h in record["L"]["HB"] if record["F"]["v_vir"](h) <= vstar]
            values = [v for h in active if (v := edge(record, h, footing, native)) is not None]
            downward = [v for v in values if v["ratio"] < 1]
            resolved = [v["w_min"] for v in downward if v["w_min"] is not None]
            results.append(dict(z=z, footing=footing, slow=len(active), raw_galaxies=len(values),
                                outward_rises=len(downward), outward_falls=len(values)-len(downward),
                                ratio_range=[min(v["ratio"] for v in values), max(v["ratio"] for v in values)],
                                located_widths=len(resolved),
                                width_fraction_range=[min(resolved), max(resolved)] if resolved else None,
                                all_baryon_control={
                                    "cold_increase_range": [min(v["cold_increase"] for v in values),
                                                            max(v["cold_increase"] for v in values)],
                                    "maximum_share_used": max(v["supply_fraction"] for v in values),
                                    "negative_exterior_weights": sum(1 for v in values if v["full_t"] < 0),
                                    "exterior_weight_range": [min(v["full_t"] for v in values),
                                                              max(v["full_t"] for v in values)],
                                }))
    return results


if __name__ == "__main__":
    report = json.dumps(main(), indent=2, allow_nan=False) + "\n"
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(report)
    else:
        print(report, end="")
