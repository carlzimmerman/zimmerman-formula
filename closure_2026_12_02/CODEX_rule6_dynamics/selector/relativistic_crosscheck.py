"""Reproduce the static radial work bound from the archived decimal inputs.

Run python3 -B relativistic_crosscheck.py to print the independent JSON result.
Lengths are in kpc, speeds in km/s, and the normalization is total
gravitational work from the compact and diffuse gravitating sources.
"""

from hashlib import sha256
import json
from pathlib import Path
from platform import python_version

import mpmath
from mpmath import mp


ROOT = Path(__file__).resolve().parents[3]
SOURCE = Path("closure_2026_11_29/TFD1_third_caustic_dynamics/evolution/run/values.json")
COUNTS = {
    "canonical_z0": 191, "alt_z0": 196, "canonical_z2.2": 151, "alt_z2.2": 161,
    "canonical_z3": 129, "alt_z3": 139, "canonical_z4.4": 98, "alt_z4.4": 108,
}


def cell(row):
    rm, edge, a0 = row["rM_kpc"], row["R3_kpc"], row["a0_km2_s2_kpc"]
    stiff, diffuse = row["stiffness_upper_km2_s2"], row["potential_needed_km2_s2"]
    gm = a0 * rm**2
    c2, h2 = mp.mpf("299792.458")**2, mp.mpf("0.01")
    lo, hi, core = edge * mp.mpf("0.65"), edge * mp.mpf("0.90"), rm / 20
    mass = 1 + row["edge_cold_Mb"] + row["edge_diffuse_Mb"]
    assert 0 < core < lo < hi and diffuse > stiff > 0

    def fmin(radius):
        return 1 - (2 * gm * mass / radius + h2 * hi**2) / c2

    def q(radius):
        return mp.sqrt(mp.mpf("0.25") + (radius / rm)**2) - mp.mpf("0.5")

    # Integrate the compact contribution analytically in x=r/rM.
    def primitive(radius):
        x = radius / rm
        return (gm / rm) * (mp.asinh(2 * x) - (1 + q(radius)) / x)

    f_core, f_lo = fmin(core), fmin(lo)
    assert 0 < f_core <= f_lo < 1 and gm * (1 + q(lo)) / hi**2 > h2 * hi
    t = q(lo) * (rm / lo)**2
    a = 1 / mp.sqrt(f_core) + (core / rm)**2 / q(lo)
    eps = (1 + stiff / c2) * hi * a0 / (2 * c2)
    assert 0 < t < a * t < 1 and 0 < eps < mp.sqrt(f_lo)
    # Evaluate the force ratio directly on both signed-law positive arguments.
    response = (a * t / (1 - a * t)) / (t / (1 - t))
    compact = primitive(hi) - primitive(lo)
    allowance = h2 * (hi**2 - lo**2) / 2 + ((1 + eps) * response / f_lo - 1) * compact
    margin = (diffuse - allowance - stiff) / (diffuse + compact)
    assert 0 < margin < (diffuse - stiff) / (diffuse + compact) < 1
    return margin, f_core, eps, a * t, stiff / c2


def evaluate(raw, digits):
    with mp.workdps(digits):
        data = json.loads(raw, parse_float=mp.mpf)
        assert data["annulus_R3"] == [mp.mpf("0.65"), mp.mpf("0.90")]
        assert set(data["static"]) == set(COUNTS)
        result = {}
        for name, expected in COUNTS.items():
            group = data["static"][name]
            assert not group["other_galaxy_rows_logMb"]
            assert len(group["uncapped_cells"]) == expected
            result[name] = [cell(row) for row in group["uncapped_cells"]]
        return result


def main():
    raw = (ROOT / SOURCE).read_bytes()
    primary, comparison = evaluate(raw, 50), evaluate(raw, 80)
    with mp.workdps(80):
        drift = max(abs(a[0] - b[0]) for name in COUNTS
                    for a, b in zip(primary[name], comparison[name]))
        assert drift < mp.mpf("1e-45")
        rows = [row for group in primary.values() for row in group]
        assert len(rows) == 1173
        output = {
            "python": python_version(), "mpmath": mpmath.__version__,
            "source": SOURCE.as_posix(), "source_sha256": sha256(raw).hexdigest(),
            "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
            "work_decimal_digits": [50, 80], "reported_decimal_digits": 20,
            "input_precision": "Archived decimal numbers; extra working digits check arithmetic only.",
            "maximum_cell_margin_change_50_to_80_digits": mp.nstr(drift, 8),
            "total_cells": len(rows),
            "minimum_margins": {name: {"cells": len(group),
                                      "margin": mp.nstr(min(row[0] for row in group), 20)}
                                for name, group in primary.items()},
            "minimum_f_core": mp.nstr(min(row[1] for row in rows), 20),
            "maximum_epsilon": mp.nstr(max(row[2] for row in rows), 20),
            "maximum_A_times_t": mp.nstr(max(row[3] for row in rows), 20),
            "maximum_stiffness_over_c_squared": mp.nstr(max(row[4] for row in rows), 20),
        }
        print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
