"""Work needed to hold the native Form B halo on TFD1's interior annuli.

Run with python3 -B annulus.py. Input potentials are in (km/s)^2, lengths
in kpc, and accelerations in (km/s)^2/kpc. Output is written to stdout.
"""
from hashlib import sha256
import json
import math
from pathlib import Path
from scipy.integrate import quad


BASE = Path(__file__).resolve().parents[2]
SOURCE = BASE / "closure_2026_11_29/TFD1_third_caustic_dynamics/evolution/run/values.json"
C_LIGHT = 299792.458


def assess(row, inner_fraction, outer_fraction, stiffness_kpc):
    r_m = row["rM_kpc"]
    radius = row["R3_kpc"]
    a0 = row["a0_km2_s2_kpc"]
    left = inner_fraction * radius / r_m
    right = outer_fraction * radius / r_m
    # The exact compact baryons plus cold target have g/a0=(1/2+hypot(1/2,x))/x².
    def primitive(x):
        return math.asinh(2*x) - (0.5 + math.hypot(0.5, x)) / x

    compact = a0 * r_m * (primitive(right) - primitive(left))
    numeric = a0 * r_m * quad(lambda x: (0.5 + math.hypot(0.5, x)) / x**2,
                              left, right)[0]
    assert math.isclose(compact, numeric, rel_tol=1e-12)
    diffuse = row["potential_needed_km2_s2"]
    stiffness = row["stiffness_upper_km2_s2"]
    gravity = compact + diffuse
    residual = diffuse - stiffness
    fraction = residual / gravity
    # G M_b = a0*r_M². Use all mass within R3 at the smallest annular radius.
    mass_in_units_of_mb = 1 + row["edge_diffuse_Mb"] + row["edge_cold_Mb"]
    local_compactness_bound = (a0 * r_m**2 * mass_in_units_of_mb /
                               (inner_fraction * radius * C_LIGHT**2))
    assert 0 < fraction < 1 and local_compactness_bound > 0
    assert stiffness + 0.99 * residual < diffuse < stiffness + 1.01 * residual
    assert math.isclose(stiffness * row["needed_over_upper"], diffuse, rel_tol=2e-15)
    return dict(log_mb=row["logMb"], radius=radius, fraction=fraction,
                compactness=local_compactness_bound,
                coefficient=fraction / local_compactness_bound,
                length=stiffness_kpc * math.sqrt(diffuse / stiffness))


def main():
    blob = SOURCE.read_bytes()
    data = json.loads(blob)
    print("TFD1 input SHA256", sha256(blob).hexdigest())
    assert data["annulus_R3"] == [0.65, 0.90]
    for key, group in data["static"].items():
        assert not group["other_galaxy_rows_logMb"]
        base_length = 0.0217 if key.startswith("canonical") else 0.0229
        rows = [assess(row, *data["annulus_R3"], base_length)
                for row in group["uncapped_cells"]]
        fractions = [row["fraction"] for row in rows]
        print(f"{key:16s} n={len(rows):3d}  missing/gravity={min(fractions):.6f}"
              f"..{max(fractions):.6f}  min coefficient={min(r['coefficient'] for r in rows):.2f}"
              f"  L needed for every cell >= {max(r['length'] for r in rows):.3f} kpc")
        if key.endswith("_z0"):
            example = min(rows, key=lambda r: abs(r["log_mb"] - 10))
            print(f"   example logMb={example['log_mb']:.5f} R3={example['radius']:.3f} kpc"
                  f"  fraction={example['fraction']:.6f}  upper local compactness={example['compactness']:.4g}")


if __name__ == "__main__":
    main()
