"""A conservative areal-gauge bound for a literal static XJ1 mass profile.

Use km/s, kpc, solar masses. The cosmological acceleration bound is
H_lambda^2 r with H_lambda <=100 km/s/Mpc. See RELATIVISTIC.md.
"""
import json
import math

from annulus import SOURCE, C_LIGHT
from scipy.integrate import quad


def bound(row):
    r_m, r_edge = row["rM_kpc"], row["R3_kpc"]
    a0 = row["a0_km2_s2_kpc"]
    g_mb = a0 * r_m**2
    c2 = C_LIGHT**2
    h_lambda2 = 0.1**2
    r_core, left, right = 0.05*r_m, 0.65*r_edge, 0.9*r_edge
    assert 0 < r_core < left < right
    mass_edge = 1 + row["edge_cold_Mb"] + row["edge_diffuse_Mb"]
    def f_lower(r):
        return 1 - (2*g_mb*mass_edge/r + h_lambda2*right**2) / c2
    f_core, f_annulus = f_lower(r_core), f_lower(left)
    assert 0 < f_core <= f_annulus <= 1
    cold_left = math.hypot(0.5, left/r_m) - 0.5
    assert g_mb * (1 + cold_left) / right**2 > h_lambda2 * right

    # t = KP_s / a0 <= ratio * t_c, from proper divergence and saturation
    # at r_core. t_c is decreasing outwards; C is increasing.
    ratio = 1/math.sqrt(f_core) + (r_core/r_m)**2/cold_left
    tc = 1/(0.5 + math.hypot(0.5, left/r_m))
    assert ratio * tc < 1
    response_ratio = ratio * (1 - tc) / (1 - ratio*tc)
    stiff = row["stiffness_upper_km2_s2"]
    b_max = 1 + stiff/c2
    epsilon = b_max * right * a0 / (2*c2)
    assert epsilon < math.sqrt(f_annulus)
    error_coeff = (1 + epsilon) * response_ratio / f_annulus - 1
    compact_work = quad(lambda r: g_mb*(0.5+math.hypot(0.5, r/r_m))/r**2,
                        left, right, epsabs=1e-10)[0]
    lambda_work = h_lambda2 * (right**2-left**2)/2
    diffuse = row["potential_needed_km2_s2"]
    grav_work = compact_work + diffuse
    margin = (diffuse - lambda_work - error_coeff*compact_work - stiff)/grav_work
    return dict(log_mb=row["logMb"], margin=margin, newtonian=(diffuse-stiff)/grav_work,
                correction=(lambda_work + error_coeff*compact_work)/grav_work)


if __name__ == "__main__":
    data = json.loads(SOURCE.read_bytes())
    assert data["annulus_R3"] == [0.65, 0.9]
    total = 0
    for key, group in data["static"].items():
        rows = [bound(row) for row in group["uncapped_cells"]]
        assert all(0 < r["margin"] < r["newtonian"] for r in rows)
        total += len(rows)
        example = min(rows, key=lambda r: abs(r["log_mb"]-10))
        print(f"{key:16s} cells={len(rows):3d} strict deficit / gravitational work = "
              f"{min(r['margin'] for r in rows):.6f}..{max(r['margin'] for r in rows):.6f}; "
              f"at logMb={example['log_mb']:.5f}: {example['margin']:.6f}; "
              f"max allowed weakening={max(r['correction'] for r in rows):.6f}")
    assert total == 1173
