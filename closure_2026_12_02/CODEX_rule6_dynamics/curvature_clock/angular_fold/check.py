"""Check solid-angle averaged sheet integrals and read native XJ1 edge slopes."""
import json
import math
import sys
from pathlib import Path

from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
REVIEW = ROOT / "reviews/claude_closure_review_2026_11_29/rule6"
ORBIT = ROOT / "closure_2026_11_29/TFD1_third_caustic_dynamics/orbit_run/results.json"


def numerical_moment(x, d, epsilon=0.0, quadrupole=False):
    """Average the local pair density over physical angle, with A=1 and 0<x<d."""
    if x <= 0:
        return 0.0
    assert x < d and 0 <= 2 * epsilon < d
    phi_max = math.asin(math.sqrt(x / (2 * epsilon))) if x < 2 * epsilon else math.pi / 2

    def meridian(phi):
        b = 2 * epsilon * math.sin(phi)**2
        width = math.sqrt((x - b) / (d - b))
        # μ=width*s leaves a Jacobi weight (1-s)^(-1/2) on [0,1].
        def ordinate(s):
            angular = (3 * (width * s)**2 - 1) / 2 if quadrupole else 1
            return angular / math.sqrt((d - b) * (1 + s))

        return quad(ordinate, 0, 1, weight="alg", wvar=(0, -0.5), epsabs=1e-13)[0]

    return 2 / math.pi * quad(meridian, 0, phi_max, epsabs=1e-13)[0]


def geometry_checks():
    maximum_error = 0.0
    for d in (0.03, 1, 17):
        for depth in (1e-8, 1e-4, 0.1, 0.5, 0.99):
            x = d * depth
            mean = numerical_moment(x, d)
            exact = math.pi / (2 * math.sqrt(d))
            moment = numerical_moment(x, d, quadrupole=True) / mean
            maximum_error = max(maximum_error, abs(mean / exact - 1),
                                abs(moment - (3 * depth / 4 - 0.5)))
    assert maximum_error < 3e-13
    # For d=1 and fixed epsilon, break the ridge and approach its actual maximum.
    broken = []
    for epsilon in (0.005, 0.07, 0.21):
        ratios = []
        for relative_depth in (0.1, 0.001, 0.00001):
            x = epsilon * relative_depth
            mean = numerical_moment(x, 1, epsilon)
            leading = math.sqrt(x / (2 * epsilon))
            ratios.append(mean / leading)
        assert abs(ratios[-1] - 1) < 2e-6
        assert abs(ratios[0] - 1) > abs(ratios[1] - 1) > abs(ratios[2] - 1)
        broken.append(dict(epsilon_over_d=epsilon, mean_over_asymptote=ratios))
    return dict(maximum_analytic_check_error=maximum_error,
                triaxial_depths_over_epsilon=[0.1, 0.001, 0.00001], triaxial=broken)


def native_checks():
    groups = json.loads((REVIEW / "transport_check.json").read_text())["native_cells"]
    archived = json.loads(ORBIT.read_text())
    counts, samples = [], []
    inward_total, outward_total = 0, 0
    four = [s for s in json.loads((REVIEW / "junction_results.json").read_text()) if s["z"] == 0]
    assert len(groups) == len(archived) == 8 and len(four) == 4
    min_jump = float("inf")
    for summary in archived:
        key = "{}_z{:g}".format(summary["footing"], summary["z"])
        rows = [row for row in groups[key] if row["regime"] == "galaxy"]
        assert len({row["logMb"] for row in rows}) == len(rows)
        assert all(row["t"] > 0 and row["h"] > 0 for row in rows)
        inward = sum(row["h"] > 1 for row in rows)
        outward = sum(row["h"] < 1 for row in rows)
        assert (len(rows), inward, outward) == (summary["raw_galaxies"],
                                               summary["outward_falls"], summary["outward_rises"])
        min_jump = min(min_jump, min(abs(row["h"] - 1) for row in rows))
        inward_total += inward
        outward_total += outward
        counts.append(dict(footing=summary["footing"], z=summary["z"],
                           inward=inward, outward=outward, rows=len(rows)))
        if summary["z"] != 0:
            continue
        for target in (9.4, 10.45):
            row = min(rows, key=lambda r: abs(r["logMb"] - target))
            audit, = [s for s in four if s["foot"] == summary["footing"]
                      and math.isclose(s["log10_Mb"], row["logMb"], abs_tol=2e-12, rel_tol=0)]
            h, t = row["h"], row["t"]
            contrast = t * (h - 1)
            signed_amplitude = 2 / math.pi * contrast
            analytic = audit["t"] * (audit["rho_inside_over_outside"] - 1)
            assert math.isclose(analytic, contrast, rel_tol=5e-8)
            samples.append(dict(footing=summary["footing"], logMb=row["logMb"],
                                r3_kpc=row["R3_kpc"], t=t, inner_over_outer=h,
                                jump_over_rho_ref=contrast,
                                signed_A_over_sqrt_d_over_rho_ref=signed_amplitude,
                                signed_A_over_sqrt_d_over_rho_out=2 / math.pi * (h - 1)))
    assert inward_total + outward_total == 1173 and min_jump > 1e-7
    return dict(total=inward_total + outward_total, inward=inward_total, outward=outward_total,
                min_abs_h_minus_one=min_jump, groups=counts, samples_z0=samples)


if __name__ == "__main__":
    result = dict(geometry=geometry_checks(), junctions=native_checks())
    report = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(report)
    else:
        print(report, end="")
