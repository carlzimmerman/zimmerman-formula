"""Post-hoc tests of projected shear at fixed mass, template, geometry and errors.

From repository root, run python3 -B closure_2026_12_03/CODEX_joint/cluster/response.py
after galaxy/bound.py. Pass an optional fresh output file as the first argument.
"""
from fractions import Fraction
import json
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import lsq_linear

day = Path("closure_2026_12_03")
rtg = day / "RTG13_red_team_cluster_shear/cache_jobs"
iso = day / "ISO1_g11a_isolation_selection/iso1_g11a.json"
gal = day / "CODEX_joint/galaxy/run/result.json"
covfile = Path("real_research/data/lensing_rar/brouwer2021_rar/"
               "Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt")


def intersection(rows):
    """Handle finite saved decimals exactly until final display."""
    lo, lower_key = max((a - 2*s, k) for k, a, s in rows)
    hi, upper_key = min((a + 2*s, k) for k, a, s in rows)
    low = max(0, lo)
    if low <= hi:
        assert all(abs(a - (low + hi)/2) <= 2*s for _, a, s in rows)
    return dict(lo=float(low), hi=float(hi), lower_key=lower_key,
                upper_key=upper_key, feasible=low <= hi)


def cluster_rows(foot):
    rows = []
    for fs in ("0.034", "0.0615"):
        d = json.loads((rtg / f"BASE_{fs}.json").read_text(), parse_float=Fraction)
        assert d["gas"] == "0.005" and d["fs"] == fs
        assert sorted(d["cells"][foot]) == ["h0672", "h0686"]
        for h, cells in d["cells"][foot].items():
            assert len(cells) == 15
            for k, v in cells.items():
                p, s, a = v["pred"], v["s"], v["meas"]
                assert p > 0 and s > 0 and abs((a - p)/s - v["Z"]) < 1e-12
                rows.append((f"{k}/{fs}/{h}", a/p, s/p))
    return rows


summary = json.loads(iso.read_text(), parse_float=Fraction)["regrade"]
arrays = json.loads(gal.read_text())
threshold = arrays["threshold"]
rad = np.asarray(arrays["radius_mpc"])
data = np.asarray(arrays["data"])
ix = np.arange(60).reshape(4, 15)[:, 3:].ravel()
assert len(rad) == 12 and len(data) == 48 and rad[0] > .08
cv = np.loadtxt(covfile)
cov = (cv[:, 4] / cv[:, 6]).reshape(4, 4, 15, 15).transpose(0, 2, 1, 3)
cov = cov.reshape(60, 60)[np.ix_(ix, ix)]
assert np.allclose(cov, cov.T)
L = np.linalg.cholesky(cov)


def fit(X, y, bounds=None):
    w = np.linalg.solve(L, X)
    v = np.linalg.solve(L, y)
    if bounds is None:
        b, _, rank, _ = np.linalg.lstsq(w, v, rcond=None)
        assert rank == X.shape[1] and np.linalg.norm(w.T @ (w @ b - v)) < 1e-7
    else:
        sol = lsq_linear(w, v, bounds=bounds, method="bvls")
        assert sol.success and sol.optimality < 1e-7
        b = sol.x
    r = y - X @ b
    stat = r @ np.linalg.solve(cov, r)
    assert abs(stat - np.linalg.norm(w @ b - v)**2) < 1e-7
    return dict(chi2=stat, coefficients=b.tolist())


def grade(x):
    z = []
    for group in np.split(np.arange(12), [2, 4, 6, 9]):
        i = np.concatenate([group+j*12 for j in range(4)])
        weight = np.linalg.solve(cov[np.ix_(i, i)], x[i])
        z.append(weight @ (data-x)[i]/np.sqrt(weight @ x[i]))
    value = np.linalg.norm(np.linalg.solve(L, data-x))**2
    assert abs(value - (data-x) @ np.linalg.solve(cov, data-x)) < 1e-7
    return dict(chi2=value, z=z, meets_lines=bool(value <= threshold and max(map(abs, z)) <= 2))


result = {"chi2_limit": threshold}
for foot in ("canonical", "alt"):
    rows = cluster_rows(foot)
    cases = {}
    result[foot] = dict(cluster=intersection(rows), galaxy=cases)
    for version in ("c", "m", "p"):
        for corner in ("CENTRAL", "FAVOURABLE", "UNCORRECTED"):
            v = summary[f"R6{version}X|{foot}"][corner]
            gs = [(k, v[k]["A"], v[k]["sigma"]) for k in
                  ("G100", "G200", "G300", "G1M", "G3M")]
            case = dict(constant=intersection(gs))
            cases[version + "/" + corner] = case
            if version != "c" or corner == "UNCORRECTED":
                continue
            both = [intersection(gs[:3] + [r for r in rows if "G-IN-" in r[0]]),
                    intersection(gs[3:] + [r for r in rows if "G-IN-" not in r[0]])]
            case["joint_band_intervals"] = both
            raw = arrays["cases"][foot + "/" + corner]
            model = np.asarray(raw["baseline_host"]) + raw["environment"]
            residual = data - model
            assert abs(residual @ np.linalg.solve(cov, residual) - float(v["chi2"])) < 1e-6
            assert np.allclose(grade(model)["z"], [float(v[k]["nsig"]) for k, _, _ in gs])
            if all(i["feasible"] for i in both):
                inner = np.tile(rad < .46, 4)
                design = np.column_stack((model*inner, model*~inner))
                bounds = [[i[k] for i in both] for k in ("lo", "hi")]
                case["joint_two_band"] = fit(design, data, bounds)
            # Universal additive 1/R term, then arbitrary amplitude per mass
            # bin, then a universal additive term of arbitrary radial shape.
            sis = np.kron(np.eye(4), (1/rad)[:, None])
            case["additive_shared_inverse_R"] = fit(sis.sum(1)[:, None], residual)
            case["additive_per_mass_inverse_R"] = fit(sis, residual)
            case["additive_shared_free_radial"] = fit(np.tile(np.eye(12), (4, 1)), residual)
            # Post-hoc witnesses selected after exploring 60 core radii
            # uniformly between .05 and 1.5 Mpc in the two central cases.
            plummer = 2.55 * rad**2 / (rad**2 + .73**2)**2
            length = np.hypot(rad, .21)
            cored = 1.35 * (2/(length+.21) - 1/length)
            assert np.allclose(cored, 1.35*rad**2/(length*(length+.21)**2))
            case["plummer"] = grade(model + np.tile(plummer, 4))
            case["cored"] = grade(model + np.tile(cored, 4))
assert len(summary) == 6
output = json.dumps(result, indent=2, allow_nan=False)
if len(sys.argv) > 1:
    with open(sys.argv[1], "x") as f:
        print(output, file=f)
else:
    print(output)
