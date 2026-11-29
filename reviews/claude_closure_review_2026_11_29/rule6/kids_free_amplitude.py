"""Profile the KiDS-1000 fluctuation amplitude for the held group profiles.

Use the same nuisance likelihood and original 17-point grid. Refine the grid
minimum locally for each case, then compare with its own reference.
"""
import json
import platform
import sys
from pathlib import Path

import kids1000_replay as replay
import numpy as np
import scipy
from scipy.optimize import minimize_scalar


def run(foot):
    fit, count, kept, _, source = replay.make_likelihood()
    archive = replay.read(replay.HERE / "kids1000_replay.json")
    assert kept == archive["selected_zero_based"] and count == 104
    stored = archive["results"][foot]
    profiles = source["footings"][foot]["native"]
    out = {}
    for variant, profile, series in (("reference", "R_bar", "scan_reference"),
                                     ("baseline", "R_tot", "scan_total"),
                                     ("fixed_baryon", "R_tot", "scan_total")):
        key = "baseline" if variant == "reference" else variant
        record = stored[key][series]
        ratio = profiles[key][profile]
        grid = np.array(record["sigma8"])
        chis = np.array(record["penalized_chi2"])
        index = int(np.argmin(chis))
        assert 0 < index < len(grid) - 1
        def objective(sigma8):
            return fit(ratio, (float(sigma8) / .811)**2)["chi2"]
        assert abs(objective(grid[index])-chis[index]) < 1e-4
        edge = (grid[index-1], grid[index+1])
        minimum = minimize_scalar(objective, bounds=edge, method="bounded", options=dict(xatol=2e-5))
        assert minimum.success and edge[0] < minimum.x < edge[1]
        assert minimum.fun <= chis[index]+1e-5
        out[variant] = dict(best_sigma8=float(minimum.x), penalized_chi2=float(minimum.fun),
                            evaluations=minimum.nfev, best_grid_chi2=float(chis[index]))
    for entry in out.values():
        entry["delta_from_reference"] = entry["penalized_chi2"] - out["reference"]["penalized_chi2"]
    return dict(footing=foot, kept=count, software=[platform.python_version(),np.__version__,scipy.__version__],
                input_sha256={p.name:replay.sha(p) for p in (replay.HERE / "kids1000_replay.json",
                              Path(replay.__file__), Path(__file__))}, profiles=out)


if __name__ == "__main__":
    foot = sys.argv[1]
    assert foot in ("canonical", "alt")
    print(json.dumps(run(foot), indent=2, allow_nan=False))
