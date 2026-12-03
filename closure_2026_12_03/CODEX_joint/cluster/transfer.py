"""Projected corrections to X30 cluster amplitude keys at fixed geometry."""
import json
from pathlib import Path
import sys

import numpy as np
from astropy.io import fits

obs = np.load("rebuild_2026_10_22/X7_cluster_core_significance/x7_measure_percluster.npz")
cluster = fits.getdata("real_research/data/erass1cl_primary_v3.2.fits", 1)
lookup = dict(zip([str(n).strip() for n in cluster["NAME"]], cluster["KT"]))
kt = np.array([lookup[str(n).strip()] for n in obs["name"]], dtype=float)
valid = np.isfinite(kt) & (kt > 0)
mg = obs["Mgas500"]
mass = np.digitize(mg, np.quantile(mg, [1/3, 2/3]))
temp = np.digitize(kt, np.quantile(kt[valid], [1/3, 2/3]))
assert len(mg) == 326 and (mass == 2).sum() == 109
edges = np.geomspace(.15, 3, 9)
radius = np.sqrt(edges[1:]*edges[:-1])
cache = Path("closure_2026_12_03/RTG13_red_team_cluster_shear/cache_jobs")
cases = {f: json.loads((cache/f"BASE_{f}.json").read_text())["cells"]
         for f in ("0.034", "0.0615")}


def response(delta):
    """delta(obs, radius_mpc, hkey, fs, foot) returns ESD, shape (326, 8) or (8,)."""
    result = {}
    for fs, data in cases.items():
        for foot, hc in data.items():
            for h, cells in hc.items():
                i = list(obs["hkeys"]).index(h)
                assert i in (1, 2)
                e = obs["E"][:, i]
                w = np.where(e < 1e8, 1/e**2, 0)
                boost = obs["den"][:, i].sum(0) / obs["den_r"][:, i].sum(0)
                n = w * boost * (obs["D"][:, i] - obs["leakP"][:, i-1, 0])
                add = w * delta(obs, radius, h, fs, foot)
                den = {}
                for k, g in cells.items():
                    _, band, group = k.split("-")
                    if group == "b":
                        continue
                    sel = {"all": valid, "Mall": np.ones(len(mg), bool)}.get(group)
                    if sel is None:
                        t = int(group[1]) - 1
                        sel = mass == t if group.startswith("M") else valid & (temp == t)
                    idx = np.ix_(sel, {"IN":[0, 1, 2], "MID":[3, 4, 5], "OUT":[6, 7]}[band])
                    a, p, s = g["meas"], g["pred"], g["s"]
                    den[k] = n[idx].sum()/a
                    step = add[idx].sum()/den[k]
                    assert step > 0 and den[k] > 0
                    result[f"{foot}/{fs}/{h}/{k}"] = dict(
                        step=step, z_unit=(a-p-step)/s,
                        lo=(a-p-2*s)/step, hi=(a-p+2*s)/step)
                for group, allkey in (("T", "all"), ("M", "Mall")):
                    ks = [f"G-OUT-{group}{j}" for j in (1, 2, 3)]
                    target = "G-OUT-"+allkey
                    for quantity in ("meas", "pred"):
                        value = sum(den[k]*cells[k][quantity] for k in ks)
                        assert np.isclose(value, den[target]*cells[target][quantity], rtol=1e-9)
    assert len(result) == 104
    return result


def cored(obs, r, h, fs, foot):
    x = np.hypot(.21, r)
    return 1.35*r**2/(x*(.21+x)**2)


def plummer(obs, r, h, fs, foot):
    return 2.55*r**2/(r**2+.73**2)**2


if __name__ == "__main__":
    output = json.dumps(dict(cored=response(cored), plummer=response(plummer)),
                        indent=2, allow_nan=False)
    if len(sys.argv) > 1:
        with open(sys.argv[1], "x") as f:
            print(output, file=f)
    else:
        print(output)
