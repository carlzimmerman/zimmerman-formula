"""Rescore kappa variants with identical lens membership, weights and errors."""
import json
from pathlib import Path
import sys

import numpy as np
from compare import HERE, load_data, matched, quadratic, table

lens, sums = load_data()
variants = np.load(HERE.parent/"coefficient/snapshots.npz")
reference = json.loads((HERE/"run/result.json").read_text())["snapshots"]
models = table(variants["r"],variants["mex"]+variants["mfield"])
matter = table(variants["r"],variants["mex"])
output = {}
for f in ["canonical","alt"]:
    ref, = [row for row in reference if row["name"].startswith(f+"_late_1.36_s1_")]
    half = ref["central"]
    cases = {"0.5":dict(esd=half["prediction"]["full"],q=half["full"]["q"],
                        q_to_half=0.)}
    cov = np.array(half["covariance"])
    for i,name in enumerate(variants["name"]):
        if not name.startswith(f+"_"):
            continue
        assert variants["z"][i]==ref["z"]
        profiles = dict(full=models[i],material=matter[i])
        m = matched(lens,sums,np.log10(ref["compact"]),ref["z"],profiles,"central")
        assert np.allclose(m["covariance"],cov) and np.allclose(m["data"],half["data"])
        est = m["prediction"]["full"]
        k = name.split("_k")[1].split("_")[0]
        cases[k] = dict(esd=est.tolist(),q=m["full"]["q"],
                        q_to_half=quadratic(est-half["prediction"]["full"],cov))
    assert len(cases)==5
    # Necessary gain intervals to enter the individual two-error bars.
    high, = [row for row in reference if row["name"].startswith(f+"_late_1.5_s1_")]
    intervals = {}
    for mode in ("central","catalog","far","host_free","h674"):
        h = high[mode]
        residual = np.array(h["data"])-h["prediction"]["material"]
        field = np.array(h["prediction"]["full"])-h["prediction"]["material"]
        err = np.array(h["errors"])
        assert np.all(field>0)
        intervals[mode] = dict(low=((residual-2*err)/field).tolist(),
                               high=((residual+2*err)/field).tolist())
    output[f] = dict(kappa=cases,high_mass_gain_intervals=intervals)

with Path(sys.argv[1]).open("x") as out:
    json.dump(output,out,indent=2,allow_nan=False)
