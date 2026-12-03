"""Compare variants using identical physical-annulus data and covariance."""
import json
from pathlib import Path
import sys

import numpy as np

root = Path(__file__).resolve().parent
reference = json.loads((root/"physical_main/result.json").read_text())
other = json.loads((root/"physical_env/result.json").read_text())
variants = {**reference["snapshots"], **other["snapshots"]}
output = {}
print("snapshot Q_fixed Q_to_reference")
for foot in ("canonical","alt"):
    for amp in ("1.65","1.8"):
        prefix = f"{foot}_late_{amp}_"
        name = prefix+"s-100_k0.5_base_w2_n51_f0.25_imp_t2_env500"
        ref = variants[name]
        stack = reference["stacks"][ref["cases"]["central"]["stack"]]
        L = np.linalg.cholesky(stack["cov"])
        for key,row in variants.items():
            if not key.startswith(prefix):
                continue
            prediction = np.array(row["prediction"]["full"])
            def distance(target):
                delta = np.linalg.solve(L, target-prediction)
                return float(delta@delta)
            q = distance(stack["data"])
            dist2 = distance(ref["prediction"]["full"])
            if key==name:
                assert np.isclose(q,ref["cases"]["central"]["scores"]["full"]["full"])
                assert dist2==0.
            output[key] = dict(reference=name, q=q, distance_squared=dist2)
            print(key,round(q,4),round(dist2,4))
with Path(sys.argv[1]).open("x") as stream:
    json.dump(output,stream,indent=2,allow_nan=False)
