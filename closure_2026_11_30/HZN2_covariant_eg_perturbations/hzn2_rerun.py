#!/usr/bin/env python3
"""HZN2 amendment A6: re-run of the Q1 data that ended NOT EVALUABLE on the 60 s wall-time guard, with HZN2_WALL
(900 s). Imports hzn2_num.py's background() up to its Q1 section (same equations, nothing changed). One footing per
process. Writes hzn2_rerun_<foot>.json. Adopts nothing."""
import os, sys, json, io, contextlib, warnings
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); foot = sys.argv[1]
src = open(os.path.join(HERE, "hzn2_num.py")).read(); src = src[:src.index('P("=" * 100); P("Q1 homogeneous')]
g = {"__file__": os.path.join(HERE, "hzn2_num.py"), "__name__": "hzn2_num_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, "hzn2_num.py", "exec"), g)
prev = json.load(open(os.path.join(HERE, f"hzn2_num_{foot}.json")))["Q1"][foot]["not_evaluable_data"]
out = {}
for key in prev:
    rd, norm, mass, scs, ph0 = key.split("|"); s_c = int(scs[2:]); phi0 = float(ph0.split("=")[1])
    bg = g["background"](foot, phi0, mass, s_c, -1, norm)
    if "sol" not in bg: out[key] = dict(status=bg["status"], err=bg["err"])
    else:
        import numpy as np
        reach = bg["zend"] >= 3399.0
        out[key] = dict(zend=float(bg["zend"]), why=bg["why"], share_z0=float(bg["share"][0]), max_abs_share=float(np.max(np.abs(bg["share"]))), reach=bool(reach),
                        admissible=bool(reach and all(abs(s_) <= 0.1 for s_, z_ in zip(bg["share"], 1 / bg["a"] - 1) if z_ >= 1100) and np.all(g["chi_hat"](bg["x"]) > 0)))
    print(foot, key, out[key], flush=True)
json.dump(out, open(os.path.join(HERE, f"hzn2_rerun_{foot}.json"), "w"), indent=1)
