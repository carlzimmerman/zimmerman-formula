#!/usr/bin/env python3
"""XFI1 POST HOC (AMENDMENTS.md A4): readouts of the STALLED runs at their last checkpoint (state.npz), reported only, never
graded. python3 xfi1_stalled_posthoc.py -> xfi1_stalled_posthoc.out. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import os, sys, json, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import xfi1_readout as X  # noqa: E402
C = json.load(open(os.path.join(HERE, "xfi1_cells.json"))); L = []
for d in sorted(glob.glob(os.path.join(HERE, "parts", "*"))):
    if os.path.exists(os.path.join(d, "done.json")) or not os.path.exists(os.path.join(d, "state.npz")):
        continue
    tag = os.path.basename(d); f = tag.split("_")[0]; lm = float(tag.split("_")[1][1:]); V = float(tag.split("_")[2][1:])
    c = [x for x in C["cells"][f] if x["logM"] == lm and x["V_kms"] == V][0]
    z = np.load(os.path.join(d, "state.npz")); NR, NT = z["q"].shape
    re = 0.05 * np.exp(0.05 * np.arange(NR + 1)); te = np.linspace(0, np.pi, NT + 1)
    gN = c["gpar"] / (re + 1) ** 2; g = 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * c["a0_code"])); gq = g * c["a0_code"] / (c["a0_code"] + g)
    core = float(4 * np.pi * gq[0] * re[0] ** 2 / c["kappa_q"]) if "hedgehog" in tag else 0.0
    tmp = os.path.join(HERE, "parts", "_tmp_posthoc.npz")
    np.savez(tmp, q=z["q"], s=z["s"], re=re, te=te, kq=c["kappa_q"], a0c=c["a0_code"], gpar=c["gpar"], core=core, t=float(z["t"]), par=json.dumps({}))
    _, t, o = X.readout(tmp, [2.878, 5.755, 8.633]); os.remove(tmp)
    L.append(f"{tag}: stopped at t {float(z['t']):.2f} of 60; D(2,4,6 R_d) " + " ".join(f"{x['D']:+.4f}" for x in o)
             + "; retained R " + " ".join(f"{x['R']:.4f}" for x in o) + "; Newton " + " ".join(f"{r_['D_newton']:+.3f}" for r_ in c["readouts"]))
L.append("POST HOC, reported only: these runs are STALLED (A2/A3) and NOT EVALUABLE; a checkpoint is not a steady state. Adopts nothing.")
open(os.path.join(HERE, "xfi1_stalled_posthoc.out"), "w").write("\n".join(L) + "\n"); print("\n".join(L))
