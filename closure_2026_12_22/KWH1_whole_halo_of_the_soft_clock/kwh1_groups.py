"""KWH1, after the words, no vote: the same clock on galaxy groups. Uses OPR7's group gate unchanged (opr7_groups.py, itself QX5's gate as in MK1 row 4), at KWH1's own settings. Charge at rest at each group's measured depth; positive = the clock pulls too little, negative = too much; the line is 0.05 dex.
python3 -B kwh1_groups.py -> kwh1_groups.out"""
import os, sys, glob; HD_ = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, glob.glob(os.path.join(HD_, "..", "OPR7_*"))[0]); import numpy as np, opr7_groups as O
LG = []
def P(s): print(s, flush=True); LG.append(s)
v = O.gate(1e-6, None, O.A0["canonical"]); assert abs(v[0] - .196) < 2e-3 and abs(v[1] - .359) < 2e-3; P("known answer: MK1's bracket without charge comes back, %+.3f to %+.3f" % v[:2])
P(f"{len(O.GR)} groups; log10(measured/model), stars equal to gas to no stars")
for f, a0 in O.A0.items():
    for th in (.5, .8, .95):
        fine = [m for m in np.geomspace(.5, 20, 400) if O.gate(m, th, a0)[2]]; P(f"{f} theta {th:g}: " + "; ".join("mu %g: %+.2f to %+.2f %s" % (m, *O.gate(m, th, a0)[:2], "meets" if O.gate(m, th, a0)[2] else "misses") for m in (2, 3.5, 5, 6.3, 8)) + (f"; meets from {min(fine):.2f} to {max(fine):.2f} per Mpc" if fine else "; meets nowhere"))
P("Termination line: KWH1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(HD_, "kwh1_groups.out"), "w").write("\n".join(LG) + "\n")
