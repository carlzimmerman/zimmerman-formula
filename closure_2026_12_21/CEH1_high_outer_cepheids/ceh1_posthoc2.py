#!/usr/bin/env python3
"""CEH1 POST HOC 2 (carries no word): what would close the 30-degree-wedge gap? The giants' density scale h_nu, or a common Cepheid distance factor.
  python3 -B ceh1_posthoc2.py CEP.csv BIAS.csv GIANTS.npz"""
import json, os, sys
os.environ["CEH1_MUTATE"] = "PH"
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ceh1.py")).read()
exec(compile(src.split("    Gp, vr, det = gap(g, T, detail=True)")[0], "ceh1.py", "exec")); LOG.clear(); R_ = {}
say("CEH1 POST HOC 2: what closes the gap at abs(az) < 30, 12-18 kpc. Information; carries no word.")
def wedge(T, hnu=3.0):
    d = [x for x in gap(g, T, hnu, detail=True)[2] if -30 <= x[0][1] < 30]; n = sum(x[1] for x in d)
    return sum(x[1] * (x[3] - x[4]) for x in d) / n, sum(x[1] * x[4] for x in d) / n, sum(x[1] * (x[4] - fb("canonical", x[0][0] + .5)) for x in d) / n, sum(x[1] * (x[4] - fb("alt", x[0][0] + .5)) for x in d) / n
for h_ in (3.0, 2.5, 2.0, 1.75, 1.5, 1.25):
    v = wedge(T, h_); R_[f"hnu {h_}"] = v; say(f"  h_nu {h_:.2f} kpc: gap {v[0]:+.1f}; giants {v[1]:.1f}, over form B s = 1 canonical {v[2]:+.1f}, alt {v[3]:+.1f}")
for k in (1.0, 0.96, 0.92, 0.88): v = wedge(cep_table(k=k)); R_[f"k {k}"] = v[0]; say(f"  Cepheid distances x {k:.2f} (h_nu 3): gap {v[0]:+.1f}")
json.dump(R_, open(os.path.join(HERE, "ceh1_posthoc2.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "ceh1_posthoc2.out"), "w").write("\n".join(LOG) + "\n")
