#!/usr/bin/env python3
"""ALL17 step 2: one curve on all six data rows with NWT33's own `rows` (its G13a harness included) and the group test of G11a. Brooks et al.'s votes are in the Milky Way row (DEPARTURES.md D1).
    nice -n 10 python3 -B all17_rows.py canonical|alt lens|mw|law     -> all17_rows_<foot>_<curve>.out / .json
lens: the curve that meets G11a and G10a, or, where no form does, the one with the least G11a; mw: the least G11a that keeps G12 off FAILS; law: no cold component in galaxies or clusters.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, time
from all17_lib import *
f, name = sys.argv[1:3]; T0 = time.time(); OUT = []; STEM = os.path.join(HERE, f"all17_rows_{f}_{name}")
def P(s=""): OUT.append(str(s)); print(s, flush=True)
form, why, q = pick(f, name); keep = (lambda M, r, k: 0.0) if q is None else keep_of(f, q)
W = L.mw(); W["pub"] = W["R"].published() + [json.load(open(os.path.join(L.REPO, "closure_2026_12_21", "SWP1_every_paper_since_gaia_dr4", f"swp1_brooks_cut{i}.json"))) for i in (1, 2, 3)]
P(f"ALL17 step 2 [{f}] curve {name}: {form or '-'} ({why})" + ("" if q is None else f"; s0 {q[0]:.3f} ks {q[1]:.3f} p0 {q[2]:.3f} kp {q[3]:.3f}"))
R = L.rows(keep, f); g = g11a(lens_model(f, keep)); assert abs(g["chi2"] - R["G11a"]["value"]) < 1e-6
P(L.show(R)); P(f"G11a groups (data / model, each within 2 sigma of 1): {show_g(g['groups'])}; worst {g['worst']:.2f} sigma; G11a {'met' if g['ok'] else 'NOT met'}")
P(f"Milky Way: {R['MW']['word']}; against: {R['MW']['against']}")
bad = [k for k in R["failed"] if k != "G11a"] + ([] if g["ok"] else ["G11a"]); P(f"rows not met of the six: {bad or 'none'}")
json.dump(dict(foot=f, curve=name, form=form, q=q, rows=R, G11a=g, not_met=bad), open(STEM + ".json", "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)); P(f"{time.time() - T0:.0f} s"); open(STEM + ".out", "w").write("\n".join(OUT) + "\n")
