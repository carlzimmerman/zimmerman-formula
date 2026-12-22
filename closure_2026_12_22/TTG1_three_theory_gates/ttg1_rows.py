#!/usr/bin/env python3
"""TTG1, the data rows with the cold amounts of Z2 (FROZEN_CRITERIA.md section 4, DEPARTURES.md D13): SPARC (G10a), KiDS lensing (G11a, both conditions), Milky Way (G12, with the votes of Brooks et al.), X-COP and groups, eROSITA (G13a).
    NWT33_DIR=<scratch mirror> python3 -B ttg1_rows.py <canonical|alt> <counted|lowest|best|samemass|least|law>   -> ttg1_rows_<foot>_<amount>.out, .json
Factors on the record's counted halos inside 0.25 Mpc, at 0.5, from 1 Mpc on, read off ttg1_box_score.json (canonical / alt; DEPARTURES.md D20):   counted = 1, 1, 1;   lowest = lowest medians round the same lump, 0.61, 0.94, 1 / 0.59, 0.91, 1;
best = best resolved box, mean over its lumps, 0.77, 0.98, 1 / 0.67, 0.98, 1;   samemass = at the same ordinary mass inside 0.5 Mpc, mean of the bins, 0.53, 0.53, 1 / 0.50, 0.50, 1;   least = the lowest of those bins, 0.32, 0.32, 1 / 0.30, 0.30, 1;   law = no cold part (known answer).
Graders: NWT33's, through ALL17's reviewed library, unchanged. Information only; adopts nothing; footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, json, time, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True; sys.path.insert(0, os.path.join(HERE, "../ALL17_one_candidate"))
import numpy as np
import all17_lib as A; L = A.L
f, name = sys.argv[1:3]; T0 = time.time(); OUT = []; TAB = {k: v[f == "alt"] for k, v in {"counted": ((1, 1, 1),) * 2, "lowest": ((0.61, 0.94, 1), (0.59, 0.91, 1)), "best": ((0.77, 0.98, 1), (0.67, 0.98, 1)), "samemass": ((0.53, 0.53, 1), (0.50, 0.50, 1)), "least": ((0.32, 0.32, 1), (0.30, 0.30, 1)), "law": ((0, 0, 0),) * 2}.items()}
def P(s=""): OUT.append(str(s)); print(s, flush=True)
lr = np.log([250.0, 500.0, 1000.0])
def keep(M200, r, kind): return np.interp(np.log(np.maximum(r, 1e-9)), lr, TAB[name]) * np.ones(np.broadcast(M200, r).shape)
W = L.mw(); W["pub"] = W["R"].published() + [json.load(open(os.path.join(L.REPO, "closure_2026_12_21", "SWP1_every_paper_since_gaia_dr4", f"swp1_brooks_cut{i}.json"))) for i in (1, 2, 3)]
R = L.rows(keep, f); g = A.g11a(A.lens_model(f, keep)); assert abs(g["chi2"] - R["G11a"]["value"]) < 1e-6
P(f"TTG1 rows [{f}] amount {name}: factor on the counted cold mass {TAB[name][0]} inside 0.25 Mpc, {TAB[name][1]} at 0.5, {TAB[name][2]} from 1 Mpc on. Information only; kappa = 1/2 FITTED"); P(L.show(R)); P(f"G11a groups (data over model, each within 2 errors of 1): {A.show_g(g['groups'])}; worst {g['worst']:.2f} errors; G11a {'met' if g['ok'] else 'NOT met'}")
P(f"Milky Way: {R['MW']['word']}; V(8.1), V(20) of the five models {', '.join(f'{a:.0f}/{b:.0f}' for a, b in R['MW']['V'])}; against: {R['MW']['against']}"); bad = [k for k in R["failed"] if k != "G11a"] + ([] if g["ok"] else ["G11a"]); P(f"rows not met of the six: {bad or 'none'}")
json.dump(dict(foot=f, amount=name, rows=R, G11a=g, not_met=bad), open(os.path.join(HERE, f"ttg1_rows_{f}_{name}.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)); print(f"{time.time() - T0:.0f} s", flush=True); open(os.path.join(HERE, f"ttg1_rows_{f}_{name}.out"), "w").write("\n".join(OUT) + "\n")
