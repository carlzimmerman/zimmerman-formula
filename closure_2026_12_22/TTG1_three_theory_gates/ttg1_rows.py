#!/usr/bin/env python3
"""TTG1, the data rows with the cold amounts of Z2 (FROZEN_CRITERIA.md section 4, DEPARTURES.md D13): SPARC (G10a), KiDS lensing (G11a, both conditions), Milky Way (G12, with the votes of Brooks et al.), X-COP and groups, eROSITA (G13a).
    NWT33_DIR=<scratch mirror> python3 -B ttg1_rows.py <canonical|alt> <counted|lowest|best|samemass|law>   -> ttg1_rows_<foot>_<amount>.out, .json
counted  = the record's counted halos, no factor;   lowest = x 0.77 inside 0.25 Mpc, 0.96 at 0.5, 1 beyond 1 Mpc (lowest medians round the same lump);   best = x 0.90, 1, 1 (best resolved box);
samemass = x 0.55 out to 0.5 Mpc, 1 beyond 1 Mpc (at the same ordinary mass inside 0.5 Mpc, where the law has drawn more ordinary matter in);   law = no cold part (known answer).
Graders: NWT33's, through ALL17's reviewed library, unchanged. Information only; adopts nothing; footings never pooled. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, json, time, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True; sys.path.insert(0, os.path.join(HERE, "../ALL17_one_candidate"))
import numpy as np
import all17_lib as A; L = A.L
f, name = sys.argv[1:3]; T0 = time.time(); OUT = []; TAB = {"counted": (1, 1, 1), "lowest": (0.77, 0.96, 1), "best": (0.90, 1, 1), "samemass": (0.55, 0.55, 1), "law": (0, 0, 0)}
def P(s=""): OUT.append(str(s)); print(s, flush=True)
lr = np.log([250.0, 500.0, 1000.0])
def keep(M200, r, kind): return np.interp(np.log(np.maximum(r, 1e-9)), lr, TAB[name]) * np.ones(np.broadcast(M200, r).shape)
W = L.mw(); W["pub"] = W["R"].published() + [json.load(open(os.path.join(L.REPO, "closure_2026_12_21", "SWP1_every_paper_since_gaia_dr4", f"swp1_brooks_cut{i}.json"))) for i in (1, 2, 3)]
R = L.rows(keep, f); g = A.g11a(A.lens_model(f, keep)); assert abs(g["chi2"] - R["G11a"]["value"]) < 1e-6
P(f"TTG1 rows [{f}] amount {name}: factor on the counted cold mass {TAB[name][0]} inside 0.25 Mpc, {TAB[name][1]} at 0.5, {TAB[name][2]} from 1 Mpc on. Information only; kappa = 1/2 FITTED"); P(L.show(R)); P(f"G11a groups (data over model, each within 2 errors of 1): {A.show_g(g['groups'])}; worst {g['worst']:.2f} errors; G11a {'met' if g['ok'] else 'NOT met'}")
P(f"Milky Way: {R['MW']['word']}; V(8.1), V(20) of the five models {', '.join(f'{a:.0f}/{b:.0f}' for a, b in R['MW']['V'])}; against: {R['MW']['against']}"); bad = [k for k in R["failed"] if k != "G11a"] + ([] if g["ok"] else ["G11a"]); P(f"rows not met of the six: {bad or 'none'}")
json.dump(dict(foot=f, amount=name, rows=R, G11a=g, not_met=bad), open(os.path.join(HERE, f"ttg1_rows_{f}_{name}.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)); print(f"{time.time() - T0:.0f} s", flush=True); open(os.path.join(HERE, f"ttg1_rows_{f}_{name}.out"), "w").write("\n".join(OUT) + "\n")
