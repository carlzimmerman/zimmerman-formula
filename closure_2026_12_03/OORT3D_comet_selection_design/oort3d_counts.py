#!/usr/bin/env python3
"""OORT3D counts (FROZEN_CRITERIA.md sections 1-2): rows, classes, eras, strata, H4 control size. Counts only.

Reads the CODE export through oort3d_lib.read_code_structure (no angles parsed) and the JPL table through OORT1's parser
and barycentric proxy (H4 rule). No V, no direction, no handle statistic. Usage: oort3d_counts.py > oort3d_counts.out
"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import oort3d_lib as L

rows, nraw, bad = L.read_code_structure()
sl = L.slots_from_rows(rows)
res = dict(code_rows_parsed=nraw, code_rows_unparsed=bad, after_fragment_rule=sl["n"],
           missing_year=int(sum(1 for r in rows if r["year"] is None)))
res["class"] = {c: int(np.sum(sl["cls"] == c)) for c in ("N", "O", "X")}
res["class_by_era2 (E1 <1998, E2 >=1998)"] = {c: [int(np.sum((sl["cls"] == c) & (sl["era"] == e))) for e in (0, 1)]
                                              for c in ("N", "O", "X")}
res["class_by_era3 (<1950, 1950-1997, >=1998)"] = {c: [int(np.sum((sl["cls"] == c) & (sl["era3"] == e))) for e in (0, 1, 2)]
                                                   for c in ("N", "O", "X")}
qb = L.qbin(sl["q"])
res["q_bins [0,1.5,3,5,inf) x era3"] = [[int(np.sum((qb == k) & (sl["era3"] == e))) for e in (0, 1, 2)] for k in range(4)]
res["strata (q bin x 3 + era3): comets, pool size"] = {str(int(s)): [int(np.sum(sl["strat"] == s)), len(sl["pools"][int(s)])]
                                                       for s in np.unique(sl["strat"])}
tau = sl["tau0"]
res["first_obs_offset_days_quantiles (arc1 - T; 0,10,25,50,75,90,100 %)"] = np.percentile(tau, [0, 10, 25, 50, 75, 90, 100]).round(1).tolist()
res["first_obs_after_perihelion"] = int(np.sum(tau > 0))
jo, n_info = L.jpl_old_slots(rows)
res["H4_jpl_old_not_in_code (proxy 1/a in [1e-3, 2.9e-2))"] = len(jo)
res["H4_info_jpl_old_not_in_code (proxy 1/a in [3e-4, 2.9e-2))"] = n_info
res["H4_union_control"] = res["class"]["O"] + len(jo)
res["H4_jpl_old_by_era2"] = [int(sum(1 for r in jo if r["year"] < 1998)), int(sum(1 for r in jo if r["year"] >= 1998))]
print(json.dumps(res, indent=1))
print("Counts only. No V, no direction, no handle statistic computed on any real comet.")
