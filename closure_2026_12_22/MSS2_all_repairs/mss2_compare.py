#!/usr/bin/env python3
"""MSS2 step 4 (FROZEN_CRITERIA.md): the eight words before (MSS1, masses only) and after all repairs, with the rows that change a word. python3 -W ignore -B mss2_compare.py -> mss2_compare.out, .json, repaired/. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, json, shutil, glob; sys.dont_write_bytecode = True; import numpy as np
from mss2_build import REPO, SR, C22, LANES, HERE
RB, LV, KN = LANES; O = []; FT = ("canonical", "alt"); D = os.path.join(HERE, "repaired"); os.makedirs(D, exist_ok=True); OLD = os.path.join(REPO, C22, "MSS1_one_mass_scale", "corrected")
def P(s=""): print(s, flush=True); O.append(s)
for l, fs in ((RB, ("rbs1.out", "rbs1.json", "rbs1_controls.out")), (LV, ("lvm1_light.out", "lvm1_motion.out", "lvm1_controls.out", "lvm1_real.out", "lvm1_real.json")), (KN, ("knd1_prep.out", "knd1_checks.out", "knd1_weigh_check.out", "knd1_real.out", "knd1_real.json"))):
    for f in fs: shutil.copy(os.path.join(SR, C22, l, f), D)
J = lambda d, f: json.load(open(os.path.join(d, f))); V = {}; rg = lambda v: f"{v[0]:.2f} [{v[1]:.2f}, {v[4]:.2f}]"; pm = lambda v: f"{v[0]:.2f} +- {v[1]:.2f}"; ch = lambda a, b: f"{b}: " + ("same word" if a == b else f"CHANGED, was {a}")
P("MSS2: MSS1's words (masses repaired) -> all repairs. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing")
a, b = J(OLD, "rbs1.json"), J(D, "rbs1.json"); P(f"\nRBS1, hosts red / blue {a['main']['hosts']} -> {b['main']['hosts']}, pairs {a['main']['pairs']} -> {b['main']['pairs']}")
for f in FT:
    x, y = a["main"][f], b["main"][f]; V[f"RBS1 {f}"] = [x["word"], y["word"]]; P(f"[{f}] {ch(x['word'], y['word'])}. X {rg(x['X'])} -> {rg(y['X'])}; N red {rg(x['N_red'])} -> {rg(y['N_red'])}, blue {rg(x['N_blue'])} -> {rg(y['N_blue'])}")
    fr = [r["name"] for r in b["stress"] if r["w"] and r[f]["word"].split(",")[0] != y["word"].split(",")[0]]; P(f"   rows that change it: {'; '.join(fr) or 'none'}"); [P(f"   {r['name']:34s} X {rg(r[f]['X'])}, N {r[f]['N_red'][0]:.2f} / {r[f]['N_blue'][0]:.2f} {r[f]['word']}{'' if r['w'] else '  (not counted)'}") for r in b["stress"][6:8] + b["stress"][16:]]
a, b = J(OLD, "knd1_real.json"), J(D, "knd1_real.json"); P("\nKND1"); ex = lambda v: f"{np.exp(v[0]):.2f}"
for f in FT:
    x, y = a[f], b[f]; V[f"KND1 word 1 {f}"] = [x["word1"], y["word1"]]; V[f"KND1 word 2 {f}"] = [x["word2"], y["word2"]]; P(f"[{f}] word 1 {ch(x['word1'], y['word1'])}. X0 {ex(x['X0'])} -> {ex(y['X0'])}; X_S {ex(x['XS'])} -> {ex(y['XS'])} (ln {y['XS'][0]:+.2f} +- {y['XS'][1]:.2f}); rows that change it: {'; '.join(y['fragile1']) or 'none'}"); P(f"[{f}] word 2 {ch(x['word2'], y['word2'])}. weighed inside red {pm(y['W']['red'])}, blue {pm(y['W']['blue'])} (was {x['W']['red'][0]:.2f}, {x['W']['blue'][0]:.2f}); left for gas red {pm(x['R_red'])} -> {pm(y['R_red'])}, blue {pm(x['R_blue'])} -> {pm(y['R_blue'])}; rows that change it: {'; '.join(y['fragile2']) or 'none'}")
    for n in list(y["rows"])[-5:]: v = y["rows"][n]; P(f"   word 1, {n}: X0 {v[0]:.2f}, X_S {v[1]:.2f} -> {v[3]}")
    for n in list(y["rows2"])[-4:]: v = y["rows2"][n]; P(f"   word 2, {n}: left red {v[0]:.2f} +- {v[1]:.2f}, blue {v[2]:.2f} +- {v[3]:.2f} -> {v[4]}")
a, b = J(OLD, "lvm1_real_new_60.json"), J(D, "lvm1_real.json"); P("\nLVM1")
for f in FT:
    x, y = a[f], b[f]; V[f"LVM1 {f}"] = [x["word"], y["word"]]; P(f"[{f}] {ch(x['word'], y['word'])}. f {pm(x['f'])} -> {pm(y['f'])}; red {y['red'][0]:.2f} +- {np.hypot(*y['red'][1:3]):.2f}, blue {y['blue'][0]:.2f} +- {np.hypot(*y['blue'][1:3]):.2f}; rows that change it: {'; '.join(y['fragile']) or 'none'}")
    for n in ("lone by the old rule", "index label for every host", "flag 0 hosts only"): v = y["stress"][n]; P(f"   {n}: f {pm(v)} {v[2]}")
    for n in ("catalogue's label for flag -1", "lone: none within 1.0 dex", "hosts only heaviest within 1 Mpc"): P(f"   {n}: f {pm(y[n])}  (not counted)")
json.dump(V, open(os.path.join(HERE, "mss2_compare.json"), "w"), indent=1); open(os.path.join(HERE, "mss2_compare.out"), "w").write("\n".join(O) + "\n")
