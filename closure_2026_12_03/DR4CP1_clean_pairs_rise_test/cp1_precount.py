#!/usr/bin/env python3
"""DR4CP1 pre-count (NON-VELOCITY ONLY, run before the criteria were frozen): cell edges, merged cells and pair counts in the
close (0.3-2 kAU) and mid (2-30 kAU) pools per cell, and the clean set's counts, for samples U and V.  No velocity, vtilde,
r_b or Delta is formed here (the catalogue's v_perp column is never read into any array).
  CP1_SCR=<scratch> caffeinate -i nice -n 17 python3 -I -B cp1_precount.py
"""
import sys
sys.dont_write_bytecode = True
import json, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cp1_common as K  # noqa: E402
sys.path.pop(0)

out, lines = {}, []
P = lambda s="": (print(s, flush=True), lines.append(s))
P("DR4CP1 pre-count, non-velocity columns only. kappa = 1/2 and 5.41 FITTED; adopts nothing.")
for smp in ("U", "V"):
    c, star, ex = K.load_nonvel(smp)
    s = c["sep_kAU"]
    lab, names, edges, cnts = K.cells_of(ex, s)
    cm = K.clean_mask(ex, s)
    close = (s >= 0.3) & (s < 2.0); mid = (s >= 2.0) & (s < 30.0)
    P(f"sample {smp}: {ex['n']:,d} pairs; RUWE_max tercile edges {edges['ruwe'][0]:.4f} {edges['ruwe'][1]:.4f}; fainter-G tercile edges "
      f"{edges['gfaint'][0]:.3f} {edges['gfaint'][1]:.3f}; Q2 pass (both stars) {ex['q2_pass'].mean():.3f}; tables sha {ex['tables_sha'][:16]}")
    for i, (nm, (nc, nmid)) in enumerate(zip(names, cnts)):
        P(f"  cell {i} {nm:22s} close {nc:5d}  mid {nmid:5d}")
    per_bin = [int(((s >= lo) & (s < hi) & cm).sum()) for lo, hi in zip(K.EDGES[:-1], K.EDGES[1:])]
    P(f"  clean set: close {int((cm & close).sum())}, mid {int((cm & mid).sum())}; per bin {per_bin}")
    P(f"  clean-set filters alone (0.3-30 kAU): theta > 4 {int(((ex['theta'] > 4) & (close | mid)).sum())}, Q2 pass {int((ex['q2_pass'] & (close | mid)).sum())}")
    out[smp] = dict(n=ex["n"], edges=edges, cells=names, counts=cnts, clean_close=int((cm & close).sum()), clean_mid=int((cm & mid).sum()),
                    clean_per_bin=per_bin, q2_pass_frac=float(ex["q2_pass"].mean()), tables_sha256=ex["tables_sha"])
json.dump(out, open(os.path.join(K.HERE, "cp1_precount.json"), "w"), indent=1)
open(os.path.join(K.HERE, "cp1_precount.out"), "w").write("\n".join(lines) + "\n")
