#!/usr/bin/env python3
"""XFI1 run list (FROZEN_CRITERIA.md + AMENDMENTS.md A1): writes xfi1_runlist.txt, heaviest first. Adopts nothing."""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__)); C = json.load(open(os.path.join(HERE, "xfi1_cells.json")))
R = []
for f in ("canonical", "alt"):
    cells = C["cells"][f]
    idx = {(c["logM"], c["V_kms"]): i for i, c in enumerate(cells)}
    for i, c in enumerate(cells):
        R.append((c["gpar"], f"--foot {f} --cell {i} --start hedgehog --res coarse"))
    R.append((1e3, f"--foot {f} --cell {idx[(9.0, 150.0)]} --start hedgehog --res medium"))
    R.append((1e3, f"--foot {f} --cell {idx[(10.8, 600.0)]} --start hedgehog --res medium"))
    for lm in (8.5, 9.0, 9.5, 10.8):
        R.append((0, f"--foot {f} --cell {idx[(lm, 150.0)]} --start uniform --res coarse"))
        R.append((0, f"--foot {f} --cell {idx[(lm, 150.0)]} --start hedgehog --res coarse --nowind"))
        R.append((0, f"--foot {f} --cell {idx[(lm, 150.0)]} --start hedgehog --res coarse --noadvect"))
    R.append((0, f"--foot {f} --cell {idx[(9.0, 150.0)]} --start hedgehog --res coarse --nowind --nochargegrav"))
    R.append((0, f"--foot {f} --cell {idx[(9.0, 150.0)]} --start uniform --res coarse --nograv"))
R.sort(key=lambda t: -t[0])
open(os.path.join(HERE, "xfi1_runlist.txt"), "w").write("\n".join(r for _, r in R) + "\n"); print(len(R), "runs")
