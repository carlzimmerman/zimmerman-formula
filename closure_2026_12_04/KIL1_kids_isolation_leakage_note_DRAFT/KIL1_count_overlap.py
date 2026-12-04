#!/usr/bin/env python3
"""KIL1: one count for this note, NOT a lane number (DEPARTURES D7). The overlap of the host-free mask with CFG96's f20 /
f30 flags, all indexed over the 181,477 W10 lenses. Read-only; seconds.

  caffeinate -i nice -n 17 python3 -I -B closure_2026_12_04/KIL1_kids_isolation_leakage_note_DRAFT/KIL1_count_overlap.py

HF is built exactly as ksy1.py line 38 builds it: hostfree.npz["dmin"] >= 230.0.
DRAFT, NOT PUBLISHED. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import hashlib, json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
HFF = "closure_2026_11_19/LTP1_late_type_lensing_prediction/evidence/hostfree.npz"
ISO = "real_research/data/lensing_rar/cfg96_isoflags.npz"
hf = np.load(os.path.join(ROOT, HFF))["dmin"] >= 230.0
fl = np.load(os.path.join(ROOT, ISO))
f20, f30 = fl["f20"], fl["f30"]
assert hf.shape == f20.shape == f30.shape == (181477,)
out = {"label": "counted for this note, not a lane number",
       "n_W10": int(hf.size), "n_HF": int(hf.sum()), "n_f20": int(f20.sum()), "n_f30": int(f30.sum()),
       "HF_and_f30": int((hf & f30).sum()), "HF_not_f30": int((hf & ~f30).sum()),
       "HF_and_f20": int((hf & f20).sum()), "HF_not_f20": int((hf & ~f20).sum()),
       "f30_subset_of_f20": bool(not (f30 & ~f20).any()),
       "inputs_sha256": {p: hashlib.sha256(open(os.path.join(ROOT, p), "rb").read()).hexdigest() for p in (HFF, ISO)},
       "inputs_note": f"{ISO} is git-ignored staged data (not tracked); {HFF} is tracked"}
json.dump(out, open(os.path.join(HERE, "KIL1_count_overlap.json"), "w"), indent=1)
print(json.dumps(out, indent=1))
