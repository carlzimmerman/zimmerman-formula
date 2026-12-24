#!/usr/bin/env python3
"""WBM13: was any reading of made-up skies (val_*) taken before the last block of its skies (part_*) was written?   python3 -B wbm13_stamps.py"""
import glob, os
E = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../_external_data/wbm13"); bad = 0
for v in sorted(glob.glob(E + "/val_*.npz")):
    c = os.path.basename(v)[4:-4].split("_")[1]; p = glob.glob(E + "/part_%s_*.npz" % c); late = max(map(os.path.getmtime, p)) > os.path.getmtime(v); bad += late; print(os.path.basename(v), len(p), "blocks", "READ TOO EARLY" if late else "ok")
print("too early:", bad)
