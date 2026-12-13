#!/usr/bin/env python3
"""QW5_WALLOFF2 / twins/controls/C1_null_repro.py — control C1: the engine IS the device.

Runs the frozen null arm `B` (device wall `max(1.2 sqrt(Gm/a0), 0.3)`, ECORR on)
at `log M_b = 9` for both footings through this lane's insertion engine and
compares it column-by-column with the stored QW5_WALLOFF `B` run (read-only).
Every column and row must agree bit-for-bit (max relative deviation <= 1e-6;
expected exactly 0.0).

    python3 -B twins/controls/C1_null_repro.py

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json
import os
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.abspath(os.path.join(HERE, "..", ".."))
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
OLD = os.path.join(REPO, "qwen_4_push", "AGENTS_2026_12_12", "QW5_WALLOFF", "_scratch")
NEW = os.path.join(LANE, "_scratch")
TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")

ok = True
lines = []
for ft in ("canonical", "alt"):
    po = os.path.join(OLD, f"run_B_{ft}_M9.json")
    pn = os.path.join(NEW, f"run_B_{ft}_M9.json")
    if not (os.path.exists(po) and os.path.exists(pn)):
        print(f"[C1 {ft}] MISSING stored or new run -> FAIL")
        ok = False
        continue
    a = json.load(open(po)); b = json.load(open(pn))
    ca, cb = a["series_cols"], b["series_cols"]
    same_cols = ca == cb
    Sa = np.array(a["series"], float); Sb = np.array(b["series"], float)
    same_shape = Sa.shape == Sb.shape
    if not (same_cols and same_shape):
        print(f"[C1 {ft}] columns equal {same_cols}, shapes {Sa.shape} vs {Sb.shape} -> FAIL")
        ok = False
        continue
    den = np.maximum(np.abs(Sa), 1e-300)
    dev = np.abs(Sb - Sa) / den
    nan_a, nan_b = np.isnan(Sa), np.isnan(Sb)
    nan_same = np.array_equal(nan_a, nan_b)
    dev = np.where(np.isnan(dev), 0.0, dev)
    mx = float(dev.max())
    good = (mx <= 1e-6) and nan_same
    ok &= good
    msg = (f"[C1 {ft}] {Sa.shape[0]} rows x {len(ca)} columns; max relative deviation {mx:.3e}; "
           f"NaN positions identical {nan_same}; steps {a['steps']} vs {b['steps']}; stop {a['meta'].get('stop')} vs "
           f"{b['meta'].get('stop')} -> {'PASS' if good else 'FAIL'}")
    print(msg)
    lines.append(msg)
print(f"C1 ALL PASS = {bool(ok)}")
print(TERM)
open(os.path.join(HERE, "C1_null_repro.out"), "w").write(
    "QW5_WALLOFF2 control C1 — the engine reproduces the stored frozen null arm bit-for-bit\n\n"
    + "\n".join(lines) + "\n" + TERM + "\n")
sys.exit(0 if ok else 1)
