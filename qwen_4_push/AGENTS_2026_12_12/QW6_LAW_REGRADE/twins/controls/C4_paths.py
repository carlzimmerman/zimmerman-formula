#!/usr/bin/env python3
"""C4 — no absolute repo path in any committed output (control, must PASS)."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(os.path.dirname(HERE))
BAD = ("/Users/", "/home/", "/workspace/", "C:\\Users\\")
bad = []
for root, dirs, files in os.walk(LANE):
    if "_scratch" in root or "__pycache__" in root:
        continue
    for fn in files:
        if not fn.endswith((".md", ".json", ".out", ".txt", ".csv")):
            continue
        p = os.path.join(root, fn)
        txt = open(p, encoding="utf-8", errors="ignore").read()
        for b in BAD:
            if b in txt:
                bad.append((os.path.relpath(p, LANE), b))
print("C4 absolute-path hits:", bad[:10], f"({len(bad)} total)")
print("CONTROL PASS" if not bad else "CONTROL FAIL")
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(0 if not bad else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
