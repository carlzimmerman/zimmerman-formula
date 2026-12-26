#!/usr/bin/env python3
"""Checks this archive with nothing but Python 3 (no data, no network). python3 check.py
1. every file against SHA256SUMS; 2. the numbers of the paper against the stored outputs (cirn_check.py); 3. the three main numbers counted again from the tables of galaxies (cirn_recount.py)."""
import hashlib, os, subprocess, sys
top = os.path.dirname(os.path.abspath(__file__)); want = dict(reversed(l.split("  ", 1)) for l in open(os.path.join(top, "SHA256SUMS")).read().splitlines())
bad = [p for p, h in want.items() if not os.path.exists(os.path.join(top, p)) or hashlib.sha256(open(os.path.join(top, p), "rb").read()).hexdigest() != h]; print(f"{len(want)} files listed, {len(bad)} missing or changed", *bad[:5]); ok = not bad
for f, what in (("cirn_check.py", "the paper's numbers"), ("cirn_recount.py", "the count from the tables")):
    r = subprocess.run([sys.executable, "-B", os.path.join(top, "closure_2026_12_26", "CIRN_satellite_pairs_paper", f)], capture_output=True, text=True); L = r.stdout.splitlines(); print(f"{what}: {sum(l.startswith('ok') for l in L)} checks hold, {sum(l.startswith('WRONG') for l in L)} do not" + (r.stderr[-300:] if r.returncode else "")); ok = ok and r.returncode == 0
print("ALL IN ORDER" if ok else "NOT IN ORDER"); sys.exit(0 if ok else 1)
