#!/usr/bin/env python3
"""Checks this archive with nothing but Python 3 (no data, no network). python3 check.py
1. every file against SHA256SUMS; 2. every number of the paper against the stored outputs (ocln_check.py)."""
import hashlib, os, subprocess, sys
top = os.path.dirname(os.path.abspath(__file__)); want = dict(reversed(l.split("  ", 1)) for l in open(os.path.join(top, "SHA256SUMS")).read().splitlines())
bad = [p for p, h in want.items() if not os.path.exists(os.path.join(top, p)) or hashlib.sha256(open(os.path.join(top, p), "rb").read()).hexdigest() != h]; print(f"{len(want)} files listed, {len(bad)} missing or changed", *bad[:5])
r = subprocess.run([sys.executable, "-B", os.path.join(top, "closure_2026_12_25", "OCLN_star_clusters_paper", "ocln_check.py")], capture_output=True, text=True); L = r.stdout.splitlines(); print(f"the paper's numbers: {sum(l.startswith('ok') for l in L)} checks hold, {sum(l.startswith('WRONG') for l in L)} do not" + (r.stderr[-300:] if r.returncode else ""))
ok = not bad and r.returncode == 0; print("ALL IN ORDER" if ok else "NOT IN ORDER"); sys.exit(0 if ok else 1)
