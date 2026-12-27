#!/usr/bin/env python3
"""Checks this archive with nothing but Python 3 (no data, no network). python3 check.py
1. every file against SHA256SUMS; 2. the numbers of the paper against the stored outputs (tidn_check.py); 3. the readings with the right sign against those first made: no word may differ (TID4/compare.py)."""
import hashlib, os, subprocess, sys
top = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(top, "closure_2026_12_26"); want = dict(reversed(l.split("  ", 1)) for l in open(os.path.join(top, "SHA256SUMS")).read().splitlines())
bad = [p for p, h in want.items() if not os.path.exists(os.path.join(top, p)) or hashlib.sha256(open(os.path.join(top, p), "rb").read()).hexdigest() != h]; print(f"{len(want)} files listed, {len(bad)} missing or changed", *bad[:5])
run = lambda *p: subprocess.run([sys.executable, "-B", os.path.join(D, *p)], capture_output=True, text=True)
r = run("TIDN_star_cluster_stream_paper", "tidn_check.py"); L = r.stdout.splitlines(); print(f"the paper's numbers: {sum(l.startswith('ok') for l in L)} checks hold, {sum(l.startswith('WRONG') for l in L)} do not" + (r.stderr[-300:] if r.returncode else ""))
s = run("TID4_the_right_sign_in_the_squeeze", "compare.py"); print("the right sign: words that changed: " + s.stdout.rstrip().split(": ")[-1] + (s.stderr[-300:] if s.returncode else ""))
ok = not bad and r.returncode == 0 and s.returncode == 0; print("ALL IN ORDER" if ok else "NOT IN ORDER"); sys.exit(0 if ok else 1)
