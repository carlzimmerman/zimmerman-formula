#!/usr/bin/env python3
"""KGD1 rows D1-D5 (FROZEN_CRITERIA.md section 3): RGD1's committed `rgd1_rb2.py --run ON` text, exec'd read-only with
only (i) its A0 line scaled by kappa/0.5 (both footings; KGD1_MUTATE=1: by (kappa/0.5)^2) and (ii) its output folder moved
to this lane's dwarf_runs/k<kappa>/, and (iii) for kappa != 1/2 only, KA1, KA3 and KA4 dropped from its known-answer stop
(DEPARTURES.md D1, D4). RGD1's files are not edited.
    python3 -I -B kgd1_dwarf_run.py <kappa>
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../.."))
k = float(sys.argv[1]); MUT = os.environ.get("KGD1_MUTATE", "0") == "1"
fac = (k / 0.5) ** 2 if MUT else k / 0.5
out = os.path.join(HERE, "dwarf_runs" + ("_MUTATE" if MUT else ""), f"k{k:.6f}"); os.makedirs(out, exist_ok=True)
P = os.path.join(REPO, "closure_2026_11_29", "RGD1_dwarf_rows_adopted_rule", "rgd1_rb2.py"); s = open(P).read()
a = 'A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}'; b = 'OUTD = os.path.join(HERE, "runs")'
c = 'KA_OK = all(CHK[k]["ok"] for k in ("KA1", "KA2", "KA3", "KA4", "KA5", "KA6"))'
assert s.count(a) == 1 and s.count(b) == 1 and s.count(c) == 1
if fac != 1.0:   # DEPARTURES.md D1/D4: KA1, KA3, KA4 compare with tables made at the record a0 and cannot hold at another a0
    s = s.replace(c, 'KA_OK = all(CHK[k]["ok"] for k in ("KA2", "KA5", "KA6"))')
s = s.replace(a, f'A0 = {{"canonical": 9.3603e-11 * {fac!r}, "alt": 1.1312e-10 * {fac!r}}}').replace(b, f"OUTD = {out!r}")
sys.argv = [P, "--run", "ON"]
exec(compile(s, P, "exec"), {"__file__": P, "__name__": "__main__"})
