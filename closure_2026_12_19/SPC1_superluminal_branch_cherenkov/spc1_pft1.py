#!/usr/bin/env python3
"""SPC1 S5 helper: run PFT1's committed pft1_frame.py at another eta (and, for SPC1 M3, alpha = 1e-2).

Exactly the string rebindings of CHARTER_ADDENDUM_A1.md sec. 2, each asserted to occur once; outputs go to this folder.
  python3 -B spc1_pft1.py --eta 0.99 [--alpha]
Exit code is PFT1's own (0 iff its five checks pass and it is not a mutation run).
"""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PF = os.path.join(ROOT, "closure_2026_12_19", "PFT1_preferred_frame_tests", "pft1_frame.py")
eta = sys.argv[sys.argv.index("--eta") + 1]
alpha = "--alpha" in sys.argv
tag = f"spc1_pft1_eta{eta}" + ("_MUTATE_M3" if alpha else "")
src = open(PF).read()
reps = [('ETAF = mp.mpf("1.25")', f'ETAF = mp.mpf("{eta}")'),
        ('OUTF = os.path.join(HERE, f"pft1_frame{TAG}.out")', f'OUTF = {os.path.join(HERE, tag + ".out")!r}'),
        ('JSONF = os.path.join(HERE, f"pft1_results{TAG}.json")', f'JSONF = {os.path.join(HERE, tag + ".json")!r}')]
if alpha:
    reps.append(('ALPHA = mp.mpf("1e-2") if MUT == "M1" else mp.mpf(0)', 'ALPHA = mp.mpf("1e-2")'))
for a, b in reps:
    assert src.count(a) == 1, a
    src = src.replace(a, b)
sys.argv = [PF]
exec(compile(src, PF, "exec"), {"__name__": "__main__", "__file__": PF})
