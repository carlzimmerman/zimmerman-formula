#!/usr/bin/env python3
"""QW10_G13A_THEORY house-rule stamp: every committed deliverable ends with the wave's termination
line, verbatim, on one line. Idempotent: it appends only where the line is absent, and it never
touches a number.
    python3 qw10_stamp.py
kappa = 1/2 and X FITTED; adopts nothing; changes no gate word.
"""
import os, json, glob
HERE = os.path.dirname(os.path.abspath(__file__))
TERM = "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
for p in sorted(glob.glob(os.path.join(HERE, "*.out")) + glob.glob(os.path.join(HERE, "twins", "*.out")) + glob.glob(os.path.join(HERE, "controls", "*.out"))):
    t = open(p).read().rstrip("\n")
    if not t.endswith(TERM):
        open(p, "w").write(t + "\n" + TERM + "\n"); print("stamped", os.path.basename(p))
for p in sorted(glob.glob(os.path.join(HERE, "*.json")) + glob.glob(os.path.join(HERE, "twins", "*.json")) + glob.glob(os.path.join(HERE, "controls", "*.json"))):
    try: J = json.load(open(p))
    except Exception: continue
    if isinstance(J, dict) and J.get("termination") != TERM:
        J["termination"] = TERM
        json.dump(J, open(p, "w"), indent=1, default=float); print("stamped", os.path.basename(p))
for p in sorted(glob.glob(os.path.join(HERE, "*.py"))):
    t = open(p).read().rstrip("\n")
    if not t.endswith("# " + TERM):
        open(p, "w").write(t + "\n# " + TERM + "\n"); print("stamped", os.path.basename(p))
print("done")
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
