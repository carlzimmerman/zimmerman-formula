#!/usr/bin/env python3
"""CONTROL runner for QW9_G13A_SHEAR_READING.

Three controls over the primary results file; each must PASS (se_check.py exit 0) because none of them
changes content:

  C1 byte copy          the results JSON copied byte for byte
  C2 no-op re-save      json load -> json dump, same content
  C3 key re-ordering    same content, different key order (sort_keys=False vs True)

A control that fails is printed and the lane word is not claimed.
Writes controls.out. kappa = 1/2, 5.41 and L* FITTED; adopts nothing; changes no gate word.
"""
import json
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
PRIMARY = os.path.join(LANE, "QW9_G13A_SHEAR_READING_results.json")


def main():
    os.makedirs(os.path.join(HERE, "C1_bytecopy"), exist_ok=True)
    os.makedirs(os.path.join(HERE, "C2_noop"), exist_ok=True)
    os.makedirs(os.path.join(HERE, "C3_reorder"), exist_ok=True)
    c1 = os.path.join(HERE, "C1_bytecopy", "results.json")
    shutil.copyfile(PRIMARY, c1)
    J = json.load(open(PRIMARY))
    json.dump(J, open(os.path.join(HERE, "C2_noop", "results.json"), "w"), indent=1, sort_keys=True)
    json.dump(J, open(os.path.join(HERE, "C3_reorder", "results.json"), "w"), indent=1, sort_keys=False)
    L, ok = ["QW9_G13A_SHEAR_READING: controls over the primary results file (each must PASS)"], True
    for cid, p in (("C1 byte copy", c1),
                   ("C2 no-op re-save", os.path.join(HERE, "C2_noop", "results.json")),
                   ("C3 key re-ordering", os.path.join(HERE, "C3_reorder", "results.json"))):
        r = subprocess.run([sys.executable, "-B", os.path.join(LANE, "se_check.py"), p],
                           capture_output=True, text=True, cwd=LANE)
        good = r.returncode == 0
        ok &= good
        L.append("  %-20s se_check exit %d  %s" % (cid, r.returncode, "PASS" if good else "FAIL"))
        for line in r.stdout.strip().splitlines():
            L.append("      " + line)
    L.append("CONTROLS %s" % ("PASS" if ok else "FAIL"))
    out = "\n".join(L) + "\n"
    open(os.path.join(LANE, "controls.out"), "w").write(out)
    print(out)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
