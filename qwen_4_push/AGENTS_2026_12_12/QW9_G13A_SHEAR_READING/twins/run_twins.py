#!/usr/bin/env python3
"""TWIN runner for QW9_G13A_SHEAR_READING.

Runs every twin in this folder. Each twin asserts a FALSE claim against the lane's committed artifacts
and must exit 1 (fail on content). A twin that exits 0 means the frozen criteria are wrong: this runner
then exits 1 and the lane word is not claimed.

Writes twins.out. kappa = 1/2, 5.41 and L* FITTED; adopts nothing; changes no gate word.
"""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)


def main():
    twins = sorted(f for f in os.listdir(HERE) if f.startswith("T") and f.endswith(".py"))
    L, ok, nfail = ["QW9_G13A_SHEAR_READING: twins (each must FAIL on content, exit 1)"], True, 0
    for t in twins:
        p = subprocess.run([sys.executable, "-B", os.path.join(HERE, t)],
                           capture_output=True, text=True, cwd=LANE)
        good = p.returncode != 0
        ok &= good
        nfail += 1 if good else 0
        L.append("  %-42s exit %d  %s" % (t, p.returncode, "FAIL-ON-CONTENT (ok)" if good else "PASSED (CRITERIA WRONG)"))
        for line in (p.stdout.strip().splitlines() if p.stdout.strip() else []):
            L.append("      " + line)
        if p.returncode == 2 or "Traceback" in p.stderr:
            L.append("      STDERR: " + p.stderr.strip().splitlines()[-1][:200])
    L.append("TWINS %s (%d twins, %d fail on content)" % ("OK" if ok else "BROKEN", len(twins), nfail))
    out = "\n".join(L) + "\n"
    open(os.path.join(LANE, "twins.out"), "w").write(out)
    print(out)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
