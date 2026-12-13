#!/usr/bin/env python3
"""QW5_TWO_LENGTH twins and controls runner: every twin must exit 1 on content, every
control must exit 0.  A twin that exits 0 or a control that exits 1 is a criteria error.
Run:  python3 -B two_length_twins.py > two_length_twins.out
"""
import sys, os, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))

def run(path):
    r = subprocess.run([sys.executable, "-B", path], capture_output=True, text=True)
    return r.returncode, r.stdout

def main():
    ok = True
    print("=" * 90)
    print("QW5_TWO_LENGTH twins (must exit 1 on content) and controls (must exit 0)")
    print("=" * 90)
    for name in ("T1", "T2", "T3", "T4", "T5"):
        rc, out = run(os.path.join(HERE, "twins", name + ".py"))
        last = [l for l in out.splitlines() if l.startswith(name + ":") or l.startswith(name + " claim")]
        caught = (rc == 1)
        ok = ok and caught
        print("  TWIN %s  exit %d  %s | %s" % (name, rc, "CAUGHT" if caught else "NOT CAUGHT (criteria error)",
                                               " / ".join(last[-2:])))
    for name in ("C1", "C2", "C3", "C4", "C5"):
        rc, out = run(os.path.join(HERE, "twins", "controls", name + ".py"))
        last = [l for l in out.splitlines() if l.startswith("C" + name[1] + ":") or "PASS" in l and l.strip().startswith("C")]
        passed = (rc == 0)
        ok = ok and passed
        print("  CONTROL %s  exit %d  %s | %s" % (name, rc, "PASS" if passed else "FAIL (criteria error)",
                                                  last[-1] if last else ""))
    print("")
    print("twins/controls: %s" % ("ALL AS REQUIRED" if ok else "ERROR"))
    import two_length_common as TL
    print(TL.TERMINATION)
    return 0 if ok else 1

if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
