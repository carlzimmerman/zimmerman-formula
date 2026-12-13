#!/usr/bin/env python3
"""QW5_TWO_LENGTH independent check: reload the committed results JSON, recompute from
the record inputs, compare deep-equal, check determinism, and re-run the full check battery.
Run:  python3 -B two_length_check.py > two_length_check.out   (exit 0 iff all PASS)
"""
import sys, os, json, hashlib
import two_length_common as TL

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, "QW5_TWO_LENGTH_results.json")
    if not os.path.exists(path):
        print("MISSING results JSON; run two_length.py first"); return 1
    on_disk = json.load(open(path))
    fresh = TL.compute()
    fresh.pop("checks", None)
    # deep compare (JSON round trip normalises tuples to lists)
    a = json.loads(json.dumps(on_disk, sort_keys=True))
    b = json.loads(json.dumps(fresh, sort_keys=True))
    ok = True
    if a != b:
        ok = False
        keys = sorted(set(a) | set(b))
        for k in keys:
            if a.get(k) != b.get(k):
                print("DIFF at %s" % k)
    print("K61 results JSON equals a fresh recomputation: %s" % ok)
    # determinism: two fresh passes give the same sha256
    s1 = TL.sha_json(TL.compute()); s2 = TL.sha_json(TL.compute())
    det = (s1 == s2)
    print("K62 determinism: %s  sha256 %s" % (det, s1[:16]))
    # the check battery on the fresh object
    R = TL.compute()
    okc = TL.print_checks(R["checks"])
    print("")
    print("checker: %s" % ("ALL PASS" if (ok and det and okc) else "FAIL"))
    print(TL.TERMINATION)
    return 0 if (ok and det and okc) else 1

if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
