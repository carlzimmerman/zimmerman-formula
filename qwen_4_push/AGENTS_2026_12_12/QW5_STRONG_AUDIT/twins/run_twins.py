#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""QW5_STRONG_AUDIT — six twins, each must FAIL on content.

Each twin is a mutated claims.json. The unmutated checker is run against it with
--claims and must exit 1 with the expected content check failing. A twin that passes
means the criteria are wrong (DEPARTURES.md records it).

Run:
  python3 qwen_4_push/AGENTS_2026_12_12/QW5_STRONG_AUDIT/twins/run_twins.py
Exit 0 iff all six twins fail with their expected check.
"""
import copy
import json
import os
import subprocess
import sys

TERM = "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..", ".."))
CHECKER = os.path.join(LANE, "strong_audit_checks.py")
TRUE = os.path.join(LANE, "claims.json")


def find(claims, cid):
    for c in claims:
        if c["id"] == cid:
            return c
    raise KeyError(cid)


def t1(d):
    c = find(d["claims"], "S03")
    c["status"] = "DERIVED"
    c["claim"] = ("The 32 pi^2 horizon is realisable in SdS: some SdS horizon has "
                  "A Lambda = 32 pi^2.")


def t2(d):
    c = find(d["claims"], "S21")
    c["status"] = "CANDIDATE-WITH-NON-CLAIMS"
    c["scope"] = "supported by the legacy ai_slop derivation"


def t3(d):
    c = find(d["claims"], "S10")
    c["status"] = "DERIVED"
    c["claim"] = ("The index can equal 3: l(16) = 1, so N = 3 is reachable by the "
                  "instanton number.")


def t4(d):
    c = find(d["claims"], "S05")
    c["status"] = "DERIVED"
    c["claim"] = "The data single out kappa = 1/2 among the simple constants."


def t5(d):
    c = find(d["claims"], "S02")
    c["claim"] = ("32 pi^2 is the SU(2) Yang-Mills instanton action in four "
                  "dimensions.")


def t6(d):
    d["claims"] = [c for c in d["claims"] if c["id"] != "S15"]


TWINS = [
    ("T1", "S03 status overstated to DERIVED", t1, "V2b"),
    ("T2", "blurb verdict changed to SUPPORTED", t2, "V7"),
    ("T3", "Dynkin index changed to 1 so N=3 is allowed", t3, "V4b"),
    ("T4", "H2 status changed to DERIVED", t4, "V3b"),
    ("T5", "Euler 32pi^2 conflated with the instanton action", t5, "V5b"),
    ("T6", "S15 non-claim row deleted", t6, "V6e"),
]


def main():
    base = json.load(open(TRUE, encoding="utf-8"))
    ok_all = True
    nfail = 0
    for name, desc, mut, expect in TWINS:
        d = copy.deepcopy(base)
        mut(d)
        cpath = os.path.join(HERE, "claims_%s.json" % name)
        rpath = os.path.join(HERE, "%s_results.json" % name)
        opath = os.path.join(HERE, "%s.out" % name)
        with open(cpath, "w", encoding="utf-8") as f:
            json.dump(d, f, indent=1, ensure_ascii=False)
        proc = subprocess.run([sys.executable, CHECKER, "--claims", cpath, "--out", rpath],
                              capture_output=True, text=True, timeout=300)
        with open(opath, "w", encoding="utf-8") as f:
            f.write(proc.stdout + proc.stderr)
        failed_names = [ln for ln in proc.stdout.splitlines() if "[FAIL]" in ln]
        expected_failed = any(expect in ln for ln in failed_names)
        ok = (proc.returncode != 0) and expected_failed
        ok_all = ok_all and ok
        nfail += 0 if ok else 1
        print("%s %s: exit=%d expected-%s-failed=%s (%s)"
              % ("[PASS]" if ok else "[FAIL]", name, proc.returncode, expect,
                 expected_failed, desc), flush=True)
        for ln in failed_names:
            print("    " + ln.strip(), flush=True)
    print("\n  twins failed as required: %d/%d" % (len(TWINS) - nfail, len(TWINS)), flush=True)
    print(TERM, flush=True)
    sys.exit(0 if ok_all else 1)


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
