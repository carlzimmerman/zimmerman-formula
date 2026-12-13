#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""QW5_STRONG_AUDIT — V1: rerun k05 on a copy and compare with the stored record.

The read-only source is never written: k05 and k03 are copied into _scratch/k05_rerun/
and the copy writes its own .out/.json there. The stored .out and _results.json are then
compared line-for-line and number-for-number.

Run from anywhere:
  python3 qwen_4_push/AGENTS_2026_12_12/QW5_STRONG_AUDIT/run_k05_rerun.py
Exit 0 iff the rerun reproduces the stored record (k05's own exit 1 is the negative result).
"""
import json
import os
import shutil
import subprocess
import sys

TERM = "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
SRC = os.path.join(REPO, "kappa_closure")
SCRATCH = os.path.join(HERE, "_scratch", "k05_rerun")
CAP = os.path.join(HERE, "captures")
OUT = os.path.join(HERE, "k05_repro_results.json")


def rel(p):
    return os.path.relpath(p, REPO)


def num_equal(a, b, tol=1e-12):
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return abs(float(a) - float(b)) <= tol * max(1.0, abs(float(a)), abs(float(b)))
    if isinstance(a, list) and isinstance(b, list):
        return len(a) == len(b) and all(num_equal(x, y, tol) for x, y in zip(a, b))
    if isinstance(a, dict) and isinstance(b, dict):
        if set(a) != set(b):
            return False
        return all(num_equal(a[k], b[k], tol) for k in a)
    return a == b


def main():
    os.makedirs(SCRATCH, exist_ok=True)
    os.makedirs(CAP, exist_ok=True)
    for fn in ("k05_is_32pi_special.py", "k03_half_vs_two_pi_precision.py"):
        shutil.copyfile(os.path.join(SRC, fn), os.path.join(SCRATCH, fn))
    env = dict(os.environ, MUTATE="0")
    proc = subprocess.run([sys.executable, "-B", "k05_is_32pi_special.py"],
                          cwd=SCRATCH, env=env, capture_output=True, text=True, timeout=240)
    rerun_out = os.path.join(SCRATCH, "k05_is_32pi_special.out")
    rerun_json = os.path.join(SCRATCH, "k05_is_32pi_special_results.json")
    stored_out = os.path.join(SRC, "k05_is_32pi_special.out")
    stored_json = os.path.join(SRC, "k05_is_32pi_special_results.json")

    a = open(stored_out, encoding="utf-8").read().splitlines()
    b = open(rerun_out, encoding="utf-8").read().splitlines() if os.path.exists(rerun_out) else []
    n = min(len(a), len(b))
    first_diff = None
    for i in range(n):
        if a[i] != b[i]:
            first_diff = dict(line=i + 1, stored=a[i], rerun=b[i])
            break
    out_identical = (first_diff is None and len(a) == len(b))

    sj = json.load(open(stored_json, encoding="utf-8"))
    rj = json.load(open(rerun_json, encoding="utf-8")) if os.path.exists(rerun_json) else {}
    checks_equal = sj.get("checks") == rj.get("checks")
    numbers_equal = num_equal(sj.get("numbers"), rj.get("numbers"), 1e-12)

    def status(prefix, js):
        for c in js.get("checks", []):
            if c.get("name", "").startswith(prefix):
                return "PASS" if c.get("ok") else "FAIL"
        return "MISSING"

    h1_stored, h2_stored = status("H0", sj), status("H1", sj)
    h1, h2 = status("H1", sj), status("H2", sj)

    with open(rerun_out, encoding="utf-8") as _f:
        _txt = _f.read()
    with open(os.path.join(CAP, "k05_rerun.out"), "w", encoding="utf-8") as _f:
        _f.write(_txt + "\n" + TERM + "\n")
    result = dict(
        lane="QW5_STRONG_AUDIT", check="V1",
        source_script=rel(os.path.join(SRC, "k05_is_32pi_special.py")),
        source_out=rel(stored_out), source_json=rel(stored_json),
        copy_dir=rel(SCRATCH), k05_exit=proc.returncode,
        out_lines_stored=len(a), out_lines_rerun=len(b),
        out_identical=out_identical, first_diff=first_diff,
        checks_equal=checks_equal, numbers_equal=numbers_equal,
        stored_H1=h1, stored_H2=h2,
        reproduces=bool(out_identical and checks_equal and numbers_equal),
        termination=TERM,
        numbers=sj.get("numbers"),
    )
    with open(OUT, "w", encoding="utf-8") as f:
        json.dump(result, f, indent=1, ensure_ascii=False)
    print("V1 k05 rerun: exit=%d out_identical=%s checks_equal=%s numbers_equal=%s"
          % (proc.returncode, out_identical, checks_equal, numbers_equal), flush=True)
    print("   stored H1=%s H2=%s; lines %d/%d" % (h1, h2, len(a), len(b)), flush=True)
    if first_diff:
        print("   first diff at line %d:\n   stored: %r\n   rerun:  %r"
              % (first_diff["line"], first_diff["stored"], first_diff["rerun"]), flush=True)
    print("   wrote %s and %s" % (rel(OUT), rel(os.path.join(CAP, "k05_rerun.out"))), flush=True)
    print(TERM, flush=True)
    sys.exit(0 if result["reproduces"] else 1)


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
