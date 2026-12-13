#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""QW5_STRONG_AUDIT — five controls, each must PASS / COMPILE.

C1  the unmutated checker on claims.json: exit 0 (15/15).
C2  the k05 rerun reproduction: exit 0 (stored .out and .json reproduced).
C3  the pin control: every claim pin resolves and quotes verbatim.
C4  every .py in the lane compiles (in-process compile(), no bytecode written).
C5  known-answer arithmetic: 32pi^2, 64pi^2, 12pi, 8pi^2, T(16)=2.

Run:
  python3 qwen_4_push/AGENTS_2026_12_12/QW5_STRONG_AUDIT/controls/run_controls.py
Exit 0 iff all five controls pass.
"""
import json
import math
import os
import subprocess
import sys

TERM = "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
CHECKER = os.path.join(LANE, "strong_audit_checks.py")
K05 = os.path.join(LANE, "run_k05_rerun.py")

sys.path.insert(0, LANE)
from strong_audit_checks import pin_texts  # noqa: E402


def write(name, text):
    if TERM not in text:
        text = text.rstrip() + "\n" + TERM + "\n"
    with open(os.path.join(HERE, name), "w", encoding="utf-8") as f:
        f.write(text)


def c1():
    p = subprocess.run([sys.executable, CHECKER], capture_output=True, text=True, timeout=300)
    write("C1_checker.out", p.stdout + p.stderr)
    ok = p.returncode == 0 and "16/16 checks pass" in p.stdout
    print("[%s] C1 checker unmutated: exit=%d 16/16=%s"
          % ("PASS" if ok else "FAIL", p.returncode, "16/16 checks pass" in p.stdout), flush=True)
    return ok


def c2():
    p = subprocess.run([sys.executable, K05], capture_output=True, text=True, timeout=300)
    write("C2_k05_repro.out", p.stdout + p.stderr)
    ok = (p.returncode == 0 and "out_identical=True" in p.stdout
          and "checks_equal=True" in p.stdout and "numbers_equal=True" in p.stdout)
    print("[%s] C2 k05 rerun: exit=%d out_identical=%s checks_equal=%s numbers_equal=%s"
          % ("PASS" if ok else "FAIL", p.returncode, "out_identical=True" in p.stdout,
             "checks_equal=True" in p.stdout, "numbers_equal=True" in p.stdout), flush=True)
    return ok


def c3():
    claims = json.load(open(os.path.join(LANE, "claims.json"), encoding="utf-8"))["claims"]
    texts, bad = pin_texts(claims)
    write("C3_pins.out", "pins=%d bad=%d\n%s\n" % (sum(len(c.get("pins", [])) for c in claims),
                                                   len(bad), bad))
    ok = not bad and len(claims) == 29
    print("[%s] C3 pins: %d pins, bad=%d"
          % ("PASS" if ok else "FAIL", sum(len(c.get("pins", [])) for c in claims), len(bad)), flush=True)
    return ok


def c4():
    files = []
    for root, dirs, fs in os.walk(LANE):
        dirs[:] = [d for d in dirs if d not in ("_scratch", "__pycache__")]
        for fn in fs:
            if fn.endswith(".py"):
                files.append(os.path.join(root, fn))
    bad = []
    for p in sorted(files):
        try:
            compile(open(p, encoding="utf-8").read(), p, "exec")
        except Exception as e:
            bad.append((os.path.relpath(p, LANE), repr(e)))
    write("C4_compile.out", "files=%d bad=%d\n%s\n" % (len(files), len(bad), bad))
    ok = not bad and len(files) >= 5
    print("[%s] C4 compile: %d .py files, bad=%d"
          % ("PASS" if ok else "FAIL", len(files), len(bad)), flush=True)
    return ok


def c5():
    e = 32 * math.pi ** 2
    ok = (abs(e - 315.82734083485946) < 1e-12
          and abs(64 * math.pi ** 2 - 631.6546816697189) < 1e-12
          and abs(12 * math.pi - 37.69911184307752) < 1e-12
          and abs(8 * math.pi ** 2 - 78.95683520871486) < 1e-12
          and abs(5 * 9 / 8.0 * 16 / 45.0 - 2.0) < 1e-15)
    write("C5_arithmetic.out", "32pi2=%.15f 64pi2=%.15f 12pi=%.15f 8pi2=%.15f T16=%.15f ok=%s\n"
          % (e, 64 * math.pi ** 2, 12 * math.pi, 8 * math.pi ** 2, 2.0, ok))
    print("[%s] C5 known-answer arithmetic" % ("PASS" if ok else "FAIL"), flush=True)
    return ok


def main():
    results = [c1(), c2(), c3(), c4(), c5()]
    print("\n  controls pass: %d/%d" % (sum(results), len(results)), flush=True)
    print(TERM, flush=True)
    sys.exit(0 if all(results) else 1)


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
