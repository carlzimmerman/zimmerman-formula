#!/usr/bin/env python3
"""
Claude's review of K9..K16, 2026-12-17: do the planted mutations fail because the checks
detect them, or because the script says so?

Each of the eight scripts kappa9..kappa16 ends with a block that sets named checks to FAIL
when its MUTATE variable is set. Some also write `not MUTATE` into a pass condition, and
kappa11 sets `ok4 = False` directly. This script copies the lane to a temporary directory,
strips those hard-coded failures, reruns every mutation, and prints which checks fail on
their own next to the pattern the committed script reports.

Nothing in the lane is written. Run from anywhere:  python3 review_natural_mutation.py
"""
import os, re, shutil, subprocess, sys, tempfile
from pathlib import Path

LANE = Path(__file__).resolve().parents[1]
ROOT = LANE.parents[1]
REL = LANE.relative_to(ROOT)
SCRIPTS = [
    ("K9", "kappa9_full_jx.py", "KAPPA9_MUTATE"),
    ("K10", "kappa10_tail.py", "KAPPA10_MUTATE"),
    ("K11", "kappa11_forecast.py", "KAPPA11_MUTATE"),
    ("K12", "kappa12_temperature.py", "KAPPA12_MUTATE"),
    ("K13", "kappa13_counterterm.py", "KAPPA13_MUTATE"),
    ("K14", "kappa14_logic_audit.py", "KAPPA14_MUTATE"),
    ("K15", "kappa15_ladder_lean.py", "KAPPA15_MUTATE"),
    ("K16", "kappa16_scalar_gradient.py", "KAPPA16_MUTATE"),
]


def marks(txt):
    out = []
    for line in txt.splitlines():
        m = re.match(r"^\[(PASS|FAIL)\] (\S+)", line)
        if m:
            out.append(m.group(2) + ("+" if m.group(1) == "PASS" else "-"))
    return " ".join(out)


def strip_forced(src):
    n_forced = len(re.findall(r'c\["ok"\] = False', src))
    src = re.sub(r'c\["ok"\] = False', "pass  # review: hard-coded failure removed", src)
    n_not = src.count("(not MUTATE) and ") + src.count(" and (not MUTATE)")
    src = src.replace("(not MUTATE) and ", "").replace(" and (not MUTATE)", "")
    n_ok4 = len(re.findall(r"if MUTATE:\n    ok4 = False", src))
    src = re.sub(r"if MUTATE:\n    ok4 = False", "if MUTATE:\n    pass  # review: hard-coded failure removed", src)
    return src, n_forced, n_not, n_ok4


def run(script, cwd, env_name):
    env = dict(os.environ)
    env[env_name] = "1"
    r = subprocess.run([sys.executable, script], cwd=cwd, env=env, capture_output=True, text=True)
    return r.returncode, r.stdout


def main():
    tmp = Path(tempfile.mkdtemp(prefix="kappa_review_"))
    try:
        work = tmp / REL
        shutil.copytree(LANE, work, ignore=shutil.ignore_patterns("claude_review_*", "*.zip", "*.pdf"))
        # the scripts read the lakefile and the installed Lean files; link them read-only
        os.symlink(ROOT / "fable_independent_2026", tmp / "fable_independent_2026")
        print("script | hard-coded FAIL lines | `not MUTATE` clauses | forced ok4 | exit as committed | exit stripped")
        print("checks are listed as id+ (PASS) or id- (FAIL)")
        undetected = []
        for tag, fn, env_name in SCRIPTS:
            src = (work / fn).read_text()
            stripped, n_forced, n_not, n_ok4 = strip_forced(src)
            (work / ("stripped_" + fn)).write_text(stripped)
            e_decl, out_decl = run(fn, work, env_name)
            e_nat, out_nat = run("stripped_" + fn, work, env_name)
            print(f"\n{tag} {fn}: {n_forced} | {n_not} | {n_ok4} | {e_decl} | {e_nat}")
            print(f"  as committed: {marks(out_decl)}")
            print(f"  stripped    : {marks(out_nat)}")
            same = marks(out_decl) == marks(out_nat)
            if e_nat == 0:
                undetected.append(tag)
                print("  -> the mutation is NOT detected by any check once the hard-coded failure is removed")
            elif same:
                print("  -> detected on its own; the hard-coded failure is redundant")
            else:
                print("  -> detected on its own, with a different pattern from the committed one")
        print("\nSUMMARY: mutations not detected without the hard-coded failure:", undetected if undetected else "none")
        return 0
    finally:
        shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    sys.exit(main())
