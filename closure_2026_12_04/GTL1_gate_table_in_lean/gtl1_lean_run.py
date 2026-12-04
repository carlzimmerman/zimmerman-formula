#!/usr/bin/env python3
"""GTL1: compile the certificate, its twins and the cited files; map every twin to its compiler error.

Compiles one file at a time (nice -n 10), exactly as KFP1's lean_run.txt: from fable_independent_2026/lean_2026,
`lake env lean <relative path>`. Nothing in that folder is edited. The cited files are compiled from the working tree
only if their bytes equal the pinned commit's.

Writes lean_run.txt (commands, sha256 of every .lean file, full compiler output) and gtl1_twins.json / gtl1_twins.out
(per twin: its declaration's line range and whether Lean reported an error inside it).

    python3 gtl1_lean_run.py ; exit 0 iff GateTable.lean compiles clean, every GTL1 twin fails, and the cited files
    compile clean.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib
import json
import os
import re
import subprocess
import sys

PIN = "21899674e4cb3ccc25f0b362cec5f1cc739ea429"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE).decode().strip()
PROJ = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
LANE = os.path.relpath(HERE, ROOT)
FILES = [
    (LANE + "/GateTable.lean", "certificate", False),
    (LANE + "/GateTable_MUTATE.lean", "twins", False),
    ("closure_2026_12_03/FBL1_form_b_lensing_note/FBL1.lean", "cited (G11a)", True),
    ("closure_2026_12_03/FBL1_form_b_lensing_note/FBL1_MUTATE.lean", "cited twin file (G11a)", True),
    ("closure_2026_12_02/DR4RES1_results_deposit/DR4RES1.lean", "cited (G12, G15)", True),
    ("closure_2026_12_02/DR4RES1_results_deposit/DR4RES1_MUTATE.lean", "cited twin file (G12, G15)", True),
]
CITED = {
    "FBL1": ["fbr1_every_stage_beyond_line_c", "fbr1_every_stage_beyond_line_a"],
    "DR4RES1": ["lfl1_vector_canonical", "lfl1_vector_gap_canonical", "lfl1_vector_alt", "lfl1_vector_gap_alt",
                "mwb1_vector_canonical", "mwb1_P2_slope_15_22_canonical", "mwb1_P2_slope_15_27p5_canonical",
                "mwb1_P2_V20_canonical", "mwb1_P2_Vc_R0_canonical", "mwb1_vector_alt", "mwb1_P2_slope_15_22_alt",
                "mwb1_P2_slope_15_27p5_alt", "mwb1_P2_V20_alt", "mwb1_P2_Vc_R0_alt",
                "wb_label_canonical", "wb_label_alt", "wb_R_label"],
}


def sha(path):
    return hashlib.sha256(open(os.path.join(ROOT, path), "rb").read()).hexdigest()


def decl_ranges(text, prefix):
    """{name: (first line, last line)} of each `theorem <prefix>...` declaration."""
    lines = text.split("\n")
    starts = [(i + 1, m.group(1)) for i, ln in enumerate(lines) for m in [re.match(r"theorem (%s\S*)" % prefix, ln)] if m]
    out = {}
    for k, (ln, name) in enumerate(starts):
        end = len(lines)
        for j in range(ln, len(lines)):
            if j + 1 > ln and (lines[j].startswith("theorem ") or lines[j].startswith("/--") or lines[j].startswith("def ")
                               or lines[j].startswith("end ")):
                end = j
                break
        out[name] = (ln, end)
    return out


def errors(output, relpath):
    return [int(m.group(1)) for m in re.finditer(re.escape(relpath) + r":(\d+):\d+: error", output)]


def main():
    log, ok = [], True
    log.append("GTL1 Lean run log. A certificate certifies the step from quoted inputs to a row's word, not the inputs.")
    log.append("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
    tc = subprocess.run(["lake", "env", "lean", "--version"], cwd=PROJ, capture_output=True, text=True)
    log.append("Toolchain: " + tc.stdout.strip())
    log.append("lean-toolchain: " + open(os.path.join(PROJ, "lean-toolchain")).read().strip()
               + "; project folder fable_independent_2026/lean_2026 used unchanged (no edit, no lake update, no lake clean).")
    log.append("")
    log.append("Commands (run from fable_independent_2026/lean_2026), one at a time, under nice -n 10:")
    for (p, role, _) in FILES:
        log.append("  lake env lean ../../%s" % p)
    log.append("")
    log.append("sha256 of each .lean file:")
    for (p, role, cited) in FILES:
        h = sha(p)
        note = ""
        if cited:
            pin = hashlib.sha256(subprocess.check_output(["git", "show", "%s:%s" % (PIN, p)], cwd=ROOT)).hexdigest()
            note = " (equals the pinned commit's bytes: %s)" % ("yes" if pin == h else "NO")
            if pin != h:
                ok = False
        log.append("  %s  %s  [%s]%s" % (h, p, role, note))
    log.append("")
    results, outputs = {}, {}
    for (p, role, _) in FILES:
        r = subprocess.run(["nice", "-n", "10", "lake", "env", "lean", "../../" + p], cwd=PROJ, capture_output=True, text=True)
        out = r.stdout + r.stderr
        outputs[p] = out
        results[p] = r.returncode
        log.append("=== %s [%s] exit %d ===" % (p, role, r.returncode))
        log.append(out.rstrip() if out.strip() else "(no output)")
        log.append("")
    cert, mut = FILES[0][0], FILES[1][0]
    if results[cert] != 0 or errors(outputs[cert], "../../" + cert) or "sorryAx" in outputs[cert]:
        ok = False
    # GTL1 twins
    mtext = open(os.path.join(ROOT, mut)).read()
    rng = decl_ranges(mtext, "TWIN_")
    errs = errors(outputs[mut], "../../" + mut)
    twins = []
    for name, (a, b) in rng.items():
        bit = any(a <= e <= b for e in errs)
        twins.append({"twin": name, "lines": [a, b], "fails": bit})
        if not bit:
            ok = False
    stray = [e for e in errs if not any(a <= e <= b for (a, b) in rng.values())]
    if stray:
        ok = False
    # cited twins: an error inside the cited theorem's declaration in the MUTATE copy
    cited = []
    for stem, names in CITED.items():
        base = [p for (p, _, c) in FILES if c and p.endswith("/%s.lean" % stem)][0]
        mp = base.replace(".lean", "_MUTATE.lean")
        if results[base] != 0 or errors(outputs[base], "../../" + base):
            ok = False
        mt = open(os.path.join(ROOT, mp)).read()
        r2 = decl_ranges(mt, "")
        me = errors(outputs[mp], "../../" + mp)
        for n in names:
            a, b = r2.get(n, (0, -1))
            bit = any(a <= e <= b for e in me)
            cited.append({"file": stem, "theorem": n, "in_twin_file": n in r2, "twin_fails": bit})
    summ = {"certificate_exit": results[cert], "twins": twins, "twins_total": len(twins),
            "twins_failing": sum(t["fails"] for t in twins), "stray_errors": stray, "cited": cited,
            "cited_exits": {p: results[p] for (p, _, c) in FILES if c}, "ALL_OK": ok}
    json.dump(summ, open(os.path.join(HERE, "gtl1_twins.json"), "w"), indent=1)
    lines = ["GTL1 twins: %d of %d fail as planted; stray errors outside a twin: %d" % (summ["twins_failing"], len(twins), len(stray))]
    lines += ["  %-48s lines %4d-%4d  %s" % (t["twin"], t["lines"][0], t["lines"][1], "FAILS (bites)" if t["fails"] else "COMPILES (does not bite)") for t in twins]
    lines.append("Cited theorems, their twin in the cited _MUTATE file:")
    lines += ["  %-8s %-36s in twin file %-5s twin fails %s" % (c["file"], c["theorem"], c["in_twin_file"], c["twin_fails"]) for c in cited]
    lines.append("certificate exit %d; cited exits %s" % (results[cert], summ["cited_exits"]))
    lines.append("ALL OK" if ok else "NOT ALL OK")
    open(os.path.join(HERE, "gtl1_twins.out"), "w").write("\n".join(lines) + "\n")
    log.append("=== twin map (gtl1_twins.out) ===")
    log += lines
    open(os.path.join(HERE, "lean_run.txt"), "w").write("\n".join(log) + "\n")
    print("\n".join(lines))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
