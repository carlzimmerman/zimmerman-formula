#!/usr/bin/env python3
"""GTL4: compile the certificate, its twins, the PROPOSED file and the cited Lean files; map every twin to its error.

One file at a time, under nice -n 10, from fable_independent_2026/lean_2026 with `lake env lean <relative path>`.
Nothing in that folder is edited. Cited files are compiled only if their bytes equal the pinned commit's.
Each compile output is written to compile/<stem>.out, whose first line is the sha256 of the file compiled.
Writes lean_run.txt (commands, sha256, exits, twin map) and gtl4_twins.json / gtl4_twins.out.

    python3 -I gtl4_lean_run.py ; exit 0 iff GTL4.lean and GTL4_PROPOSED.lean compile clean with standard axioms only,
    every GTL4 twin fails inside itself, the cited files compile clean and their named twins fail.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import hashlib
import json
import os
import re
import subprocess
import sys

PIN = "21f11e37cc1f2eafba383932e4253f95ae4c9584"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.check_output(["git", "rev-parse", "--show-toplevel"], cwd=HERE).decode().strip()
PROJ = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
LANE = os.path.relpath(HERE, ROOT)
J = "closure_2026_11_28/JCL1_joint_closure_statement/"
N = "closure_2026_11_24/NOGO1_counted_once_halo_no_go/"
S = "fable_independent_2026/lean_2026/"
FILES = [  # (repo path, role, cited?)
    (LANE + "/GTL4.lean", "certificate", False),
    (LANE + "/GTL4_MUTATE.lean", "twins", False),
    (LANE + "/GTL4_PROPOSED.lean", "PROPOSED (never counted)", False),
    (J + "JCL1.lean", "cited (G0b)", True),
    (J + "JCL1_MUTATE.lean", "cited twin file (G0b)", True),
    (N + "NOGO1.lean", "cited (G0b)", True),
    (N + "NOGO1_MUTATE.lean", "cited twin file (G0b)", True),
    (S + "SV2_causality.lean", "cited (G8c)", True),
    (S + "SV2_causality_MUTATE.lean", "cited twin file (G8c)", True),
    (S + "SV2_repair.lean", "cited (G8c)", True),
    (S + "SV2_repair_MUTATE.lean", "cited twin file (G8c)", True),
]
# cited theorem -> (twin file, twin declaration)
CITED = [
    (J + "JCL1.lean", "J1_four_exits", J + "JCL1_MUTATE.lean", "J1_four_exits"),
    (J + "JCL1.lean", "J2_drop_H1_escapes_three", J + "JCL1_MUTATE.lean", "J2_drop_H1_escapes_three"),
    (J + "JCL1.lean", "J3_drop_H1_leaves_C3_C5", J + "JCL1_MUTATE.lean", "J3_drop_H1_leaves_C3_C5"),
    (J + "JCL1.lean", "J4_drop_H9_escapes_only_C4", J + "JCL1_MUTATE.lean", "J4_drop_H9_escapes_only_C4"),
    (J + "JCL1.lean", "J5_drop_H9_leaves_the_rest", J + "JCL1_MUTATE.lean", "J5_drop_H9_leaves_the_rest"),
    (J + "JCL1.lean", "J6_one_exit_is_not_enough", J + "JCL1_MUTATE.lean", "J6_one_exit_is_not_enough"),
    (N + "NOGO1.lean", "no_go", N + "NOGO1_MUTATE.lean", "no_go"),
    (S + "SV2_causality.lean", "tau_advances", S + "SV2_causality_MUTATE.lean", "tau_advances_spacelike"),
    (S + "SV2_causality.lean", "chain_advances", S + "SV2_causality_MUTATE.lean", "chain_any_sign"),
    (S + "SV2_causality.lean", "luminal_return", S + "SV2_causality_MUTATE.lean", "luminal_return_zero"),
    (S + "SV2_repair.lean", "anisotropy_ne_zero", S + "SV2_repair_MUTATE.lean", "isotropic_at_x_pos"),
    (S + "SV2_repair.lean", "omega0_strict_mono", S + "SV2_repair_MUTATE.lean", "omega0_decreasing"),
    (S + "SV2_repair.lean", "ghost_if_alpha_neg", S + "SV2_repair_MUTATE.lean", "ghost_free_alpha_neg"),
    (S + "SV2_repair.lean", "gradient_unstable_if_neg", S + "SV2_repair_MUTATE.lean", "gradient_stable_neg"),
]
STD = {"propext", "Classical.choice", "Quot.sound"}


def sha_file(p):
    return hashlib.sha256(open(os.path.join(ROOT, p), "rb").read()).hexdigest()


def rel(p):
    return os.path.relpath(os.path.join(ROOT, p), PROJ)


def decl_ranges(text):
    """{name: (first line, last line)} of each theorem/lemma (1-based, inclusive)."""
    lines = text.split("\n")
    starts = []
    for i, ln in enumerate(lines):
        m = re.match(r"(?:nonrec )?(?:theorem|lemma) (\S+)", ln)
        if m:
            starts.append((i + 1, m.group(1)))
    out = {}
    for k, (ln, name) in enumerate(starts):
        end = len(lines)
        for j in range(ln, len(lines)):
            t = lines[j]
            if t.startswith(("theorem ", "lemma ", "/--", "def ", "end ", "noncomputable ", "inductive ", "#print")):
                end = j
                break
        out[name] = (ln, end)
    return out


def errors(output, relpath):
    return [int(m.group(1)) for m in re.finditer(re.escape(relpath) + r":(\d+):\d+: error", output)]


def axioms(output):
    res = {}
    for m in re.finditer(r"'([^']+)' depends on axioms: \[([^\]]*)\]", output):
        res[m.group(1)] = [a.strip() for a in m.group(2).split(",") if a.strip()]
    for m in re.finditer(r"'([^']+)' does not depend on any axioms", output):
        res[m.group(1)] = []
    return res


def main():
    ok = True
    log = ["GTL4 Lean run log. A certificate certifies the step from quoted inputs to a row's word, not the inputs.",
           "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."]
    tc = subprocess.run(["lake", "env", "lean", "--version"], cwd=PROJ, capture_output=True, text=True)
    log.append("Toolchain: " + tc.stdout.strip())
    log.append("lean-toolchain: " + open(os.path.join(PROJ, "lean-toolchain")).read().strip()
               + "; project folder fable_independent_2026/lean_2026 used unchanged (no edit, no lake update, no lake clean).")
    log.append("")
    os.makedirs(os.path.join(HERE, "compile"), exist_ok=True)
    results, outputs, shas = {}, {}, {}
    for (p, role, cited) in FILES:
        h = sha_file(p)
        shas[p] = h
        note = ""
        if cited:
            pin = hashlib.sha256(subprocess.check_output(["git", "show", "%s:%s" % (PIN, p)], cwd=ROOT)).hexdigest()
            note = " (bytes equal the pin: %s)" % ("yes" if pin == h else "NO")
            if pin != h:
                ok = False
                log.append("SKIPPED (bytes differ from the pin): " + p)
                continue
        swap = subprocess.run("memory_pressure | tail -1", shell=True, capture_output=True, text=True).stdout.strip()
        cmd = ["nice", "-n", "10", "lake", "env", "lean", rel(p)]
        r = subprocess.run(cmd, cwd=PROJ, capture_output=True, text=True)
        out = r.stdout + r.stderr
        outputs[p], results[p] = out, r.returncode
        stem = os.path.basename(p).replace(".lean", "")
        with open(os.path.join(HERE, "compile", stem + ".out"), "w") as fh:
            fh.write("sha256 %s  %s\n" % (h, p))
            fh.write("role: %s%s\n" % (role, note))
            fh.write("command (from fable_independent_2026/lean_2026): %s\n" % " ".join(cmd))
            fh.write("memory before compile: %s\n" % swap)
            fh.write("exit %d\n\n" % r.returncode)
            fh.write(out if out.strip() else "(no output)\n")
        log.append("%s  %s  [%s]%s  exit %d  -> compile/%s.out" % (h, p, role, note, r.returncode, stem))
    log.append("")
    # certificate and PROPOSED: clean, standard axioms only
    for p in (FILES[0][0], FILES[2][0]):
        out = outputs.get(p, "")
        axs = axioms(out)
        bad = {k: v for k, v in axs.items() if not set(v) <= STD}
        clean = results.get(p) == 0 and not errors(out, rel(p)) and "sorry" not in out and not bad
        log.append("%s: exit %s, theorems with #print axioms %d, non-standard axioms %s -> %s"
                   % (p, results.get(p), len(axs), bad or "none", "CLEAN" if clean else "NOT CLEAN"))
        ok = ok and clean
    # GTL4 twins
    mp = FILES[1][0]
    mtext = open(os.path.join(ROOT, mp)).read()
    rng = {k: v for k, v in decl_ranges(mtext).items() if k.startswith("TWIN_")}
    errs = errors(outputs.get(mp, ""), rel(mp))
    twins = []
    for name, (a, b) in rng.items():
        bit = any(a <= e <= b for e in errs)
        twins.append({"twin": name, "lines": [a, b], "fails": bit})
        ok = ok and bit
    stray = [e for e in errs if not any(a <= e <= b for (a, b) in rng.values())]
    ok = ok and not stray and results.get(mp) != 0
    # cited
    cited = []
    for (base, thm, tw, twn) in CITED:
        okb = results.get(base) == 0 and not errors(outputs.get(base, ""), rel(base))
        axb = axioms(outputs.get(base, ""))
        tr = decl_ranges(open(os.path.join(ROOT, tw)).read())
        a, b = tr.get(twn, (0, -1))
        bit = any(a <= e <= b for e in errors(outputs.get(tw, ""), rel(tw)))
        cited.append({"file": base, "theorem": thm, "base_compiles": okb, "twin_file": tw, "twin": twn,
                      "twin_lines": [a, b], "twin_fails": bit})
        ok = ok and okb and bit
    summ = {"exits": results, "sha256": shas, "twins": twins, "twins_total": len(twins),
            "twins_failing": sum(t["fails"] for t in twins), "stray_errors": stray, "cited": cited, "ALL_OK": ok}
    json.dump(summ, open(os.path.join(HERE, "gtl4_twins.json"), "w"), indent=1)
    lines = ["GTL4 twins: %d of %d fail inside their own declaration; stray errors outside a twin: %d"
             % (summ["twins_failing"], len(twins), len(stray))]
    lines += ["  %-34s lines %4d-%4d  %s" % (t["twin"], t["lines"][0], t["lines"][1],
                                             "FAILS (bites)" if t["fails"] else "COMPILES (does not bite)") for t in twins]
    lines.append("Cited theorems (compiled unchanged) and their twins in the cited _MUTATE files:")
    lines += ["  %-28s %-30s base compiles %-5s twin %-26s fails %s" % (os.path.basename(c["file"]), c["theorem"],
              c["base_compiles"], c["twin"], c["twin_fails"]) for c in cited]
    lines.append("exits: " + ", ".join("%s %s" % (os.path.basename(k), v) for k, v in results.items()))
    lines.append("ALL OK" if ok else "NOT ALL OK")
    open(os.path.join(HERE, "gtl4_twins.out"), "w").write("\n".join(lines) + "\n")
    log.append("")
    log += lines
    open(os.path.join(HERE, "lean_run.txt"), "w").write("\n".join(log) + "\n")
    print("\n".join(lines))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
