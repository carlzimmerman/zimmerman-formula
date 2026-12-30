#!/usr/bin/env python3
"""W2A (static_reduction) Lean build and audit.

Compiles every W2A Lean file from source, in a fresh temporary directory, against the
pinned Mathlib of fable_independent_2026/lean_2026 (Lean v4.34.0-rc2). Writes nothing
into that project.

Checks:
  * every file compiles with `lean` and no `sorry`/extra axiom/forbidden token;
  * `W2A_All` prints the exact axiom list for every frozen target: only
    [propext, Classical.choice, Quot.sound];
  * every false twin in `W2A_MUTATE.lean` fails inside its own theorem block.

Usage: python3 build.py
"""
import hashlib
import json
import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]                     # .../zimmerman-formula
KIT = REPO / "fable_independent_2026" / "lean_2026"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
FORBIDDEN = re.compile(r"\b(sorry|admit|axiom|native_decide|unsafe|opaque|implemented_by|extern)\b")

ORDER = ["W2A_Algebra", "W2A_Spherical", "W2A_Footing", "W2A_All", "W2A_MUTATE"]

TARGETS = [
    "outerLaw_iff", "outerLaw_iff_gNthr", "outerLaw_false_below", "outer_defect",
    "outer_defect_pos", "transition_E", "transition_form", "branch_summary",
    "outer_identity", "mu_flux_eq", "Gfun_strictMonoOn", "active_is_static",
    "active_exists_unique", "Eactive_spec", "active_unique", "static_exists_iff",
    "static_no_below", "static_E_zero", "static_pos_E", "static_unique_pos",
    "dead_branch", "static_two_of_neg", "spherical_reduction", "outerLaw_of_spherical",
    "vortex_norm", "vortex_mu", "vortex_curl", "vortex_not_curl_free", "vortex_div",
    "Z_sq", "a0_canonical", "a0_alternative", "footing_ratio", "a0_canonical_Lambda",
]
MUTANTS = 12


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def strip_comments(src):
    out, i, depth = [], 0, 0
    while i < len(src):
        if src.startswith("/-", i):
            depth += 1; i += 2
        elif src.startswith("-/", i) and depth:
            depth -= 1; i += 2
        elif depth == 0 and src.startswith("--", i):
            j = src.find("\n", i); i = len(src) if j < 0 else j
        else:
            if depth == 0:
                out.append(src[i])
            i += 1
    if depth:
        raise ValueError("unclosed block comment")
    return "".join(out)


def mutant_coverage(path, output):
    lines = path.read_text().splitlines()
    starts = []
    for i, line in enumerate(lines, add=1) if False else enumerate(lines, start=1):
        m = re.match(r"\s*theorem\s+(bad_[A-Za-z0-9_']+)", line)
        if m:
            starts.append((m.group(1), i))
    blocks = {}
    for idx, (name, start) in enumerate(starts):
        end = starts[idx + 1][1] - 1 if idx + 1 < len(starts) else len(lines)
        blocks[name] = (start, end)
    err = {int(x) for x in re.findall(re.escape(path.name) + r":(\d+):\d+: error:", output)}
    return {name: any(s <= ln <= e for ln in err) for name, (s, e) in blocks.items()}


def main():
    scratch = Path.home() / ".hermes" / "cache" / "scratch"
    scratch.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(prefix="w2a_lean_", dir=scratch))
    log = []

    def say(text):
        print(text)
        log.append(text)

    lean = subprocess.run(["elan", "which", "lean"], cwd=KIT, capture_output=True,
                          text=True, check=True).stdout.strip()
    libs = subprocess.run(["lake", "env", "printenv", "LEAN_PATH"], cwd=KIT,
                          capture_output=True, text=True, check=True).stdout.strip()
    version = subprocess.run([lean, "--version"], capture_output=True, text=True).stdout.strip()
    say(version)
    env = {**os.environ, "LEAN_PATH": os.pathsep.join([str(tmp), libs]),
           "LEAN_NUM_THREADS": "2"}

    results = {"lean": version, "temporary_build_dir": f"<scratch>/{tmp.name}", "files": {}}
    compiled = {}
    ok = True
    for name in ORDER:
        src = HERE / f"{name}.lean"
        out = tmp / f"{name}.olean"
        r = subprocess.run([lean, "-R", str(HERE), "-o", str(out), str(src)],
                           cwd=KIT, env=env, capture_output=True, text=True, timeout=900)
        text = r.stdout + r.stderr
        (tmp / f"{name}.out").write_text(text)
        source = strip_comments(src.read_text())
        forbidden = sorted(set(FORBIDDEN.findall(source)))
        compiled[name] = (r.returncode, text)
        entry = {
            "exit": r.returncode,
            "forbidden_source_tokens": forbidden,
            "source_sha256": sha(src),
            "lines_with_sorry": sum("sorry" in l for l in text.splitlines()),
        }
        results["files"][name] = entry
        say(f"{name}: exit {r.returncode}, forbidden {forbidden}, "
            f"lines_with_sorry {entry['lines_with_sorry']}")
        if name != "W2A_MUTATE":
            if r.returncode != 0 or forbidden or entry["lines_with_sorry"]:
                ok = False
                say(f"--- {name} FAILED ---")
                say(text[-8000:])
        else:
            if r.returncode == 0:
                ok = False
                say("--- W2A_MUTATE must not compile ---")

    # axioms
    _, all_out = compiled["W2A_All"]
    captures = {}
    for nm, ax in re.findall(r"'([^']+)' depends on axioms: \[(.*?)\]", all_out):
        captures[nm.rsplit(".", 1)[-1]] = [x.strip() for x in ax.split(",") if x.strip()]
    missing = [t for t in TARGETS if t not in captures]
    bad = {t: ax for t, ax in captures.items() if not set(ax) <= ALLOWED}
    results["axioms"] = {"captured": len(captures), "expected": len(TARGETS),
                         "missing": missing, "bad_axioms": bad,
                         "all_standard": (not missing and not bad)}
    say(f"AXIOMS: captured {len(captures)}/{len(TARGETS)}, missing {missing}, "
        f"bad {bad}")
    if missing or bad or "sorryAx" in all_out:
        ok = False

    # mutations
    _, mut_out = compiled["W2A_MUTATE"]
    cov = mutant_coverage(HERE / "W2A_MUTATE.lean", mut_out)
    n_err = len(re.findall(r"error:", mut_out))
    missed = sorted(k for k, v in cov.items() if not v)
    mut_ok = (len(cov) == MUTANTS and not missed and
              all(compiled["W2A_MUTATE"][1].count("Type mismatch") >= 10 for _ in [0]) and
              compiled["W2A_MUTATE"][0] != 0)
    results["mutation"] = {"mutant_theorems": len(cov), "required": MUTANTS,
                           "errors": n_err, "blocks_without_error": missed,
                           "coverage": cov,
                           "result": "PASS" if mut_ok else "FAIL"}
    say(f"MUTATION: {len(cov)} blocks, {n_err} errors, blocks_without_error {missed}, "
        f"result {'PASS' if mut_ok else 'FAIL'}")
    if not mut_ok:
        ok = False

    results["result"] = "PASS" if ok else "FAIL"
    (HERE / "lean_build.json").write_text(json.dumps(results, indent=1) + "\n")
    (HERE / "build.out").write_text("\n".join(log) + "\n")
    say(f"W2A LEAN BUILD: {results['result']}")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
