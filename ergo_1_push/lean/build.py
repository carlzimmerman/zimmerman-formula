#!/usr/bin/env python3
"""Fresh standalone build of the ERGO1 Lean certificate.

Compiles from source into a temporary directory against the repository's pinned
Mathlib cache, checks the exact captured axiom lists, rejects holes/extra axioms,
and requires every false twin to fail. Nothing is written into the Mathlib project.
"""

import hashlib
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ERGO = HERE.parent
REPO = ERGO.parent
KIT = REPO / "fable_independent_2026" / "lean_2026"
RUN = ERGO / "run"
MAIN = HERE / "GravityFirstPrinciples.lean"
MUTANT = HERE / "GravityMUTATE.lean"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}

EXPECTED = [
    "freeEnergy_hasDerivAt", "stationary_iff_balance", "freeEnergy_gap",
    "stationary_unique_minimizer", "calmRoot_zero", "calmRoot_nonneg", "calmRoot_pos",
    "calmRoot_balance", "eq_calmRoot_of_balance", "calmRoot_lt_inv_mul",
    "inv_mul_lower_bound", "ceiling_iff_b_eq_one", "family_without_ceiling",
    "exists_unique_calm_minimizer", "global_minimizer_eq_calmRoot",
    "exists_unique_global_minimizer", "formB_of_balance",
    "formB_cross_multiplied", "calm_exact_bounds", "exact_btfr",
    "exact_btfr_correction", "a0line_btfr_correction", "formB_not_a0line",
    "edge_pulls", "shell_baryon_ratio", "edge_shell_ratio", "edge_radius_sq",
    "certified_static_chain", "static_premises_nonvacuous", "edge_premises_nonvacuous",
    "zimmermanZ_pos",
    "zimmermanZ_sq", "kappa_half_of_vacuumLengthLaw",
    "vacuumLengthLaw_of_kappa_half", "a0_eq_cH_div_Z",
    "no_sds_horizon_at_vacuum_length", "vacuum_premises_nonvacuous",
    "certified_vacuum_chain", "certified_static_vacuum_chain",
]


def strip_comments(src):
    """Remove nested Lean block comments and line comments for a source audit."""
    out, i, depth = [], 0, 0
    while i < len(src):
        if src.startswith("/-", i):
            depth += 1
            i += 2
        elif src.startswith("-/", i) and depth:
            depth -= 1
            i += 2
        elif depth == 0 and src.startswith("--", i):
            j = src.find("\n", i)
            i = len(src) if j < 0 else j
        else:
            if depth == 0:
                out.append(src[i])
            i += 1
    if depth:
        raise ValueError("unclosed block comment")
    return "".join(out)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_log(path, text):
    """Compiler output is evidence; trim only trailing line whitespace."""
    path.write_text("\n".join(line.rstrip() for line in text.splitlines()) + "\n")


def mutant_coverage(path, compiler_output):
    """Require every declared false twin to fail inside its own source block.

    A global non-zero exit is insufficient: one false theorem could become
    provable while its siblings keep the file red. Lean diagnostics carry
    line numbers, so map each error to the enclosing theorem block.
    """
    lines = path.read_text().splitlines()
    starts = []
    for i, line in enumerate(lines, start=1):
        m = re.match(r"\s*theorem\s+([A-Za-z0-9_'.]+)", line)
        if m:
            starts.append((m.group(1), i))
    blocks = {}
    for idx, (name, start) in enumerate(starts):
        end = starts[idx + 1][1] - 1 if idx + 1 < len(starts) else len(lines)
        blocks[name] = (start, end)
    error_lines = {int(x) for x in re.findall(
        re.escape(path.name) + r":(\d+):\d+: error:", compiler_output)}
    return {name: any(start <= line <= end for line in error_lines)
            for name, (start, end) in blocks.items()}


def main():
    RUN.mkdir(exist_ok=True)
    lean = subprocess.run(["elan", "which", "lean"], cwd=KIT, check=True,
                          capture_output=True, text=True).stdout.strip()
    libs = subprocess.run(["lake", "env", "printenv", "LEAN_PATH"], cwd=KIT,
                          check=True, capture_output=True, text=True).stdout.strip()
    scratch = Path.home() / ".hermes" / "cache" / "scratch"
    scratch.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(prefix="ergo1_lean_", dir=scratch))
    env = {**os.environ, "LEAN_PATH": os.pathsep.join([str(tmp), libs]),
           "LEAN_NUM_THREADS": "2"}

    def compile_file(path, outname):
        cmd = [lean, "-R", str(HERE), "-o", str(tmp / outname), str(path)]
        r = subprocess.run(cmd, cwd=KIT, env=env, capture_output=True, text=True,
                           timeout=900)
        return r.returncode, r.stdout + r.stderr

    main_rc, main_out = compile_file(MAIN, "GravityFirstPrinciples.olean")
    write_log(RUN / "lean_main.out", main_out)
    (RUN / "lean_main.exit").write_text(f"{main_rc}\n")

    captures = {}
    for name, axioms in re.findall(r"'([^']+)' depends on axioms: \[(.*?)\]", main_out):
        captures[name] = [] if not axioms.strip() else [x.strip() for x in axioms.split(",")]
    short = {name.rsplit(".", 1)[-1]: ax for name, ax in captures.items()}
    bad_axioms = {name: ax for name, ax in short.items() if not set(ax) <= ALLOWED}
    missing = [name for name in EXPECTED if name not in short]

    source = strip_comments(MAIN.read_text())
    forbidden = sorted(set(re.findall(r"\b(sorry|admit|axiom|native_decide|unsafe)\b", source)))
    main_ok = (main_rc == 0 and not missing and not bad_axioms and not forbidden
               and "sorryAx" not in main_out)

    extension_specs = [
        ("ceiling_general", HERE / "CeilingGeneral.lean", "CeilingGeneral.olean",
         ["ceilingValue_natural", "ceiling_eq_natural_at_one"]),
        ("shell_lensing", HERE / "ShellLensing.lean", "ShellLensing.olean",
         ["shellSigma_from_surface_density", "shellSigma_center",
          "shellEnclosedMass_zero", "hasDerivAt_shellEnclosedMass",
          "integral_shellSigma", "shellMeanSurfaceDensity_formula"]),
    ]
    extensions = {}
    extensions_ok = True
    for ext_name, ext_path, out_name, expected_names in extension_specs:
        ext_rc, ext_out = compile_file(ext_path, out_name)
        write_log(RUN / f"lean_{ext_name}.out", ext_out)
        (RUN / f"lean_{ext_name}.exit").write_text(f"{ext_rc}\n")
        ext_captures = {}
        for name, axioms in re.findall(
                r"'([^']+)' depends on axioms: \[(.*?)\]", ext_out):
            ext_captures[name] = ([] if not axioms.strip()
                                 else [x.strip() for x in axioms.split(",")])
        ext_short = {name.rsplit(".", 1)[-1]: ax
                     for name, ax in ext_captures.items()}
        ext_bad = {name: ax for name, ax in ext_short.items()
                   if not set(ax) <= ALLOWED}
        ext_missing = [name for name in expected_names if name not in ext_short]
        ext_source = strip_comments(ext_path.read_text())
        ext_forbidden = sorted(set(re.findall(
            r"\b(sorry|admit|axiom|native_decide|unsafe)\b", ext_source)))
        ext_ok = (ext_rc == 0 and not ext_missing and not ext_bad
                  and not ext_forbidden and "sorryAx" not in ext_out)
        extensions[ext_name] = {
            "exit": ext_rc, "captured_theorems": len(ext_short),
            "expected_theorems": len(expected_names), "missing": ext_missing,
            "captured_names": sorted(ext_short), "bad_axioms": ext_bad,
            "forbidden_source_tokens": ext_forbidden,
            "source_sha256": sha(ext_path), "result": "PASS" if ext_ok else "FAIL",
        }
        extensions_ok = extensions_ok and ext_ok

    extension_mutation_specs = [
        ("ceiling_general_mutate", HERE / "CeilingGeneralMUTATE.lean",
         "CeilingGeneralMUTATE.olean", 1),
        ("shell_lensing_mutate", HERE / "ShellLensingMUTATE.lean",
         "ShellLensingMUTATE.olean", 2),
    ]
    extension_mutations = {}
    extension_mutations_ok = True
    for mut_name, mut_path, out_name, min_errors in extension_mutation_specs:
        m_rc, m_out = compile_file(mut_path, out_name)
        write_log(RUN / f"lean_{mut_name}.out", m_out)
        (RUN / f"lean_{mut_name}.exit").write_text(f"{m_rc}\n")
        m_errors = len(re.findall(r"error:", m_out))
        m_cov = mutant_coverage(mut_path, m_out)
        m_missing = sorted(name for name, hit in m_cov.items() if not hit)
        m_ok = (m_rc != 0 and m_errors >= min_errors
                and len(m_cov) == min_errors and not m_missing)
        extension_mutations[mut_name] = {
            "exit": m_rc, "error_lines": m_errors,
            "required_error_lines": min_errors,
            "mutant_count": len(m_cov),
            "mutants_without_errors": m_missing,
            "source_sha256": sha(mut_path),
            "result": "PASS" if m_ok else "FAIL",
        }
        extension_mutations_ok = extension_mutations_ok and m_ok

    mut_rc, mut_out = compile_file(MUTANT, "GravityMUTATE.olean")
    write_log(RUN / "lean_mutate.out", mut_out)
    (RUN / "lean_mutate.exit").write_text(f"{mut_rc}\n")
    mut_errors = len(re.findall(r"error:", mut_out))
    mut_cov = mutant_coverage(MUTANT, mut_out)
    mut_missing = sorted(name for name, hit in mut_cov.items() if not hit)
    mutate_ok = (mut_rc != 0 and mut_errors >= 10 and len(mut_cov) == 10
                 and not mut_missing)

    report = {
        "main": {
            "exit": main_rc, "captured_theorems": len(short),
            "expected_theorems": len(EXPECTED), "missing": missing,
            "captured_names": sorted(short),
            "bad_axioms": bad_axioms, "forbidden_source_tokens": forbidden,
            "source_sha256": sha(MAIN),
        },
        "mutate": {
            "exit": mut_rc, "error_lines": mut_errors,
            "required": "non-zero exit and at least one error in every false twin",
            "mutant_count": len(mut_cov),
            "mutants_with_errors": sorted(mut_cov),
            "mutants_without_errors": mut_missing,
            "source_sha256": sha(MUTANT),
        },
        "extensions": extensions,
        "extension_mutations": extension_mutations,
        "total_captured_theorems": len(short) + sum(
            e["captured_theorems"] for e in extensions.values()),
        "temporary_build_dir": str(tmp),
        "result": ("PASS" if main_ok and mutate_ok and extensions_ok
                  and extension_mutations_ok else "FAIL"),
    }
    (RUN / "lean_build.json").write_text(json.dumps(report, indent=2) + "\n")
    print(f"MAIN exit={main_rc} captured={len(short)}/{len(EXPECTED)} "
          f"missing={len(missing)} bad_axioms={len(bad_axioms)} forbidden={forbidden}")
    for ext_name, ext in extensions.items():
        print(f"{ext_name.upper()} exit={ext['exit']} "
              f"captured={ext['captured_theorems']}/{ext['expected_theorems']} "
              f"missing={len(ext['missing'])} bad_axioms={len(ext['bad_axioms'])} "
              f"forbidden={ext['forbidden_source_tokens']} result={ext['result']}")
    print(f"MUTATE exit={mut_rc} errors={mut_errors} (must fail)")
    for mut_name, mut in extension_mutations.items():
        print(f"{mut_name.upper()} exit={mut['exit']} errors={mut['error_lines']} "
              f"(must fail) result={mut['result']}")
    print("LEAN BUILD:", report["result"])
    if not main_ok:
        print(main_out[-12000:])
    if not mutate_ok:
        print(mut_out[-6000:])
    return (0 if main_ok and mutate_ok and extensions_ok
            and extension_mutations_ok else 1)


if __name__ == "__main__":
    raise SystemExit(main())