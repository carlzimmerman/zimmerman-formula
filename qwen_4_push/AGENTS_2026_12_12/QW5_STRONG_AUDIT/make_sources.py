#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Generate SOURCES.md for QW5_STRONG_AUDIT: every record file read, with its commit pin.

Untracked files (not in HEAD) get UNTRACKED + sha256; they are the worktree-only sources
reported in DEPARTURES D3. Lane files are listed separately as this lane's own outputs.
Run from the repository root:
  python3 qwen_4_push/AGENTS_2026_12_12/QW5_STRONG_AUDIT/make_sources.py
"""
import hashlib
import os
import subprocess

TERM = "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))

RECORD = [
    "qwen_4_push/AGENTS_2026_12_11/BRIEF.md",
    "qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md",
    "qwen_4_push/AGENTS_2026_12_12/WAVE5.md",
    "qwen_4_push/AGENTS_2026_12_12/CODEX_HINTS_2026_12_12.md",
    "qwen_4_push/AGENTS_2026_12_12/FINAL_CLOSURE_2026_12_12.md",
    "qwen_4_push/AGENTS_2026_12_12/QW5_QCD_DE_JOIN/FROZEN_CRITERIA.md",
    "qwen_4_push/AGENTS_2026_12_12/QW5_QCD_DE_JOIN/REPORT.md",
    "kappa_closure/k05_is_32pi_special.py",
    "kappa_closure/k05_is_32pi_special.out",
    "kappa_closure/k05_is_32pi_special_results.json",
    "kappa_closure/k03_half_vs_two_pi_precision.py",
    "horizon_cluster_2026_11_05/THEORY.md",
    "horizon_cluster_2026_11_05/STATUS.md",
    "horizon_cluster_2026_11_05/records/HC011_MATH_ANSWER.md",
    "sonnet55_push/puzzle_32pi/README.md",
    "opus_48_extended_research/papers/DESITTER_GAUGE_MOND_SCALE.md",
    "opus_48_extended_research/reviews/NGEN_INDEX_OVER_HH_SADDLE_2026-06-15.md",
    "opus_48_extended_research/press/HYPOTHETICAL_WIRED_wired.md",
    "fine_structure_puzzle/README.md",
    "fine_structure_puzzle/STATUS.md",
    "fine_structure_puzzle/atomic_bridge/scalar_bridge/REPORT.md",
    "fine_structure_puzzle/atomic_bridge/scalar_bridge/contract.json",
    "fine_structure_puzzle/atomic_bridge/scalar_bridge/SELF_REVIEW.md",
    "fine_structure_puzzle/atomic_bridge/qcd_mass/REPORT.md",
    "fine_structure_puzzle/qcd_prediction/REPORT.md",
    "fine_structure_puzzle/qcd_physical_matching/vacuum_response/REPORT.md",
    "fine_structure_puzzle/qcd_sea_curvature/coordinator/LATEST_QCD_DE_CHECK.md",
    "fable_independent_2026/L40_RIGIDITY.md",
    "closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/README.md",
    "closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_one_postulate_and_the_32pi_2026.tex",
    "particle_path_a/PA4_vacuum_scale_coincidence/RESULT.md",
    "ai_slop/research/QCD_SCALE_DERIVATION.md",
    "ai_slop/research/Z2_FRAMEWORK_EXPLAINED.md",
    "ai_slop/research/MASTER_SUMMARY.md",
    "README.md",
    "RETRACTIONS.md",
    "STANDING.md",
    "covariant_push_2026_10_22/V3_FULL_PICTURE.md",
    "why_4_puzzle/W4_04_microscopic_normalization/PROOF.md",
    "prep_2026/oneloop_finite/FINITE_RESULT.md",
]


def git(args):
    r = subprocess.run(["git"] + args, cwd=REPO, capture_output=True, text=True)
    return r.stdout.strip(), r.returncode


def main():
    lines = ["# QW5_STRONG_AUDIT — SOURCES", "",
             "Every record file read by this lane, with its commit pin at audit time",
             "(HEAD `%s`). A file marked UNTRACKED is present in the worktree but not in HEAD;"
             % git(["rev-parse", "--short", "HEAD"])[0],
             "its sha256 is given instead. Lane deliverables are listed separately.", "",
             "| file | commit | date | status |", "|---|---|---|---|"]
    for p in RECORD:
        full = os.path.join(REPO, p)
        exists = os.path.exists(full)
        h, rc = git(["log", "-1", "--format=%h", "--", p])
        d, _ = git(["log", "-1", "--format=%ad", "--date=short", "--", p])
        r = subprocess.run(["git", "cat-file", "-e", "HEAD:" + p], cwd=REPO, capture_output=True)
        if not exists:
            lines.append("| `%s` | — | — | MISSING |" % p)
        elif r.returncode != 0:
            sha = hashlib.sha256(open(full, "rb").read()).hexdigest()
            lines.append("| `%s` | UNTRACKED | — | worktree only; sha256 `%s` |" % (p, sha))
        else:
            lines.append("| `%s` | `%s` | %s | in HEAD |" % (p, h or "?", d or "?"))
    lines += ["", "## Lane deliverables (this lane's own; not record sources)", "",
              "FROZEN_CRITERIA.md · REPORT.md · DEPARTURES.md · SOURCES.md · claims.json ·",
              "build_claims.py · strong_audit_checks.py · run_k05_rerun.py ·",
              "strong_audit_results.json · k05_repro_results.json · captures/ · twins/ · controls/", "",
              "Scratch (`_scratch/k05_rerun/`, copies of k05 and k03) is not committed.", "",
              "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word."]
    with open(os.path.join(HERE, "SOURCES.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("wrote SOURCES.md with %d record files" % len(RECORD))
    print(TERM)


if __name__ == "__main__":
    main()

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
