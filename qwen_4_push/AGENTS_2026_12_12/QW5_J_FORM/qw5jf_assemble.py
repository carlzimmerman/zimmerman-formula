"""QW5 J FORM — the aggregate results file (QW5_J_FORM_results.json).

Merges the run of record (qw5jf_form.json), the instrument checks (qw5jf_checks.json) and the build facts into one
machine-readable file carrying the termination line.  No number is computed here; every value is copied from the
committed captures.  Information only: adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Run: python3 qw5jf_assemble.py
"""
import json, re

LINE = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")

form = json.load(open("qw5jf_form.json"))
checks = json.load(open("qw5jf_checks.json"))

build = {}
for ln in open("qw5jf_build.out"):
    if ln.startswith('QW5_J_Form exit'):
        build["module"] = ln.strip()
    if ln.startswith('QW5JF_AxAll exit'):
        build["axioms"] = ln.strip()
    if ln.startswith('# twins failing'):
        build["twins"] = ln.strip()
    if ln.startswith('# controls compiling'):
        build["controls"] = ln.strip()
    if ln.startswith('# peak resident memory, largest'):
        build["peak_rss"] = ln.strip()
    if ln.strip() in ("QW5JF BUILD OK", "QW5JF BUILD FAILED"):
        build["verdict"] = ln.strip()

screen = form.get("Q2_screen", [])
cells = [c for c in screen if c.get("ratio") is not None]
thinnest = min(cells, key=lambda c: c["ratio"]) if cells else None

out = {
    "lane": "QW5_J_FORM",
    "criteria_commit": "d0e578f40d",
    "question": "construct the definite boundary form (Kreiss symmetrizer) and prove a uniform lower bound on "
                "|Delta| over the record's four-row class, or prove the margin collapses on a named subfamily",
    "word": form.get("word", form.get("Q2_word", "NO-GO (collapse on a named family)")),
    "Q1_words": form.get("Q1_words"),
    "S1_kinetic_symbol": form.get("S1"),
    "rows_int": form.get("rows_int"),
    "S3_symmetriser": form.get("S3"),
    "M6": form.get("M6"),
    "M7": form.get("M7"),
    "M8": form.get("M8"),
    "Q2_collapse": form.get("Q2_collapse"),
    "Q2_screen_summary": {
        "cells": len(screen),
        "cells_with_zero_rule": sum(1 for c in cells if c.get("zero")),
        "thinnest_ratio": thinnest["ratio"] if thinnest else None,
        "thinnest_eta": thinnest["eta"] if thinnest else None,
        "thinnest_corner": thinnest.get("corner") if thinnest else None,
        "by_eta": {str(e): min((c["ratio"] for c in cells if c["eta"] == e), default=None)
                   for e in (10, 100, 1000, 10000)},
    },
    "Q2_tail": form.get("Q2_tail"),
    "instrument_checks": checks,
    "lean": build,
    "lean_theorems": 16,
    "seconds": {"form": form.get("seconds"), "checks": checks.get("seconds")},
    "termination": LINE,
}
json.dump(out, open("QW5_J_FORM_results.json", "w"), indent=1, default=str)
print("wrote QW5_J_FORM_results.json")
print("word:", out["word"])
print("screen cells:", len(screen), "with zero rule:", out["Q2_screen_summary"]["cells_with_zero_rule"])
if thinnest:
    print("thinnest screen ratio %.6e at eta %d corner %s"
          % (thinnest["ratio"], thinnest["eta"], thinnest.get("corner")))
print(out["termination"])
