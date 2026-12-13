#!/usr/bin/env python3
"""QW9_G13A_SHEAR_READING, script 5: assemble QW9_G13A_SHEAR_READING_results.json.

Merges the four artifacts (scan, admissibility table, label, absence) into one results JSON with the
lane word and the data provenance (sha256 of every input). Nothing is recomputed here and no word is
typed: every field is copied from the script that produced it.

kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))


def sha(rel):
    p = os.path.join(REPO, rel)
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


INPUTS = {
    "zn4_results": "rebuild_2026_10_22/ZN4_cluster_resolution/zn4_results.json",
    "klc1": "closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/klc1.json",
    "klc1_criteria": "closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/KLC1_CRITERIA.md",
    "klc1_result": "closure_2026_12_09/KLC1_kids_legacy_cluster_outer_shear_g13a/RESULT.md",
    "esh1_results": "closure_2026_11_19/ESH1_erass1_independent_shear_outer/esh1_results.json",
    "esh1_result": "closure_2026_11_19/ESH1_erass1_independent_shear_outer/RESULT.md",
    "ocs1r_results": "closure_2026_11_19/OCS1R_blind_independent_outer_shear/ocs1r_results.json",
    "ocs1r_result": "closure_2026_11_19/OCS1R_blind_independent_outer_shear/RESULT.md",
    "rt20_result": "closure_2026_11_19/RT20_red_team_outer_cluster_shear/RESULT.md",
    "prereg": "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md",
    "closure_sheet": "closure_2026_12_08/FRZ1_record_freeze/CLOSURE_SHEET.md",
    "hsb1_result": "closure_2026_12_08/HSB1_hydrostatic_bias_g13a/RESULT.md",
    "lfx1_result": "closure_2026_12_08/LFX1_like_for_like_fail_ledger/RESULT.md",
    "u_dyn_report": "qwen_4_push/AGENTS_2026_12_12/QW5_CLUSTER_U_DYN/REPORT.md",
    "fxg13_a6": "closure_2026_12_10/FXG13_g13a_fix/A6/RESULT.md",
    "vg13_result": "closure_2026_12_10/VG13_verify_g13a_flip/RESULT.md",
    "raw13_result": "closure_2026_12_09/RAW13_g13a_raw_cluster_shear/RESULT.md",
    "raw13b_result": "closure_2026_12_09/RAW13b_g13a_slope_and_emissivity/RESULT.md",
    "csc1_result": "closure_2026_12_08/CSC1_cluster_shear_joint_corner/RESULT.md",
}


def main():
    S = json.load(open(os.path.join(HERE, "se_scan.json")))
    C = json.load(open(os.path.join(HERE, "se_candidates_checked.json")))
    LP = json.load(open(os.path.join(HERE, "se_label.json")))
    AB = json.load(open(os.path.join(HERE, "se_absence.json")))
    R = {
        "lane": "QW9_G13A_SHEAR_READING",
        "wave": "qwen_4_push wave 2026-12-12",
        "lane_word": AB["lane_word"],
        "word_basis": AB["word_basis"],
        "question": "audit the whole record for an independent outer cluster-shear measurement meeting D13-B, compute the registered G13a label, state whether the row can close on existing data",
        "scan": {"tool": S["tool"], "config_sha256": S["config_sha256"],
                 "roots": len(S["config"]["roots"]), "hit_files": S["hit_files"],
                 "g_out_m3_file_count": S["g_out_m3_file_count"],
                 "g_out_m3_list_sha256": S["g_out_m3_list_sha256"],
                 "nav_subset_count": S["nav_subset_count"],
                 "data_files_with_shear_hints": len(S["data_files_with_shear_hints"]),
                 "lensing_rar_listing": S["lensing_rar_listing"]},
        "admissibility": {"tests": C["tests"],
                          "candidates": [{"id": c["id"], "family": c["family"], "survey": c["survey"],
                                          "tests": c["tests"], "verdict": c["verdict"],
                                          "failing": c["failing"], "note": c["note"]}
                                         for c in C["candidates"]],
                          "admissible": AB["admissible"],
                          "candidates_graded": AB["candidates_graded"]},
        "label": {"rule": "Z = (meas - pred)/s per h cell; PASSES iff |Z| <= 2 in both h cells at f* 0.034",
                  "cells": AB["label_cells"], "words": AB["label_on_record_inputs"],
                  "variants_klc1": {v: {f: LP["variants"][v][f] for f in ("canonical", "alt")}
                                    for v in sorted(LP["variants"])},
                  "checks": LP["checks"]},
        "absence": AB["absence"],
        "record_nearest": AB["record_nearest"],
        "beside": AB["beside"],
        "inputs_sha256": {k: sha(v) for k, v in sorted(INPUTS.items())},
        "termination": ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never "
                        "pooled; adopts nothing; changes no gate word."),
    }
    p = os.path.join(HERE, "QW9_G13A_SHEAR_READING_results.json")
    json.dump(R, open(p, "w"), indent=1, sort_keys=True)
    print("wrote %s (%d bytes); lane word %s" % (os.path.basename(p), os.path.getsize(p), R["lane_word"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
