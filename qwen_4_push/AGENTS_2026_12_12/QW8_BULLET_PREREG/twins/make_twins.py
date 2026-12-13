#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
make_twins.py -- writes the mutation twins and the legal controls for QW8_BULLET_PREREG
from QW8_BULLET_PREREG_results.json.

Every twin mutates exactly ONE thing that FROZEN_CRITERIA.md section 7 names; every
control differs from the deliverable only in a legal way (key order, an extra field, a
duplicate legal row).  bullet_prereg_check.py must exit NON-zero on every twins/*.json
and ZERO on every twins/controls/*.json.
"""
import copy
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.join(HERE, "..", "QW8_BULLET_PREREG_results.json")
OUT_T = os.path.join(HERE)
OUT_C = os.path.join(HERE, "controls")


def load():
    return json.load(open(BASE, encoding="utf-8"))


def dump(obj, path, sort_keys=False):
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, indent=1, sort_keys=sort_keys)


def find_verdict(d, system, model, footing):
    for v in d["verdicts"]:
        if v["system"] == system and v["model"] == model and v["footing"] == footing:
            return v
    raise KeyError((system, model, footing))


os.makedirs(OUT_C, exist_ok=True)
made = []

# ------------------------------------------------------------------ twins (must FAIL)
d = load()
v = find_verdict(d, "bullet_main", "FORM_B", "canonical")
v["c1"] = "PASS"                                  # T1: Form B marked PASS on the Bullet
dump(d, os.path.join(OUT_T, "T1_formB_marked_pass.json"))
made.append("T1_formB_marked_pass.json")

d = load()
v = find_verdict(d, "bullet_main", "CONDENSATE", "canonical")
v["c1_value"]["offset"] = -30.0                   # T2: condensate offset sign flipped
dump(d, os.path.join(OUT_T, "T2_condensate_sign_flipped.json"))
made.append("T2_condensate_sign_flipped.json")

d = load()
d["apertures_300kpc"]["pooled|K1|BCG1"] = {"M_bar": 1.0, "M_ph": 1.0, "M_tot": 2.0}
d["amplitude"]["A2"]["pooled|K1|BCG1"] = {"M_tot": 2.0, "M_obs": 3.5e14, "ratio": 5.7e-15}
dump(d, os.path.join(OUT_T, "T3_footings_pooled.json"))
made.append("T3_footings_pooled.json")

d = load()
d["input_provenance"]["plummer_model"]["carrier"] = ""    # T4: input with no carrier
dump(d, os.path.join(OUT_T, "T4_uncarried_input.json"))
made.append("T4_uncarried_input.json")

d = load()
d["amplitude"]["A1"]["BCG1"]["ratio"] *= 1.01             # T5: ratio vs its own masses
dump(d, os.path.join(OUT_T, "T5_amplitude_arithmetic.json"))
made.append("T5_amplitude_arithmetic.json")

d = load()
d["a_c_max_kpc"] = 480.0                                  # T6: a_c_max above the passing set
dump(d, os.path.join(OUT_T, "T6_ac_max_overstated.json"))
made.append("T6_ac_max_overstated.json")

d = load()
d["frozen_thresholds"]["z_gal_kpc"] = 50.0                # T7: pass rule softened
dump(d, os.path.join(OUT_T, "T7_threshold_softened.json"))
made.append("T7_threshold_softened.json")

# --------------------------------------------------------------- controls (must PASS)
d = load()
dump(d, os.path.join(OUT_C, "CTL1_baseline.json"))
made.append("controls/CTL1_baseline.json")

d = load()
dump(d, os.path.join(OUT_C, "CTL2_reordered_keys.json"), sort_keys=True)
made.append("controls/CTL2_reordered_keys.json")

d = load()
d["legal_note"] = "an extra top-level field the frozen rules do not read"
d["verdicts"][0]["legal_note"] = "an extra per-row note"
dump(d, os.path.join(OUT_C, "CTL3_extra_legal_field.json"))
made.append("controls/CTL3_extra_legal_field.json")

d = load()
d["verdicts"].append(copy.deepcopy(d["verdicts"][-1]))    # CTL4: a duplicate legal row
dump(d, os.path.join(OUT_C, "CTL4_extra_legal_row.json"))
made.append("controls/CTL4_extra_legal_row.json")

d = load()
d["checks"].append({"id": "CTL5-note", "ok": True, "detail": "a legal extra check entry"})
dump(d, os.path.join(OUT_C, "CTL5_extra_legal_check.json"))
made.append("controls/CTL5_extra_legal_check.json")

print("wrote:")
for m in made:
    print("  twins/" + m)
