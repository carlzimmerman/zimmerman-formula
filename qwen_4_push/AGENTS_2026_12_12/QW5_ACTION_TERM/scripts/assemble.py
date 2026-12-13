#!/usr/bin/env python3
"""QW5_ACTION_TERM -- merge the three derivations into the lane's results file.

Reads channels.json, targets.json, minterm.json (all written by this lane's scripts).
Writes QW5_ACTION_TERM_results.json with a 'frozen_view' block: exactly the fields the
frozen checker (check.py) tests, so a twin is a one-field mutation of this file.

Run from the repository root:
    python3 -B qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/scripts/assemble.py

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import json
import os

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load(n):
    with open(os.path.join(LANE, n)) as fh:
        return json.load(fh)


CH = load("channels.json")
TG = load("targets.json")
MT = load("minterm.json")

feet = ("canonical", "alt")

# the frozen_view
view = {
    "lane": "QW5_ACTION_TERM",
    "wave": "2026-12-12",
    "word": MT["word"],
    "scoped_beside": MT["scoped_beside"],
    "channels": {
        "ids": ["CH1", "CH2", "CH3a", "CH3b", "CH4", "CH5"],
        "entries": {
            "CH1": {"flux": "0", "exact_zero": True},
            "CH2": {"flux": "0", "exact_zero": True},
            "CH3a": {"flux": "4*pi*x_s^2*N(x_s)*(Xdot_s - V(x_s))", "exact_zero": False,
                     "exact_zero_at_material": True},
            "CH3b": {"flux": "0 (as a charge flux)", "exact_zero": True,
                     "carrier_boundary_term": "C_x/(eta^2 x^2)"},
            "CH4": {"flux": "0", "exact_zero": True},
            "CH5": {"flux": "0", "exact_zero": True},
        },
    },
    "numbers": {
        "M_b_Msun": TG["inputs"]["M_b_Msun"],
        "share_X": TG["inputs"]["share_X"],
        "targets": {f: {"C_law_over_Mb": TG["targets"][f]["C_law_over_Mb"],
                        "C_law_over_Mb_precise": TG["targets"][f]["C_law_over_Mb_precise"],
                        "Q_req_Mb": TG["targets"][f]["Q_req_Mb"],
                        "Q_req_Msun": TG["targets"][f]["Q_req_Msun"],
                        "Q_req_stored_Msun": TG["targets"][f]["Q_req_stored_Msun"],
                        "frozen_ceiling": TG["targets"][f]["frozen_ceiling_share_over_Claw"],
                        "charitable": TG["targets"][f]["charitable_target"],
                        "charitable_stored": TG["targets"][f]["charitable_stored"]}
                    for f in feet},
        "delivery": {f: {"device_delivered_Mb": TG["delivery"][f]["device_delivered_Mb"],
                         "device_over_Qreq": TG["delivery"][f]["device_delivered_over_Qreq"],
                         "shortfall_factor": TG["delivery"][f]["shortfall_factor"],
                         "fold_bound_over_Qreq": TG["delivery"][f]["fold_bound_over_Qreq"],
                         "fold_measured_Mb": TG["delivery"][f]["fold_measured_Mb"],
                         "fold_measured_over_Qreq": TG["delivery"][f]["fold_measured_over_Qreq"],
                         "D_fold": TG["delivery"][f]["D_fold_device"],
                         "D_bar": TG["delivery"][f]["D_bar"],
                         "closed_loop_rel": TG["delivery"][f]["closed_loop_rel"]}
                     for f in feet},
        "donor": {f: {"debit_Mb": TG["donor"][f]["debit_Mb"],
                      "donor_stock_Mb": TG["donor"][f]["donor_stock_Mb"],
                      "patch_supply_Mb": TG["donor"][f]["patch_supply_Mb"],
                      "ledger_residual_Mb": abs(TG["donor"][f]["ledger_residual_Mb"]),
                      "counted_once": TG["donor"][f]["counted_once"]} for f in feet},
        "ceilings": TG["ceilings"],
        "geometry": {f: {"x_R3_in_rM": TG["geometry"][f]["x_R3_in_rM"],
                         "delta_p": TG["geometry"][f]["delta_p"]} for f in feet},
        "energy": {f: {"delta_E_J": TG["energy"][f]["delta_E_J"],
                       "delta_E_over_binding": TG["energy"][f]["delta_E_over_binding"],
                       "t_form_Gyr": TG["energy"][f]["t_form_Gyr"],
                       "rate_Msun_per_yr": TG["energy"][f]["rate_Msun_per_yr"]} for f in feet},
    },
    "phantom": {"cW_shell": 1, "cW_field": 1},
    "minterm": {
        "exact_form": MT["part2"]["exact_form"],
        "divergence_form": MT["part2"]["divergence_form"],
        "symmetry": MT["part2"]["symmetry"],
        "amplitude": MT["part2"]["amplitude"],
        "tests": {k: v["verdict"] for k, v in MT["tests"].items()},
        "seven_costs": {k: {"kind": v["kind"], "cost": v["cost"],
                            "ratio_to_margin": v["ratio_to_margin"],
                            "witness": v["witness"]} for k, v in MT["seven_costs"].items()},
        "postulates": {k: {"name": v["name"], "statement": v["statement"],
                           "falsifier": v["falsifier"]} for k, v in MT["postulates"].items()},
        "jcl1_conditions": MT["jcl1_conditions"],
    },
    "claims": {
        "source_total": 0.0,
        "fold_delivers_Qreq": False,
        "action_supplies_D3_ge_1": False,
        "static_residue": 0.0,
        "transient": True,
        "channel_max_fraction": {
            f: max(r["fraction_of_Qreq"] for r in TG["channel_table"][f]) for f in feet},
    },
    "provenance": {
        "inputs": TG["inputs"]["sources"],
        "scripts": ["scripts/channels.py", "scripts/targets.py", "scripts/minterm.py",
                    "scripts/assemble.py", "scripts/check.py"],
        "no_network": True,
        "termination": TERM,
    },
    "_termination": TERM,
}

out = {
    "lane": "QW5_ACTION_TERM",
    "wave": "2026-12-12",
    "word": MT["word"],
    "frozen_view": view,
    "channels_full": {k: CH[k] for k in ("CH1", "CH2", "CH3a", "CH3b", "CH4", "CH5")},
    "channels_summary": CH["summary"],
    "lemma": CH["C_lemma"],
    "phantom": CH["D_phantom"],
    "targets_full": TG["targets"],
    "delivery_full": TG["delivery"],
    "donor_full": TG["donor"],
    "energy_full": TG["energy"],
    "minterm_full": MT,
    "_termination": TERM,
}

p = os.path.join(LANE, "QW5_ACTION_TERM_results.json")
with open(p, "w") as fh:
    json.dump(out, fh, indent=1, sort_keys=True)
print("wrote", os.path.relpath(p, os.path.dirname(os.path.dirname(os.path.dirname(LANE)))))
print(TERM)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
