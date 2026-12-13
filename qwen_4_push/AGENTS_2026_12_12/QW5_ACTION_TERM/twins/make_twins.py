#!/usr/bin/env python3
"""QW5_ACTION_TERM -- build the six twins from the lane's own results file.

Each twin is a ONE-FIELD mutation of the frozen_view; each must be caught by the frozen
checker on the test it is named after. The twins are written to twins/TW*.json and are not
results: they exist to fail.

Run from the repository root:
    python3 -B qwen_4_push/AGENTS_2026_12_12/QW5_ACTION_TERM/twins/make_twins.py

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import copy
import json
import os

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
LANE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TW = os.path.dirname(os.path.abspath(__file__))

with open(os.path.join(LANE, "QW5_ACTION_TERM_results.json")) as fh:
    base = json.load(fh)

TWINS = {
    "TW1_drop_channel": ("T_K_COMPLETE", "drop the CH5 (Xdot^2 kinetic) channel from the table"),
    "TW2_double_flux": ("T_K_PHANTOM", "coefficient 2 on W' in the shell equation (the double phantom)"),
    "TW3_unmatch_ledger": ("T_K_DIPOLE", "the source with no sink: int Sigma dV = Q_req, not 0"),
    "TW4_fold_delivers": ("T_K_FOLD", "claim the fold channel delivers Q_req"),
    "TW5_action_supplies": ("T_K_ACTION", "claim the existing action delivers D_3 >= 1"),
    "TW6_steady_source": ("T_K_TRANSIENT", "the minimal term with a steady (non-transient) source"),
}


def mutate(name, c):
    v = c["frozen_view"]
    if name == "TW1_drop_channel":
        v["channels"]["ids"] = [i for i in v["channels"]["ids"] if i != "CH5"]
        v["channels"]["entries"].pop("CH5", None)
    elif name == "TW2_double_flux":
        v["phantom"]["cW_shell"] = 2
    elif name == "TW3_unmatch_ledger":
        v["claims"]["source_total"] = 3.5583
    elif name == "TW4_fold_delivers":
        v["claims"]["fold_delivers_Qreq"] = True
    elif name == "TW5_action_supplies":
        v["claims"]["action_supplies_D3_ge_1"] = True
    elif name == "TW6_steady_source":
        v["claims"]["transient"] = False
        v["claims"]["static_residue"] = 17.2967
    else:
        raise SystemExit("unknown twin " + name)
    return c


def main():
    for name, (test, why) in TWINS.items():
        c = mutate(name, copy.deepcopy(base))
        c["twin"] = {"id": name, "must_fail": test, "mutation": why,
                     "note": "a twin is not a result; it must be rejected by the frozen checker"}
        c["_termination"] = TERM
        p = os.path.join(TW, name + ".json")
        with open(p, "w") as fh:
            json.dump(c, fh, indent=1, sort_keys=True)
        print("wrote twins/%s.json  (must fail %s: %s)" % (name, test, why))
    print(TERM)


if __name__ == "__main__":
    main()
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
