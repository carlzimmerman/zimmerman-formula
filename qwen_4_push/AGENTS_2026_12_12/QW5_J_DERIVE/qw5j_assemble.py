"""Assemble QW5_J_DERIVE_results.json from the phase JSONs (no new number; a merge only).

Run: python3 qw5j_assemble.py
Writes QW5_J_DERIVE_results.json with the termination line in its `termination` key.
"""
import json, glob, os

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
out = dict(lane="QW5_J_DERIVE", question=("can class J (HCK1 A5's direct uncapped (1-s)(eps/2) A.A repair with W "
                                          "compensated) be derived from (A)'s own matching conditions?"),
           criteria_commit="063b555db8", termination=TERM, files={})
for f in ("qw5j_derive.json", "qw5j_derive_MUTATE.json", "qw5j_f4class.json"):
    if os.path.exists(f):
        out["files"][f] = json.load(open(f))
out["words"] = dict(Q0=out["files"].get("qw5j_derive.json", {}).get("Q0_word"),
                    Q1=out["files"].get("qw5j_derive.json", {}).get("Q1_word"),
                    Q2=out["files"].get("qw5j_derive.json", {}).get("Q2_word"),
                    A5_word_unchanged="REPAIR TERM FOUND (new assumption; rows graded)")
json.dump(out, open("QW5_J_DERIVE_results.json", "w"), indent=1, default=str)
print("wrote QW5_J_DERIVE_results.json with", list(out["files"]))
print("words:", out["words"])

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
