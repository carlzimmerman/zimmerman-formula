#!/usr/bin/env python3
"""
CHARGE_TOP / part 4 --- merge the lane's outputs into numbers.json.

Reads (this folder): charge_top_action.json, charge_top_numbers.json, charge_top_verify.json,
and the Lean transcripts CHARGE_TOP_lean.out / CHARGE_TOP_MUTATE_lean.out.
Writes numbers.json with the sha256 of every component, the theorem count, and the axiom audit.
No network.  kappa = 1/2 and 5.41 remain FITTED.
"""
import hashlib
import json
import os

os.chdir(os.path.dirname(os.path.abspath(__file__)))

FILES = ["charge_top_action.py", "charge_top_numbers.py", "charge_top_verify.py",
         "charge_top_action.json", "charge_top_numbers.json", "charge_top_verify.json",
         "CHARGE_TOP.lean", "CHARGE_TOP_MUTATE.lean",
         "CHARGE_TOP_lean.out", "CHARGE_TOP_MUTATE_lean.out",
         "charge_top_action.out", "charge_top_numbers.out", "charge_top_verify.out",
         "charge_top_action_MUTATE.json", "charge_top_numbers_MUTATE.json", "charge_top_verify_MUTATE.json",
         "charge_top_action_MUTATE.out", "charge_top_numbers_MUTATE.out",
         "charge_top_verify_MUTATE.out"]


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


comp = {}
for p in FILES:
    if os.path.exists(p):
        comp[p] = sha(p)

act = json.load(open("charge_top_action.json"))
num = json.load(open("charge_top_numbers.json"))
ver = json.load(open("charge_top_verify.json"))

lean_out = open("CHARGE_TOP_lean.out").read()
lean_mut = open("CHARGE_TOP_MUTATE_lean.out").read()
n_axiom_lines = lean_out.count("depends on axioms")
clean_axioms = ("sorryAx" not in lean_out and "propext" in lean_out)
mut_errors = lean_mut.count("error:")
mut_theorems = sum(1 for ln in open("CHARGE_TOP_MUTATE.lean") if ln.lstrip().startswith("theorem "))

out = {
    "lane": "CHARGE_TOP (wave 8, lane 2)",
    "date": "2026-12-09",
    "question": ("can a topological or quantized charge selection fix the share 5.41 in the one-object "
                 "U(1) modulus with V = mu^2 sigma^2/2, without an amplitude-fixing quartic?"),
    "word": "NO SELECTION --- G0b stays FAILS (no gate word changes)",
    "standing": {
        "kappa": "1/2 FITTED",
        "share_5_41": "FITTED",
        "g0b": "FAILS (record's word stands)",
        "adopts_nothing": True,
        "footings": "canonical a0 = 9.3603e-11 / alt 1.1312e-10 m s^-2, never pooled",
        "network": False,
        "gate_words_changed": 0,
    },
    "master_theorem": {
        "statement": ("R = rho_d/rho_b = (n_d/n_b)(m_d/m_p).  Quantization acts on n_d/n_b only; "
                      "for every integer q there is a mass m_d = R m_p/q.  Hence no quantization of the "
                      "charge can fix R unless the mass ratio is independently fixed --- and in the "
                      "one-object action family the mass is mu, free above the CJ1 bound."),
        "topological_blindness": ("any functional T of theta alone is invariant under sigma -> lambda sigma, "
                                  "while the charge scales by lambda^2: no F with Q = F(T)"),
        "consequence": "all five candidate selections either fix nothing, or rename the fit",
    },
    "share": num["numbers"].get("share", {}),
    "cmb": {"CJ1_line": "c_s^2 <= 1e-6",
            "mu_threshold_eV": 1.0561230051499905e-24,
            "quartic_bound_beta_s2_over_mu2": 1.333334666668e-06,
            "O1_quartic_over_line": 428571.4285714286},
    "routes": num["numbers"],
    "verdict_table": num["numbers"]["verdict_table"],
    "delivery": num["numbers"]["delivery"],
    "checks": {"action": act["checks"], "numbers": num["checks"], "verify": ver["checks"],
               "totals": {"action": len(act["checks"]), "numbers": len(num["checks"]),
                          "verify": len(ver["checks"])}},
    "lean": {"theorems": n_axiom_lines, "axiom_lines": n_axiom_lines, "clean_axioms": clean_axioms,
             "zero_sorry": "sorryAx" not in lean_out, "mutant_errors": mut_errors,
             "mutant_theorems": mut_theorems,
             "mutant_exit": f"1 ({mut_theorems} false twins, {mut_errors} errors)"},
    "components": comp,
}
with open("numbers.json", "w") as f:
    json.dump(out, f, indent=1)
print(f"wrote numbers.json  ({len(comp)} components hashed)")
print(f"lean: {n_axiom_lines} theorems, clean axioms = {clean_axioms}, mutant errors = {mut_errors}")
