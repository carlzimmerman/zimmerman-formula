#!/usr/bin/env python3
"""
G0B_FIRST / merge: g0b_action.json + g0b_numbers.json + g0b_verify.json -> numbers.json.

Adds the lane's header (the question, the word, the standing statements) and a file digest of
the three component JSONs so the record is traceable.  No number is invented here.
"""
import hashlib
import json
import os
import sys

# run from this folder regardless of the caller's cwd
os.chdir(os.path.dirname(os.path.abspath(__file__)))

FILES = ["g0b_action.json", "g0b_numbers.json", "g0b_verify.json"]
OUT = {
    "lane": "G0B_FIRST (wave 7, lane 1)",
    "date": "2026-12-09",
    "question": ("can the one-object U(1) modulus produce the cold charge per baryon (5.41), the "
                 "third-caustic boundary condition, and rule 6's charge, from its own solution?"),
    "word": "NO DERIVATION",
    "g0b": "FAILS (unchanged; the record's word stands, this lane changes no gate word)",
    "standing": {
        "kappa": "1/2 FITTED",
        "share_5_41": "FITTED to the CMB (G14)",
        "footings": "canonical a0 = 9.3603e-11 / alt 1.1312e-10 m s^-2, never pooled",
        "adopts_nothing": True,
    },
    "components": {},
}

for f in FILES:
    if not os.path.exists(f):
        print(f"MISSING {f}; run the three scripts first", file=sys.stderr)
        sys.exit(1)
    raw = open(f, "rb").read()
    OUT["components"][f] = {
        "sha256": hashlib.sha256(raw).hexdigest(),
        "result": json.loads(raw).get("result"),
    }

d_action = json.load(open("g0b_action.json"))
d_numbers = json.load(open("g0b_numbers.json"))
d_verify = json.load(open("g0b_verify.json"))

OUT["derived"] = {
    "conservation_identity": "J^mu = sigma^2 d^mu theta; div J = 0 is the theta equation (exact)",
    "null_caustic": d_action["C_null_caustic"]["statement"],
    "scaling": d_action["E_scaling"],
    "quartic_dichotomy": d_action["F_quartic_dichotomy"],
    "quartic_bound": d_action["G_quartic_bound"],
    "eikonal": d_action["H_eikonal"],
    "conservation_discrete": d_action["I_conservation"],
}
OUT["share"] = d_numbers["share"]
OUT["amplitude"] = d_numbers["amplitude"]
OUT["flat_direction_family"] = d_numbers["flat_direction_family"]
OUT["cmb"] = d_numbers["cmb"]
OUT["quartic_bound_numbers"] = d_numbers["quartic_bound"]
OUT["rule6"] = d_numbers["rule6"]
OUT["verify"] = {k: d_verify[k] for k in d_verify if k.startswith("V")}
OUT["verdict"] = d_numbers["verdict"]

with open("numbers.json", "w") as fh:
    json.dump(OUT, fh, indent=1, sort_keys=True)

print("numbers.json written:", os.path.getsize("numbers.json"), "bytes")
for f in FILES:
    print(f"  {f}: result = {OUT['components'][f]['result']}, sha256 = "
          f"{OUT['components'][f]['sha256'][:16]}...")
print("word: NO DERIVATION.  G0b stays FAILS.  kappa = 1/2 and 5.41 FITTED.  No gate word changes.")
