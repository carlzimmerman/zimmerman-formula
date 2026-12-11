"""HCK1 A1 grades (FROZEN_CRITERIA_A1.md section 2, item G) for the mirror completion M, both footings, and the
P(A)-unscreened carried Mars ratio. Every input is a record number, cited inline; M's own terms are 0 (hck1_a1.out:
GR at linear order for a moving source at symbolic m_K2; static 1PN = Einstein's, PNX1 D3).
Run from the repository root: /usr/bin/python3 closure_2026_12_10/HCK1_held_clock_p18/hck1_a1_grade.py"""
import json, os
HERE = os.path.dirname(os.path.abspath(__file__))
a1 = json.load(open(os.path.join(HERE, "hck1_a1.json")))
assert a1["mirror_consistent_and_GR"] is True
out = {}
for foot, q2 in (("canonical", 1.60865e-34), ("alt", 1.36859e-34)):   # ARA3 TABLE:40 (V3X README:60-61), L* 24 pc
    rows = {
        "Mars (M term 0 + P14 hedgehog 0.173 of bound, SKY1 RESULT:45)": (0.0 + 0.173, 1.0),
        "Cassini |gamma - 1| (M: GR)": (0.0, 2.3e-5),
        "binary pulsar |alpha-hat1| (M: GR)": (0.0, 3.3e-5),
        "binary pulsar |alpha-hat2| (M: GR)": (0.0, 1.6e-9),
        "G1 Cassini Q2 [s^-2] (carried + M's 0; record max 1.9e-34)": (max(q2, 1.9e-34) + 0.0, 5.2e-27),
    }
    out[foot] = {k: {"value": v, "bound": b, "word": "PASSES" if v < b else "FAILS"} for k, (v, b) in rows.items()}
    for k, r in out[foot].items():
        print(f"{foot:9s} {k}: {r['value']:.3g} vs {r['bound']:.3g} -> {r['word']}")
pa = {"canonical": 34000, "alt": 41000}   # BOUNDS.md section 2: a0/2 tail at Mars, times the bound
for f, x in pa.items():
    print(f"P(A) unscreened, held clock with the a0 boost (BHS1 A1): Mars a0/2 tail = {x}x the bound ({f}) -> FAILS")
out["PA_unscreened_mars_ratio"] = pa
allpass = all(r["word"] == "PASSES" for f in ("canonical", "alt") for r in out[f].values())
out["M_all_pass_both_footings"] = allpass
print(f"M passes all four grades on both footings: {allpass}")
json.dump(out, open(os.path.join(HERE, "hck1_a1_grade.json"), "w"), indent=1)
