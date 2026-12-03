#!/usr/bin/env python3
"""FBR1 AMENDMENT A4, row 13: reproduction (fix off) against RGK1's committed rgk1_one1_A1.json (A_c gate z values,
chi^2, status, label and word), then the fixed run beside the committed one. Information only. Adopts nothing.
kappa = 1/2 and 5.41 FITTED."""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
C = json.load(open(os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule", "rgk1_one1_A1.json")))
OFF = json.load(open(os.path.join(HERE, "fbr1_one1_A1.json"))); ON = json.load(open(os.path.join(HERE, "fbr1_one1_A1_EXCL.json")))
OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
FOOT = ("canonical", "alt")
def rel(a, b): return abs(a - b) / max(abs(b), 1e-300)
dmax = 0.0; same = True
for f in FOOT:
    a, b = OFF["cfg"][f"{f}|A_c"], C["cfg"][f"{f}|A_c"]
    dmax = max([dmax, rel(a["chi2"], b["chi2"])] + [rel(x, y) for x, y in zip(a["z"], b["z"])])
    same &= a["status"] == b["status"] and OFF["label"][f] == C["label"][f] and OFF["word"][f] == C["word"][f]
ok = dmax <= 1e-9 and same
P(f"Reproduction, fix off vs RGK1 committed (A_c z values and chi^2, both footings): max rel dev {dmax:.1e}; status, label and word equal: {same} -> {'PASS' if ok else 'FAIL'}")
P(f"Fixed run: pairs inside r_ta per footing (A_c, real + shuffles): {ON.get('FBR1_A4', {}).get('pairs_inside_rta')}; KA_all {ON.get('KA_all')}")
if not ok:
    P("Reproduction failed: no comparison is printed."); sys.exit(1)
RES = dict(lane="FBR1 A4 row 13", reproduction_max_rel=dmax, rows={})
P("\n| footing | RGK1 A_c: z all / late / early, chi^2, status; label, word | fixed: z all / late / early, chi^2, status; label, word | label moves? |")
P("|---|---|---|---|")
for f in FOOT:
    a, b = C["cfg"][f"{f}|A_c"], ON["cfg"][f"{f}|A_c"]; mv = C["label"][f] != ON["label"][f]
    RES["rows"][f] = dict(committed=dict(z=a["z"], chi2=a["chi2"], status=a["status"], label=C["label"][f], word=C["word"][f]),
                          fixed=dict(z=b["z"], chi2=b["chi2"], status=b["status"], label=ON["label"][f], word=ON["word"][f]),
                          dz=[y - x for x, y in zip(a["z"], b["z"])], label_moves=mv)
    P(f"| {f} | {' / '.join(f'{v:+.3f}' for v in a['z'])}, {a['chi2']:.3f}, {a['status']}; {C['label'][f]}, {C['word'][f]} | "
      f"{' / '.join(f'{v:+.3f}' for v in b['z'])}, {b['chi2']:.3f}, {b['status']}; {ON['label'][f]}, {ON['word'][f]} | "
      f"{'YES' if mv else 'no'} (dz {' / '.join(f'{y - x:+.3f}' for x, y in zip(a['z'], b['z']))}) |")
json.dump(RES, open(os.path.join(HERE, "fbr1_r13_grade.json"), "w"), indent=1)
open(os.path.join(HERE, "fbr1_r13_grade.out"), "w").write("\n".join(OUT) + "\n")
