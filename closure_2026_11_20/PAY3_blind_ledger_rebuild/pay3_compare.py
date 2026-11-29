#!/usr/bin/env python3
"""PAY3 lead comparison: the blind builder (stage A) against the blind twin of PAY1 (stage B, frozen gate 1e-5) and
against PAY1's builder (reported). kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Run: python3 -I pay3_compare.py"""
import json, os, re, sys
H = os.path.dirname(os.path.abspath(__file__)); P1 = os.path.join(H, "..", "PAY1_conversion_energy_ledger")
A = json.load(open(os.path.join(H, "pay3_ledger.json")))
L1 = json.load(open(os.path.join(P1, "pay1_ledger.json")))
rows = {float(r["Xs"]): r for r in A["table"]}
OUT = []
def say(s): OUT.append(s); print(s)
# stage B: the twin's table and roots, as the lead re-ran them
B, inT = {}, False
for ln in open(os.path.join(P1, "stage_B", "calc.out")):
    t = ln.split()
    if ln.startswith("Xs EH"): inT = True; continue
    if inT and len(t) == 8: B[float(t[0])] = dict(E_H=float(t[1]), E_F=float(t[3]), D_vir=float(t[5]), D_fix=float(t[6]), x_t=float(t[7])); continue
    inT = False
    if t[:2] == ["Dvir", "root"]: B["X0"] = float(t[2])
    if t[:2] == ["mu", "root"]: B["Xm"] = float(t[2])
rel = lambda a, b: abs(a - b) / max(abs(a), abs(b))
dB = []
for X, v in B.items():
    if isinstance(X, float) and X in rows:
        for q in ("E_H", "E_F", "D_vir", "D_fix", "x_t"): dB.append((f"{q} at {X}", rel(rows[X][q], v[q])))
dB += [("X_0", rel(A["X_0"], B["X0"])), ("X_marg", rel(A["X_marg_roots"][0], B["Xm"]))]
w = max(dB, key=lambda d: d[1])
gate = w[1] < 1e-5
say(f"stage A (PAY3 blind builder) against stage B (PAY1's blind twin): {len(dB)} numbers; worst {w[1]:.2e} ({w[0]}); gate 1e-5 -> {'AGREE' if gate else 'DISAGREE'}")
d1 = []
for r in L1["main"]["table"]:
    X = float(r["Xs"])
    if X in rows:
        for q, q3 in (("E_H", "E_H"), ("E_F", "E_F"), ("D_vir", "D_vir"), ("D_fix", "D_fix"), ("E_W", "E_W"), ("mu_H", "mu_H")):
            d1.append((f"{q} at {X}", rel(r[q], rows[X][q3])))
d1.append(("X_0", rel(L1["main"]["X0_roots"][0], A["X_0"])))
w1 = max(d1, key=lambda d: d[1])
say(f"PAY3 against PAY1's builder (reported): {len(d1)} numbers; worst {w1[1]:.2e} ({w1[0]})")
ka = A["all_known_answers_pass"]; arms = all(v.get("bites") for v in A["mutation_arms"].values())
word = A["lane_word_stageA"] if (ka and arms and gate) else "NO VERDICT"
say(f"known answers all pass: {ka}; mutation arms all bite: {arms}")
say(f"LANE WORD (frozen rule, stage B gate applied): {word}")
say("kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
json.dump({"stageB_n": len(dB), "stageB_worst": w[1], "stageB_worst_at": w[0], "agree": gate, "pay1_n": len(d1),
           "pay1_worst": w1[1], "pay1_worst_at": w1[0], "word": word}, open(os.path.join(H, "pay3_compare.json"), "w"), indent=1)
open(os.path.join(H, "pay3_compare.out"), "w").write("\n".join(OUT) + "\n")
