"""HSF1: attacks on the lane's own word, no line. python3 -B hsf1_attack.py. Counts the voting runs again under kinder rules than the frozen one. Reads hsf1_runs.json, writes hsf1_attack.out"""
import sys; sys.dont_write_bytecode = True
from hsf1_grade import *
OUT = []
def P(s=""): OUT.append(s); print(s)
RULES = {"frozen rule": lambda d: d["forms"], "held from 2 kpc to R_s/8, no other demand": lambda d: d["held"] >= d["Rs"] / 8, "held anywhere beyond 2 kpc": lambda d: d["held"] > 2, "total pull within 10 per cent of the law's at 10 kpc": lambda d: abs(d["pull"][0] - 1) < 0.1, "the same at 20 kpc": lambda d: abs(d["pull"][1] - 1) < 0.1, "the same at 10, 20 and 50 kpc": lambda d: max(abs(x - 1) for x in d["pull"]) < 0.1, "charge A within 0.8 to 1.25": lambda d: 0.8 <= d["A"] <= 1.25}
HST = {"all 12": lambda j: True, "8 overdense": lambda j: j["start_kind"] != "none", "4 early overdense": lambda j: j["start_kind"] != "none" and j["tg"] < 2, "4 with X1": lambda j: j["start_kind"] == "X1"}
P("HSF1 attacks on the word. Runs that pass, at 1e9, 1e10, 1e11 Msun")
for f in A0:
    for c in CASES:
        P(f"\n{f}, mu {c}")
        for n, r in RULES.items(): P(f"  {n:52s} " + " | ".join(f"{h}: " + " ".join(str(sum(bool(r(d)) for d in cell(V, f, c, m) if "stopped" not in d and g(d["job"]))) for m in (9, 10, 11)) for h, g in HST.items()))
P("\nSpread of the charge inside R_s among runs that form (frozen rule), largest over smallest, and its median over the law's need, by stiffness case and mass")
for f in A0:
    for c in CASES:
        for m in (9, 10, 11):
            a = [d["A"] for d in cell(V, f, c, m) if d.get("forms")]
            if a: P(f"  {f} {c} 1e{m}: {len(a)} runs, {max(a)/min(a):.1f} times, median {np.median(a):.2f}, A " + " ".join(f"{x:.2f}" for x in sorted(a)))
P("\nHow far the word is from changing: a case leaves DOES NOT FORM when two masses reach 6 of 12. Extra runs that would have to form, second-best mass:")
for f in A0: P(f"  {f}: " + ", ".join(f"{c} {max(0, 6 - sorted(sum(bool(d.get('forms')) for d in cell(V, f, c, m)) for m in (9, 10, 11))[1])}" for c in CASES))
P("\nUnsolved steps (share of all steps) in voting runs after the repeats: runs above 20 per cent, and their word")
for f in A0: P(f"  {f}: " + "; ".join(f"{d['job']['mu']} 1e{d['job']['lgM']} {d['job']['tg']}/{d['job']['Tg']}/{d['job']['start_kind']} {d['fail']/d['steps']:.2f} {'forms' if d['forms'] else 'no'}" for d in V if d["job"]["foot"] == f and d["fail"] > 0.2 * d["steps"]))
P("\nThe term left out in section 3, item 5: a stiffness set by the clock's own time makes charge at the rate |Xi|/c^2 x d ln mu/dt. Bound with |Xi| = 10 (G M_b a0)^(1/2), whole fall of mu from 1000 to 6.3 per Mpc: share of the charge made")
for f in A0: P(f"  {f}: " + ", ".join(f"1e{m} {10*np.sqrt(6.6743e-11*10.**m*1.98841e30*{'canonical': 9.3603e-11, 'alt': 1.1312e-10}[f])/2.99792458e8**2*np.log(1000/6.3):.1e}" for m in (9, 10, 11)))
import re
t = open(f"{HERE}/../HSF1B_blind_collisions/hsf1b_compare.out").read(); dif = {(("canonical" if a == "can" else "alt"), b, round(np.log10(float(c))), int(h)) for a, b, c, h in re.findall(r"(can|alt) (\S+) (\S+) h(\d+) \(HSF1B? forms", t)}
P(f"\nWith the blind second program HSF1B (its hsf1b_compare.out): runs where FORMS differs {len(dif)}. Runs formed at 1e9, 1e10, 1e11 here | there | in either")
for f in A0:
    for c in CASES:
        n = [[0, 0, 0] for _ in range(3)]
        for i, m in enumerate((9, 10, 11)):
            for d in cell(V, f, c, m):
                h = HIST.index((d["job"]["tg"], d["job"]["Tg"], d["job"]["start_kind"])); a = bool(d.get("forms")); b = a != ((f, c, m, h) in dif); n[0][i] += a; n[1][i] += b; n[2][i] += a or b
        P(f"  {f} {c:6s} {n[0]} | {n[1]} | {n[2]}  word in either: {'DOES NOT FORM' if sum(x < 6 for x in n[2]) >= 2 else 'another word'}")
open(f"{HERE}/hsf1_attack.out", "w").write("\n".join(OUT) + "\n")
