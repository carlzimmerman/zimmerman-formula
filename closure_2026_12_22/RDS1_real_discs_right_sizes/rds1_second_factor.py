"""RDS1, addendum A1 item 3: the words of the first test if the chance-error factor is the one measured through the real fit program (rds1_endtoend_*.out: smallest live value less its error) and not the frozen one. Information only, changes no word. python3 -B rds1_second_factor.py"""
import json, os, re; H = os.path.dirname(os.path.abspath(__file__)); X = os.path.join(H, "..", "..", "_external_data", "rds1"); O = []; R = ["SEEN", "NOT DECIDED", "NO POWER", "STRAINED", "RULED OUT"]
def P(s): O.append(s); print(s)
for f in ("canonical", "alt"):
    v = [(float(a), float(b)) for h in ("table", "c4") for a, b in re.findall(r"live\d: a true 1 is found as ([0-9.]+) \+- ([0-9.]+)", open(os.path.join(H, f"rds1_endtoend_{f}_{h}.out")).read())]; L0 = float(re.search(r"FACTOR ([0-9.]+)", open(os.path.join(H, f"rds1_scatter_{f}.out")).read()).group(1)); L2 = min(a - b for a, b in v); low = 0.55 * L2
    def judge(Z, T): q = min(Z, key=lambda r: (T - r["A"]) / r["E"]); z = (T - q["A"]) / q["E"]; return ("NO POWER" if low / q["E"] < 3 else "RULED OUT" if z >= 5 else "STRAINED" if z >= 3 else "NOT DECIDED"), z, q
    P(f"{f}: frozen factor {L0}, second {L2:.2f} ({'more' if L2 - L0 > 0.10 else 'not more'} than 0.10 apart); least allowed value {low:.2f}"); W = {}
    for h in ("table", "c1", "c2", "c3", "c4", "c5"): Z = json.load(open(os.path.join(X, f"fit_real_{f}_{h}.json"))); w, z, q = min((judge(Z, 0.55), judge(Z, low)), key=lambda r: R.index(r[0])); W[h] = w; P(f"   {h:5s}: {w}; kindest h {q['h']}, slope {q['g']}, {q['md']}: A {q['A']:+.3f} +- {q['E']:.3f}, {z:.1f} errors, power {low/q['E']:.1f}; share of the cases with power 3 or more {sum(low/r['E'] >= 3 for r in Z)}/{len(Z)}")
    P(f"   would be: word 1 {W['table']}; word 2 {min((W[f'c{i}'] for i in range(1, 6)), key=R.index)}")
open(os.path.join(H, "rds1_second_factor.out"), "w").write("\n".join(O) + "\n")
