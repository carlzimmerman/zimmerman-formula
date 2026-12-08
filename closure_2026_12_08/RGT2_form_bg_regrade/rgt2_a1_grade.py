#!/usr/bin/env python3
"""RGT2 addendum A1 grade: each footing at its own interior length (rgt2_a1.json); also the reading with SFR1's words (babb31f6f7).
RGT2 grade (form B-G, information only): words per footing from rgt2_sfa1.json and the frozen bounds; tally; Lean.
    python3 -I -B rgt2_grade.py ; lean RGT2.lean ; lean RGT2_MUTATE.lean
kappa = 1/2, 5.41 and ell FITTED. Adopts nothing; changes no gate word."""
import os, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); J = json.load(open(os.path.join(HERE, "rgt2_a1.json")))
FOOT = ("canonical", "alt"); BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}; CRIT = 14.067140449340169
PLAN = {"Earth": (1.0, 8.6e-15), "Mars": (1.524, 1.40e-15), "Saturn": (9.58, 6.9e-15)}; GMS, AU = 1.32712440018e20, 1.495978707e11
WPC = {f: 2 ** 0.5 * J["ell"][f] * 1.495978707e14 / 3.0856775814913673e16 for f in ("canonical", "alt")}                 # total width sqrt(2) ell (filter applied twice)
PAL = {"canonical": dict(D=15.09, s=2.131, D20=2.57, s20=1.329), "alt": dict(D=17.08, s=2.222, D20=2.65, s20=1.338)}
out = []; NE = not J["checks"]["C_SFA1_A1"]["ok"]
def P(s): print(s); out.append(s)
W = {}; DEC = {}; L = {}
for f in FOOT:
    W_PC = WPC[f]; R5 = 2 * (J["ell"][f] * 1.495978707e14 / (80 * 3.0856775814913673e16)) ** 2
    r = J["rows"][f]; lo, hi = BAND[f]; w = {}; d = {}
    w["G1"] = "PASSES" if r["park"] <= 1 else "FAILS"; d["G1"] = f"Q2 {r['park']:.4f} x Park ({r['hees']:.4f} x Hees)"
    ok2 = r["chi2"] <= CRIT and lo <= r["S4"] <= hi and lo <= r["EXT"] <= hi
    edge = min(r["EXT"] - lo, hi - r["EXT"]) < r["EXT_se"] or min(r["S4"] - lo, hi - r["S4"]) < 0.0025 or r["worst"] > 0.9 or r["chi2"] > 13
    w["G2"] = "PASSES" if ok2 else "FAILS"; d["G2"] = f"chi2 {r['chi2']:.3f} (line {CRIT:.3f}); S4 {r['S4']:.4f}, EXT {r['EXT']:.4f} +- {r['EXT_se']:.4f} (band {BAND[f]})" + ("; AT THE EDGE, POST HOC, ONE DRAW" if edge else "; POST HOC")
    ppn = max(r["planets"][k] * PLAN[k][1] / (GMS / (PLAN[k][0] * AU) ** 2) for k in PLAN)
    w["G3"] = "PASSES" if r["worst"] <= 1 and ppn <= 2.3e-5 else "FAILS"; d["G3"] = f"worst planet {r['worst']:.4f} of line; Newtonian-limit PPN {ppn:.1e} (line 2.3e-5)"
    p = PAL[f]; a_pc = 23 / 1.305; b6 = (W_PC / (0.1 * a_pc)) ** 2; sch = (p["D"] - p["D20"]) / (p["s"] - p["s20"]); Dlo = p["D"] - 3 * sch * p["s"] * b6 / 2
    w["G6"] = "FAILS" if Dlo >= 3.84 else "NOT EVALUABLE"; d["G6"] = f"Pal 4 NEWTON PREFERRED: Delta >= {Dlo:.2f} (unscreened column {p['D']:.2f}; filter bound {b6:.1e})"
    w["G10a"] = "PASSES" if R5 <= 1e-4 else "NOT GRADED"; d["G10a"] = f"R5 bound {R5:.2e} (line 1e-4); rms 0.0563 / 0.0558 stands (line 0.0660)"
    b16 = (W_PC / 100) ** 2; w["G16"] = "NOT DECIDED" if b16 <= 0.05 else "NOT GRADED"; d["G16"] = f"filter change at the disc <= {b16:.1e} (line 0.05); by Carl's decision 12-07n; exact-field FAILS beside"
    if NE: w = {k: "NOT EVALUABLE" for k in w}
    W[f], DEC[f] = w, d
    L[f] = dict(G1=(math.ceil(r["park"] * 1e4), 10000), G2=(math.ceil(r["chi2"] * 1e4), math.floor(CRIT * 1e4)), G3=(math.ceil(r["worst"] * 1e4), 10000), G6=(384, math.floor(Dlo * 100)))
def rows(f):
    w = W[f]; return {"G0": "FAILS", "G1": w["G1"], "G2": w["G2"], "G3": w["G3"], "G4": "NOT GRADED", "G5": "NOT GRADED", "G6": w["G6"], "G7": "PASSES", "G8": "NOT GRADED",
                      "G9": "NOT GRADED", "G10": "FAILS", "G11": "FAILS", "G12": "PASSES", "G13": "FAILS", "G14": "PASSES", "G15": "NOT DECIDED", "G16": w["G16"]}
CODE = {"PASSES": 0, "FAILS": 1, "NOT DECIDED": 2, "NOT GRADED": 3}; TAL = {}
for f in FOOT:
    R = rows(f); c = {k: [r for r, v in R.items() if v == k] for k in CODE}; TAL[f] = {k: len(v) for k, v in c.items()}
    P(f"[{f}] touched rows:"); [P(f"   {k}: {W[f][k]} | {DEC[f][k]}") for k in W[f]]
    P(f"[{f}] FORM B-G TALLY (own length): {len(c['PASSES'])} PASSES ({', '.join(c['PASSES'])}) / {len(c['FAILS'])} FAILS ({', '.join(c['FAILS'])}) / {len(c['NOT DECIDED'])} NOT DECIDED ({', '.join(c['NOT DECIDED'])}) / "
      f"{len(c['NOT GRADED'])} NOT GRADED FOR THIS COMPLETION ({', '.join(c['NOT GRADED'])})")
SFR = {"G4": "PASSES", "G5": "PASSES", "G9": "PASSES", "G8": "NOT EVALUABLE"}
for f in FOOT:
    R = dict(rows(f), **SFR); c = {k: [r for r, v in R.items() if v == k] for k in ("PASSES", "FAILS", "NOT DECIDED", "NOT EVALUABLE")}
    P(f"[{f}] with SFR1's words (babb31f6f7; G8 UNSTABLE beside): " + " / ".join(f"{len(v)} {k} ({', '.join(v)})" for k, v in c.items()))
json.dump(dict(words=W, deciding=DEC, tally=TAL, rows={f: rows(f) for f in FOOT}, lean=L, width_pc=WPC), open(os.path.join(HERE, "rgt2_a1_grade.json"), "w"), indent=1)
open(os.path.join(HERE, "rgt2_a1_grade.out"), "w").write("\n".join(out) + "\n")
body = ["-- RGT2 A1: form B-G at each footing's own interior length; (information only) touched-row words and tallies per footing, written by rgt2_grade.py. Codes: 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED.",
        "-- G1, G2, G3: (value x 10^4, line x 10^4), PASSES iff value <= line. G6: (384, Delta lower x 100), FAILS iff 384 <= bound. kappa = 1/2, 5.41, ell FITTED.",
        "def le (p : Nat × Nat) : Bool := decide (p.1 ≤ p.2)", "def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length"]
th = []; mu = []
for f in FOOT:
    F = f.capitalize()
    for k in ("G1", "G2", "G3", "G6"):
        body.append(f"def {k.lower()}{F} : Nat × Nat := {L[f][k]}"); ps = W[f][k] == "PASSES"
        th.append(f"theorem {k.lower()}_{f} : le {k.lower()}{F} = {('false' if ps else 'true') if k == 'G6' else ('true' if ps else 'false')} := by decide")
    R = rows(f); body.append(f"def rows{F} : List Nat := {[CODE[R[f'G{i}']] for i in range(17)]}"); t = TAL[f]
    th.append(f"theorem tally_{f} : count 0 rows{F} = {t['PASSES']} ∧ count 1 rows{F} = {t['FAILS']} ∧ count 2 rows{F} = {t['NOT DECIDED']} ∧ count 3 rows{F} = {t['NOT GRADED']} := by decide")
    if f == "canonical": mu.append(f"theorem planted_wrong : count 0 rows{F} = {t['PASSES'] + 1} := by decide")
open(os.path.join(HERE, "RGT2_A1.lean"), "w").write("\n".join(body + th) + "\n")
open(os.path.join(HERE, "RGT2_A1_MUTATE.lean"), "w").write("\n".join(body + ["-- PLANTED FALSE: one PASSES more on canonical. Must not compile."] + mu) + "\n")
