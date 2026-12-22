#!/usr/bin/env python3
"""NCM1: writes NCM1_LEAN.lean and its false twin from ncm1.json, ncm1_posthoc.json and ncm1_sim.json (speeds in hundredths of km/s, errors rounded against the word they support)."""
import json, math, os
h = os.path.dirname(os.path.abspath(__file__)); J, P, Z = (json.load(open(os.path.join(h, f))) for f in ("ncm1.json", "ncm1_posthoc.json", "ncm1_sim.json")); q = lambda x: int(round(100 * x)); FT = ("canonical", "alt"); L, F = [], []
def T(name, stmt, false, doc="", by="decide"): L.append((f"/-- {doc} -/\n" if doc else "") + f"theorem {name} : {stmt} := by {by}"); F.append(f"theorem {name} : {false} := by {by}")
H_, s_ = q(J["T1"]["H"]), J["T1"]["s"]; e = {f: q(J[f"T1 {f}"]["E"]) for f in FT}
T("t1_canonical_cannot", f"cannot {e['canonical']} {H_} {math.ceil(100 * s_)} = true", f"cannot {e['canonical']} {H_} {math.ceil(100 * s_)} = false", "T1 canonical: the excess left by the best steady pattern is at least 2 sigma: CANNOT HIDE IT.")
T("t1_alt_partly", f"cannot {e['alt']} {H_} {math.floor(100 * s_)} = false ∧ could {e['alt']} {H_} {math.ceil(100 * s_)} = false", f"cannot {e['alt']} {H_} {math.floor(100 * s_)} = true ∧ could {e['alt']} {H_} {math.ceil(100 * s_)} = false", "T1 alt: between 1 and 2 sigma: PARTLY.")
for f in FT:
    m = J[f"T2 {f}"]; w = min(m["ceph"], key=lambda x: x[2] / x[3]); T(f"t2_{f}_not_survives", f"keeps {q(w[2])} {q(w[3])} = false", f"keeps {q(w[2])} {q(w[3])} = true", "T2: at the least favourable member the Cepheids' shape is below 3 sigma: not SHAPE SURVIVES.")
    ls = "[" + ", ".join(f"({q(a[2])}, {q(a[3])}, {q(b[2])}, {q(b[3])})" for a, b in zip(m["ceph"], m["giants"])) + "]"; T(f"t2_{f}_not_hidden", f"({ls} : List (Int × Int × Int × Int)).all (fun x => !hiddenBoth x) = true", f"({ls} : List (Int × Int × Int × Int)).all (fun x => !hiddenBoth x) = false", f"T2: none of the {len(m['ceph'])} members hides it in both tracers: SHAPE UNCLEAR.")
W3 = {"TOO QUIET": ("true", "false"), "BETWEEN": ("false", "false"), "LOUD ENOUGH": ("false", "true")}
for f in FT:
    st = " ∧ ".join(f"quiet {q(J[f'T3 {t}']['rms'])} {q(J[f'T3 {t} {f}']['need'])} = {W3[J[f'T3 {t} {f}']['word']][0]} ∧ loud {q(J[f'T3 {t}']['rms'])} {q(J[f'T3 {t} {f}']['need'])} = {W3[J[f'T3 {t} {f}']['word']][1]}" for t in ("ceph", "giants")); a, b = st.rsplit(" = ", 1); T(f"t3_{f}", st, f"{a} = {'true' if b == 'false' else 'false'}", "T3, Cepheids then giants: " + " and ".join(J[f"T3 {t} {f}"]["word"] for t in ("ceph", "giants")) + ".")
for f in FT:
    r = J[f"T4 {f}"]; q3 = lambda x: int(round(1000 * x)); ls = "[" + ", ".join(f"({round(1000 * x['T'])}, {q3(x['off'])}, {q3(x['jk'])})" for x in r["scan"]) + "]"; n = sum(x["word"] == "HIDES IT" and x["T"] > .1 + 1e-9 for x in r["scan"]); D = q3(r["D"])
    T(f"t4_{f}_old_ages_hide", f"(({ls} : List (Int × Int × Int)).filter (fun x => decide (x.1 > 100) && hides x.2.1 x.2.2 {D})).length = {n}", f"(({ls} : List (Int × Int × Int)).filter (fun x => decide (x.1 > 100) && hides x.2.1 x.2.2 {D})).length = 0", f"T4 {f}: {n} of 90 ages above 100 Myr meet the frozen rule: A KICK COULD HIDE IT. In thousandths of km/s: the oldest of them sits on the 2 sigma line and is lost if rounded to hundredths.")
T("lane_words", "lane true false true = 1 ∧ lane false false true = 1", "lane true false true = 0 ∧ lane false false true = 1", "The frozen lane rule (0 CANNOT, 1 COULD, 2 PARTLY) for canonical and for alt.")
for nm, k in (("kick_alone", "kick alone, every knob held"), ("cepheids_only", "Cepheids only"), ("giant_slope_held", "as frozen, giants' density slope held")):
    st = " ∧ ".join(f"hides {q(P[f'{f} {k}']['lowest'])} {q(P[f'{f} {k}']['lowest_jk'])} {q(J[f'T4 {f}']['D'])} = false" for f in FT); T(f"after_the_fact_{nm}", st, st.replace("= false", "= true", 1), f"After the fact ({k}): even the lowest offset at any age above 100 Myr does not meet the rule, canonical and alt.")
b = max(abs(sum(Z[k]["corr"][4:]) / 5) for k in ("static cold", "static warm", "fast cold", "fast warm")); T("known_answer_within_line", f"decide (({math.ceil(100 * b)} : Int) < 150) = true", f"decide (({math.ceil(100 * b)} : Int) < 150) = false", "KA2: the worst corrected zone mean of the four simulated discs is inside the 1.5 km/s line.")
T("static_streaming_is_seen (V w : ℤ)", "(V + w) ^ 2 - (V + w) * (2 * w) = V ^ 2 - w ^ 2", "(V + w) ^ 2 - (V + w) * (2 * w) = V ^ 2 + 2 * V * w", "Static cold streaming has slope du/dtheta = 2 w: the corrected balance returns V^2 up to w^2.", "ring")
T("pattern_term (V Op R g : ℤ)", "V ^ 2 - (V - Op * R) * g = V ^ 2 - V * g + Op * R * g", "V ^ 2 - (V - Op * R) * g = V ^ 2 - V * g - Op * R * g", "A pattern turning with the stars (Op R = V) hides nothing.", "ring")
HD = '''import Mathlib.Tactic.Ring
/-! NCM1: the frozen word rules on the values read, speeds in hundredths of km/s. Certifies the arithmetic of the rules, not the data or the physics.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
set_option maxRecDepth 20000
namespace NCM1
/-- E - H at least 2 sigma; at most 1 sigma. -/
def cannot (E H s : Int) : Bool := decide (E - H ≥ 2 * s)
def could (E H s : Int) : Bool := decide (E - H ≤ s)
/-- Cepheid shape at least 5 km/s and 3 sigma; both tracers below 2 sigma. -/
def keeps (d e : Int) : Bool := decide (d ≥ 500) && decide (d ≥ 3 * e)
def hiddenBoth (x : Int × Int × Int × Int) : Bool := decide (x.1 < 2 * x.2.1) && decide (x.2.2.1 < 2 * x.2.2.2)
def quiet (r n : Int) : Bool := decide (2 * r < n)
def loud (r n : Int) : Bool := decide (r ≥ n)
/-- An age hides the excess: offset below 2 sigma and at most a third of D. -/
def hides (o e D : Int) : Bool := decide (o < 2 * e) && decide (3 * o ≤ D)
/-- T1 CANNOT, T1 COULD, an old kick hides it. -/
def lane (c1 h1 k4 : Bool) : Nat := if h1 || k4 then 1 else if c1 then 0 else 2

'''
nm = [x.split()[1] for x in ("\n".join(L)).split("\n") if x.startswith("theorem")]; ax = "\n".join(f"#print axioms NCM1.{n}" for n in ("t1_canonical_cannot", "t4_canonical_old_ages_hide", "t4_alt_old_ages_hide", "static_streaming_is_seen"))
open(os.path.join(h, "NCM1_LEAN.lean"), "w").write(HD + "\n".join(L) + "\nend NCM1\n" + ax + "\n"); open(os.path.join(h, "NCM1_LEAN_FALSE_TWIN.lean"), "w").write(HD.replace("NCM1: the frozen", "NCM1 FALSE TWIN: every statement below is wrong and must fail. The frozen") + "\n".join(F) + "\nend NCM1\n"); print(len(L), "theorems")
