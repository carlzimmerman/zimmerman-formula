#!/usr/bin/env python3
"""SUN1: writes SUN1_LEAN.lean and its false twin from the values in sun1.json, sun1_posthoc.json and sun1_ka2.json (speeds in hundredths of km/s)."""
import json, math, os
h = os.path.dirname(os.path.abspath(__file__)); J, P, K = (json.load(open(os.path.join(h, f))) for f in ("sun1.json", "sun1_posthoc.json", "sun1_ka2.json")); q = lambda x: int(round(100 * x)); k4, mu = 4.740470463, 6.411
V = {n: k4 * mu * R for n, R in (("G21", 8.275), ("G19", 8.178), ("Keck", 7.946))}; V["masers"] = 247.; sg = {n: math.hypot(k4 * mu * math.hypot(a, b), k4 * .008 * R) for n, a, b, R in (("G21", .009, .033, 8.275), ("G19", .013, .022, 8.178), ("Keck", .050, .032, 7.946))}; sg["masers"] = 4.
need = {(f, k): J[f"S1 {f} {k}"]["need"] for f in ("canonical", "alt") for k in (2, 4)}; en = P["P3 canonical"]["err"]; vals = lambda f, k: ", ".join(f"far {q(V[n])} {math.ceil(100 * sg[n])} {q(need[f, k])}" for n in V); S2, K2 = J["S2"], K["S2 repaired"]
s2 = lambda d: q(d["jk"]) ** 2 + q(d["sy"]) ** 2; L = []; F = []
def T(name, stmt, false, doc=""): L.append((f"/-- {doc} -/\n" if doc else "") + f"theorem {name} : {stmt} := by decide"); F.append(f"theorem {name} : {false} := by decide")
conj = lambda f, k, v="true": " ∧ ".join(f"far {q(V[n])} {math.ceil(100 * sg[n])} {q(need[f, k])} = {v}" for n in V)
T("canonical_all_four_far", conj("canonical", 2), conj("canonical", 2).replace("= true", "= false", 1), "Target s = 1: the needed speed is at least 3 sigma from each of the four sources: SOURCES reads CANNOT CLOSE.")
T("canonical_top_all_four_far", conj("canonical", 4), conj("canonical", 4).replace("= true", "= false", 1), "Target top of the baryon band.")
T("alt_all_four_far", conj("alt", 2), conj("alt", 2).replace("= true", "= false", 1))
T("alt_top_near_keck", f"near {q(V['Keck'])} {math.floor(100 * sg['Keck'])} {q(need['alt', 4])} = true", f"near {q(V['Keck'])} {math.floor(100 * sg['Keck'])} {q(need['alt', 4])} = false", "Alt, top of the band: within 2 sigma of Keck, so CAN CLOSE there.")
own = lambda d, f, a, b: f"away {q(d['V'])} {s2(d)} {q(need[f, 2])} 3 = {a} ∧ away {q(d['V'])} {s2(d)} {q(need[f, 2])} 2 = {b}"
T("own_stars_canonical_weak", own(S2, "canonical", "false", "true"), own(S2, "canonical", "true", "true"), "Between 2 and 3 sigma: WEAK."); T("own_stars_alt_allowed", own(S2, "alt", "false", "false"), own(S2, "alt", "true", "true")); T("own_stars_repaired_same_words", own(K2, "canonical", "false", "true") + " ∧ " + own(K2, "alt", "false", "false"), own(K2, "canonical", "true", "true"), "Post hoc, repaired weights: the same two words.")
sh = lambda f, e, v: f"shape {q(J['S3 ' + f]['ceph'])} {e} = {v}"
T("shape_remains", " ∧ ".join(sh(f, math.ceil(100 * J["S3 " + f]["ceph_e"]), "true") for f in ("canonical", "alt")), sh("canonical", math.ceil(100 * J["S3 canonical"]["ceph_e"]), "false")); eh = {f: math.ceil(100 * math.hypot(P["P2 " + f]["jk"], P["P2 " + f]["zp"])) for f in ("canonical", "alt")}
T("shape_remains_honest_error", " ∧ ".join(sh(f, eh[f], "true") for f in eh), sh("canonical", eh["canonical"], "false"), "Post hoc: with the sector jackknife error the shape still passes the frozen 3 sigma line.")
fold = lambda n, f: f"away {q(V[n])} {q(sg[n]) ** 2 + q(en) ** 2} {q(need[f, 2])}"
T("folded_canonical_still_far", " ∧ ".join(fold(n, "canonical") + " 3 = true" for n in V), fold("masers", "canonical") + " 3 = false", "Post hoc: with the error on the excess folded in, canonical stays at least 3 sigma from all four."); T("folded_alt_not_far", fold("Keck", "alt") + " 2 = false", fold("Keck", "alt") + " 2 = true", "Post hoc: alt does not; Keck is then within 2 sigma, so alt's word is fragile.")
L.append("/-- A solar speed error that moves inner and outer speeds by the same amount leaves their difference unchanged. -/\ntheorem common_shift_keeps_the_shape (o i d : Int) : (o - d) - (i - d) = o - i := by omega"); F.append("theorem common_shift_keeps_the_shape (o i d : Int) : (o - d) - i = o - i := by omega")
H = '''/-! SUN1: the frozen word rules on the values read, speeds in hundredths of km/s. Certifies the arithmetic of the rules, not the data or the physics.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
namespace SUN1
/-- needed speed n at least 3 s from a source's v (s rounded up); within 2 s (s rounded down). -/
def far (v s n : Int) : Bool := decide ((v - n).natAbs ≥ (3 * s).natAbs)
def near (v s n : Int) : Bool := decide ((v - n).natAbs ≤ (2 * s).natAbs)
/-- |v - n| >= k sigma with sigma squared = s2. -/
def away (v s2 n k : Int) : Bool := decide ((v - n) * (v - n) ≥ k * k * s2)
def shape (d e : Int) : Bool := decide (d ≥ 500) && decide (d ≥ 3 * e)

'''
open(os.path.join(h, "SUN1_LEAN.lean"), "w").write(H + "\n".join(L) + "\nend SUN1\n#print axioms SUN1.canonical_all_four_far\n#print axioms SUN1.shape_remains_honest_error\n#print axioms SUN1.common_shift_keeps_the_shape\n"); open(os.path.join(h, "SUN1_LEAN_FALSE_TWIN.lean"), "w").write(H.replace("SUN1: the frozen", "SUN1 FALSE TWIN: every statement below is wrong and must fail. The frozen") + "\n".join(F) + "\nend SUN1\n"); print(len(L), "theorems")
