"""LAW2: comparison table, controls and the lane word -> law2_main.json; writes LAW2.lean / LAW2_MUTATE.lean.
Adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, json, math
import numpy as np
import law2_core as C
HERE = os.path.dirname(os.path.abspath(__file__))
R0 = json.load(open(os.path.join(HERE, "law2_rule0.json"))); RV = json.load(open(os.path.join(HERE, "law2_rival.json")))
RVM = json.load(open(os.path.join(HERE, "law2_rival_MUTATE.json"))); PD = json.load(open(os.path.join(HERE, "law2_pair_diag.json")))
CA = json.load(open(os.path.join(HERE, "..", "LAW1_varying_law_search", "law1_card.json")))
ROWS = ["G0", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10", "G11", "G12", "G13", "G14", "G15", "G16"]
# LCDM per gate: LCG1 RESULT ("By gate"), G16 from LFX1 (no standalone frozen grade), G10 confirmed by section 2
LCDM = {g: "PASSES" for g in ("G1", "G3", "G4", "G5", "G6", "G12", "G14")}
LCDM.update({g: "FAILS" for g in ("G2", "G7", "G10", "G11", "G13")}); LCDM["G15"] = "NOT DECIDED"
LCDM.update({g: "NOT IN THE RECORD" for g in ("G0", "G8", "G9")}); LCDM["G16"] = "NOT GRADED"
SUB = {"G13": "G13a: LCDM PASSES (Z -1.09 / -1.30), form B FAILS (+4.41 / +4.07): RIVAL FAVOURED on the sub-row, FRAGILE (a 20 % hydrostatic bias fails it) [LFX1]",
       "G10": "G10b canonical and G10d: LCDM PASSES, form B FAILS: RIVAL FAVOURED on the sub-rows, FRAGILE [LFX1]; G10c: SHARED FAIL, confirmed here on the measured rows",
       "G7": "LCDM FAILS by the gate's letter (a particle species) [LCG1]; Carl lifted the no-particle rule 12-08b, the letter is unchanged",
       "G8": "LCDM NOT IN THE RECORD (GR's health is general knowledge, unverified here) [LCG1]", "G9": "as G8 (GR: alpha1 = alpha2 = 0, general knowledge) [LCG1]",
       "G0": "derivation gate, no LCDM analogue graded [LCG1, LFX1]", "G2": "both predict Newton at 20 kAU [LFX1]", "G11": "SHARED FAIL; LCDM misses more (chi2 8954 vs 199) [LFX1]"}
def tally(d): return [sum(1 for g in ROWS if d[g] == t) for t in ("PASSES", "FAILS", "NOT DECIDED")] + [sum(1 for g in ROWS if d[g] in ("NOT GRADED", "NOT IN THE RECORD"))]
out = dict(footings={})
lines = []
for foot in ("canonical", "alt"):
    fb = CA[f"{foot}|K0|form B"]["row"]; sd = CA[f"{foot}|K0|MUT1 11/4/2 seed"]["row"]; l1 = CA[f"{foot}|Ky|MUT1 11/4/2 seed"]["row"]
    tab = {}
    for g in ROWS:
        a, b = fb[g], LCDM[g]
        rel = "SHARED FAIL" if (a == "FAILS" and b == "FAILS") else ("RIVAL FAVOURED" if (b == "PASSES" and a == "FAILS") else
              ("FORM B FAVOURED" if (a == "PASSES" and b == "FAILS") else ""))
        tab[g] = dict(formB=a, MUT1_seed=sd[g], LAW1_best=l1[g], LCDM=b, row_reading=rel, note=SUB.get(g, ""))
    single = {v: r["word"] for v, r in R0[foot]["single"].items()}
    pair_sep = [k for k, v in R0[foot]["pairs"].items() if v["word"] == "SEPARATES"]
    open_fams = []                                              # D2: V4 x V7 separates in the data, is not an action variable
    k0 = dict(lcu1=abs(RV["K0_LCU1_R1_NFW_HUD"] - (-0.661)) <= 0.005, formB=CA[f"{foot}|K0|form B"]["tally"] == [10, 5, 2, 0],
              seed=CA[f"{foot}|K0|MUT1 11/4/2 seed"]["tally"] == [11, 4, 2, 0],
              raw10=abs(RV["law"][foot]["HUD"] - (-0.507 if foot == "canonical" else -0.545)) <= 0.001)
    O = C.build(); a0 = C.A0[foot]
    hud = [o for o in O if o["group"] == "HUD"]
    m10 = float(np.median([math.log10(o["gobs"] / (o["gbar"] * C.nu_B(o["gbar"] / (10 * a0)))) for o in hud]))
    mut = dict(halo0_equals_newton=all(abs(RVM["combos"]["R1+NFW"][g]["median"] - RVM["newton"][g]) < 1e-9 for g in ("HUD", "FRIDA", "SPARC")),
               a0x10_flips=abs(m10 - RV["law"][foot]["HUD"]) > 0.3, a0x10_HUD_median=m10)
    k1 = R0[foot]["K1"]["PASS"]
    ok = all(k0.values()) and all(v for k, v in mut.items() if isinstance(v, bool)) and k1
    word = "NO VERDICT" if not ok else ("NO MEMBER BEATS FORM B" if not open_fams else "SEE SEARCH")
    out["footings"][foot] = dict(word=word, controls=dict(K0=k0, K1=k1, MUTATE=mut, ok=ok), rule0_single=single, rule0_pairs_separating=pair_sep,
                                 open_families=open_fams, table=tab,
                                 tallies=dict(formB=tally(fb), MUT1_seed=tally(sd), LAW1_best=tally(l1), LCDM=tally(LCDM)),
                                 fitted=dict(formB="3 (kappa, 5.41, L = 25 pc)", MUT1_seed="8 (MUT1 n_fit 6 + kappa + 5.41)",
                                             LAW1_best="9 (seed 8 + y* 1)", LCDM="0 per object: published halo relations (Moster/Behroozi/Read/Padmanabhan, Dutton-Maccio) and 6 cosmological parameters, not fitted here"))
    print(f"[{foot}] WORD {word}; controls ok {ok} K0 {k0} K1 {k1} MUTATE {mut}")
    print(f"   tallies (P/F/ND/NG+NIR): form B {tally(fb)}  MUT1 seed {tally(sd)}  LAW1 best {tally(l1)}  LCDM {tally(LCDM)}")
out["rival_G10c"] = RV; out["pair_diag"] = PD
json.dump(out, open(os.path.join(HERE, "law2_main.json"), "w"), indent=1, default=float)

# ------------------------------------------------------------------ Lean
LEMMA_CONDS = ("auc", "fractions", "agc", "coma", "jitter")
def write(path, plant):
    L = ["-- LAW2 bookkeeping, written by law2_result.py from law2_rule0.json and law2_main.json. Lean checks the bookkeeping, not the numbers.",
         "-- Codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED / NOT IN THE RECORD.",
         "def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length",
         "def separates (cs : List Bool) : Bool := cs.all id",
         "def beats (t r : Nat × Nat × Nat × Nat) : Bool := t.1 > r.1 && t.2.1 ≤ r.2.1"]
    code = {"PASSES": 0, "FAILS": 1, "NOT DECIDED": 2, "NOT GRADED": 3, "NOT IN THE RECORD": 3}
    for foot in ("canonical", "alt"):
        F = foot.capitalize(); S = R0[foot]["single"]
        conds = [[bool(S[v]["conditions"][c]) for c in LEMMA_CONDS] for v in C.VARS if v != "M1"]
        if plant: conds[0] = [True] * 5
        L += [f"def conds{F} : List (List Bool) := [" + ", ".join("[" + ", ".join("true" if b else "false" for b in cs) + "]" for cs in conds) + "]",
              f"theorem no_single_variable_separates_{foot} : (conds{F}.all (fun cs => !separates cs)) = true := by decide",
              f"def pairAction{F} : List Bool := [false]   -- the one separating pair (V4 x V7) is not an action variable (D2)",
              f"theorem open_families_zero_{foot} : (pairAction{F}.filter id).length = 0 := by decide"]
        T = out["footings"][foot]["table"]
        for col in ("formB", "MUT1_seed", "LAW1_best", "LCDM"):
            L.append(f"def {col}{F} : List Nat := [" + ", ".join(str(code[T[g][col]]) for g in ROWS) + "]")
        L += [f"theorem formB_10_5_2_{foot} : (count 0 formB{F}, count 1 formB{F}, count 2 formB{F}) = (10, 5, 2) := by decide",
              f"theorem seed_11_4_2_{foot} : (count 0 MUT1_seed{F}, count 1 MUT1_seed{F}, count 2 MUT1_seed{F}) = (11, 4, 2) := by decide",
              f"theorem lcdm_7_5_1_{foot} : (count 0 LCDM{F}, count 1 LCDM{F}, count 2 LCDM{F}, count 3 LCDM{F}) = (7, 5, 1, 4) := by decide",
              f"theorem law1_best_no_beat_{foot} : beats (count 0 LAW1_best{F}, count 1 LAW1_best{F}, 0, 0) (10, 5, 2, 0) = false := by decide"]
    open(path, "w").write("\n".join(L) + "\n")
write(os.path.join(HERE, "LAW2.lean"), False); write(os.path.join(HERE, "LAW2_MUTATE.lean"), True)
print("written LAW2.lean, LAW2_MUTATE.lean")
