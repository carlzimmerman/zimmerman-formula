#!/usr/bin/env python3
"""GLX1 words and card (FROZEN_CRITERIA.md section 7). Reads glx1_core.json (and glx1_k1.json for the control line).
Per footing, graded by N-QNL (N-PAIR + WEB1's shifts; N-LIN beside):
  FORCED PASS  : C0 passes, or every C5 shape (r, u, s) passes;
  CHOSEN PASS  : some C5 shape or any C4 layout passes (k of n = 12; chi2 + 2 ln 12 also read);
  MOVES        : best forced layout lowers chi2 by >= 20 % from the record, or moves G1M / G3M >= 0.05 dex toward the data;
  NO           : otherwise.   A failed K0 / K2 / MUTATE control -> NO VERDICT.
Card: form B's record card with G11 re-derived for the best forced layout. Lean certifies the bookkeeping.
    python3 -B glx1_card.py -> glx1_card.json / .out, GLX1.lean, GLX1_MUTATE.lean.  Adopts nothing."""
import json, math, os, subprocess
from scipy.stats import chi2 as CHI2
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
C = json.load(open(os.path.join(HERE, "glx1_core.json"))); K1 = json.load(open(os.path.join(HERE, "glx1_k1.json")))
FOOTS = ("canonical", "alt"); GR = ("G100", "G200", "G300", "G1M", "G3M")
L = C["layouts"]; LD = C["ladder"]; CHK = C["checks"]
FORCED = ["C0", "C5r", "C5u", "C5s"]
CHOSEN = ["C4a (a2 replaces a1) on C0", "C4b (a1 + a2) on C0"] + [f"C4{x}+C5{s}" for x in ("a", "b") for s in ("r", "u", "s")]
NL = len(FORCED) + len(CHOSEN)
RES = dict(words={}, card={}, tallies={}, detail={})
ctrl_keys = [k for k in CHK if k.startswith(("K0", "K2", "MUT"))]
for f in FOOTS:
    okc = all(CHK[k]["pass_"] for k in ctrl_keys if (f in k) or ("|" not in k) or k.startswith("K2ii"))
    rec = L[f"C0|{f}"]["LIN"]["CENTRAL"]; det = {}
    def get(nm, how="QNL"): return L[f"{nm}|{f}"][how]
    for how in ("QNL", "PAIR", "LIN"):
        fp = {nm: get(nm, how)["CENTRAL"]["pass_"] for nm in FORCED}; cp = {nm: get(nm, how)["CENTRAL"]["pass_"] for nm in CHOSEN}
        best = min(FORCED, key=lambda nm: get(nm, how)["CENTRAL"]["chi2"]); gb = get(best, how)["CENTRAL"]
        mv = {g: abs(rec[g]["logA"]) - abs(gb[g]["logA"]) for g in ("G1M", "G3M")}
        drop = 1 - gb["chi2"] / rec["chi2"]; k = sum(fp.values()) + sum(cp.values())
        bestc = min(FORCED + CHOSEN, key=lambda nm: get(nm, how)["CENTRAL"]["chi2"]); gbc = get(bestc, how)["CENTRAL"]
        pen = gbc["chi2"] + 2 * math.log(NL); ppen = float(CHI2.sf(pen, gbc["n"]))
        if not okc: w = "NO VERDICT"
        elif fp["C0"] or all(fp[s] for s in ("C5r", "C5u", "C5s")): w = "G11a PASSES WITH A LAYOUT THE RULES FORCE"
        elif k > 0: w = "PASSES ONLY WITH A CHOSEN LAYOUT"
        elif drop >= 0.20 or max(mv.values()) >= 0.05: w = "MOVES"
        else: w = "NO"
        det[how] = dict(word=w, forced_pass=fp, chosen_pass=cp, k_of_n=(k, NL), best_forced=best, best_forced_chi2=gb["chi2"], record_chi2=rec["chi2"],
                        chi2_drop=drop, moves_toward_data=mv, best_any=bestc, best_any_chi2=gbc["chi2"], best_any_penalised_chi2=pen, best_any_penalised_p=ppen,
                        best_forced_groups={g: gb[g]["logA"] for g in GR}, best_forced_word=get(best, how)["word"])
        P(f"[{f}|{how}] word {w}; forced passes {fp}; chosen passes {sum(cp.values())} of {len(cp)}; best forced {best} chi2 {gb['chi2']:.1f} "
          f"(record {rec['chi2']:.1f}, drop {100 * drop:.1f} %), G1M/G3M toward data {mv['G1M']:+.3f}/{mv['G3M']:+.3f}; best of all {bestc} chi2 {gbc['chi2']:.1f} "
          f"(+2 ln {NL} -> {pen:.1f}, p {ppen:.2g})")
    RES["detail"][f] = det; RES["words"][f] = det["QNL"]["word"]; RES["controls_ok_" + f] = okc
    # card for the best forced layout (QNL)
    best = det["QNL"]["best_forced"]; g11a = det["QNL"]["best_forced_word"]
    g11c = True if best == "C0" else C["info"][f"G11c_{best}|{f}"]["pass_"]
    g11 = 1 if g11a == "FAILS" or not g11c else 2                          # G11b NOT DECIDED -> never PASSES
    card = [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, g11, 0, 1, 0, 2, 2]
    t = tuple(sum(1 for x in card if x == c) for c in range(5))
    RES["card"][f] = dict(layout=best, G11a=g11a, G11c_pass=g11c, G11=["PASSES", "FAILS", "NOT DECIDED"][g11], card=card, tally=t)
    P(f"[{f}] card for {best}: G11a {g11a}, G11b NOT DECIDED (carried), G11c {'PASSES' if g11c else 'FAILS'} -> G11 {['PASSES', 'FAILS', 'NOT DECIDED'][g11]}; tally P/F/ND/NG/NP {t}")
kb = [v["pass_"] for k, v in K1["checks"].items()]; RES["K1"] = dict(n=len(kb), passed=sum(kb)); P(f"K1: {sum(kb)} of {len(kb)} lines pass")
# ---------------- Lean
WN = {"G11a PASSES WITH A LAYOUT THE RULES FORCE": 0, "PASSES ONLY WITH A CHOSEN LAYOUT": 1, "MOVES": 2, "NO": 3, "NO VERDICT": 4}
def lean(mut):
    Ls = ["-- GLX1 bookkeeping, written by glx1_card.py. Lean checks the word arithmetic and the card tallies, not the numbers.",
          "-- word: 0 FORCED PASS, 1 CHOSEN PASS, 2 MOVES, 3 NO, 4 NO VERDICT; card codes 0 P, 1 F, 2 ND, 3 NG, 4 NP",
          "def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length",
          "-- f: forced passes [C0, C5r, C5u, C5s]; k: chosen passes; drop: chi2 drop in per mille; mv: best G1M/G3M move toward data in milli-dex; ok: controls",
          "def word (ok : Bool) (f : List Nat) (k drop mv : Nat) : Nat :=",
          "  if !ok then 4 else if f[0]? == some 1 || (f[1]? == some 1 && f[2]? == some 1 && f[3]? == some 1) then 0",
          "  else if count 1 f + k > 0 then 1 else if drop ≥ 200 || mv ≥ 50 then 2 else 3"]
    for f in FOOTS:
        d = RES["detail"][f]["QNL"]; fl = [int(d["forced_pass"][n]) for n in FORCED]
        if mut: fl[0] = 1                                         # MUTANT: C0 flipped to passing; the stated word must then fail
        k = sum(d["chosen_pass"].values()); drop = max(0, int(math.floor(1000 * d["chi2_drop"]))); mv = max(0, int(math.floor(1000 * max(d["moves_toward_data"].values()))))
        ok = "true" if RES["controls_ok_" + f] else "false"
        Ls.append(f"theorem w_{f} : word {ok} {fl} {k} {drop} {mv} = {WN[RES['words'][f]]} := by decide")
        Ls.append(f"def card_{f} : List Nat := {RES['card'][f]['card']}")
        Ls.append(f"theorem t_{f} : (count 0 card_{f}, count 1 card_{f}, count 2 card_{f}, count 3 card_{f}, count 4 card_{f}) = {tuple(RES['card'][f]['tally'])} := by decide")
    return "\n".join(Ls) + "\n"
for mut, nm in ((False, "GLX1"), (True, "GLX1_MUTATE")):
    open(os.path.join(HERE, nm + ".lean"), "w").write(lean(mut))
    p = subprocess.run(["lean", nm + ".lean"], cwd=HERE, capture_output=True, text=True)
    open(os.path.join(HERE, nm + "_lean.out"), "w").write(p.stdout + p.stderr + f"exit {p.returncode}\n"); RES[f"lean_{nm}"] = p.returncode
    P(f"Lean {nm}.lean exit {p.returncode}")
RES["lean_ok"] = RES["lean_GLX1"] == 0 and RES["lean_GLX1_MUTATE"] != 0; P(f"Lean certificate: {'OK' if RES['lean_ok'] else 'NOT OK'}")
json.dump(RES, open(os.path.join(HERE, "glx1_card.json"), "w"), indent=1)
open(os.path.join(HERE, "glx1_card.out"), "w").write("\n".join(OUT) + "\n")
