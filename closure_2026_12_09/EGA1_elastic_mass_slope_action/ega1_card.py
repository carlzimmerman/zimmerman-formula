#!/usr/bin/env python3
"""EGA1 card: per-gate words for members V (two readings) and VA, letter and neutral tallies (RVL1's neutral set:
drop G0, G2, G7, G15), words against form B (10/5/2) and MUT1 (11/4/2), EGA1.lean and EGA1_MUTATE.lean.
Codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED, 4 NOT PREDICTED.  Lean checks the bookkeeping, not the numbers.
    python3 -B ega1_card.py -> ega1_card.json / .out.  Adopts nothing; kappa = 1/2 and 5.41 FITTED."""
import os, json, subprocess
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
#            G0 G1 G2 G3 G4 G5 G6 G7 G8 G9 G10 G11 G12 G13 G14 G15 G16
CARD = {
    "FormB":      [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2],   # record, 10 / 5 / 2
    "Mut1Member": [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2],   # record, 11 / 4 / 2
    # V as a rule on form B's carrier (inherits the metric rows, as rules 5 and 6 do): vacuum rows identical; G10 fails
    # (G10c worse, G10a now fails too); G11 identical (point lenses); G12 moved (+6 % v_c at 8 kpc, spherical) -> NOT GRADED;
    # G13 identical under rule 5; G8: no action for the term (reciprocity ASYMMETRIC) -> FAILS.
    "VRule":      [1, 0, 1, 0, 0, 0, 0, 0, 1, 0, 1, 1, 3, 1, 0, 2, 2],
    # V strictly as a law with no action (as RVL1 graded EG): no metric -> G3 (gamma), G4, G5, G9, G11 NOT PREDICTED.
    "VLaw":       [1, 0, 1, 4, 4, 4, 0, 0, 1, 4, 1, 4, 3, 1, 0, 2, 2],
    # VA, the action member (k = -2 sqrt 2 matched): vacuum exact only in spherical symmetry; unsuppressed sqrt(a0 g_N)
    # pieces elsewhere -> G1, G3, G6 NOT GRADED; G10 fails (G10a rms 62: negative gravity at steep edges); G12 NOT GRADED.
    "VA":         [1, 3, 1, 3, 0, 0, 3, 0, 0, 0, 1, 1, 3, 1, 0, 2, 2],
}
NEUT = [i for i in range(17) if i not in (0, 2, 7, 15)]
def tally(l, idx=range(17)): return tuple(sum(1 for i in idx if l[i] == c) for c in range(5))
def word(t, r):
    p, f, p_, f_ = t[0], t[1], r[0], r[1]
    if p == p_ and f == f_: return "TIES"
    if p >= p_ and f <= f_: return "BEATS"
    if (p > p_ and f > f_) or (p < p_ and f < f_): return "TRADE"
    return "DOES NOT BEAT"
RES = dict(card=CARD, tallies={}, words={})
for k, l in CARD.items():
    t, n = tally(l), tally(l, NEUT); RES["tallies"][k] = dict(letter=t, neutral=n)
    P(f"{k:11s} letter P/F/ND/NG/NP {t}  neutral {n}")
for k in ("VRule", "VLaw", "VA"):
    RES["words"][k] = {ref: dict(letter=word(RES["tallies"][k]["letter"], RES["tallies"][ref]["letter"]), neutral=word(RES["tallies"][k]["neutral"], RES["tallies"][ref]["neutral"])) for ref in ("FormB", "Mut1Member")}
    P(f"  {k} vs form B: {RES['words'][k]['FormB']['letter']} / {RES['words'][k]['FormB']['neutral']}; vs MUT1: {RES['words'][k]['Mut1Member']['letter']} / {RES['words'][k]['Mut1Member']['neutral']}")
WC = {"BEATS": 0, "TIES": 1, "TRADE": 2, "DOES NOT BEAT": 3}
def lean(mut):
    L = ["-- EGA1 bookkeeping, written by ega1_card.py. Lean checks the bookkeeping, not the numbers.",
         "-- Codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED, 4 NOT PREDICTED; gates G0..G16; neutral drops G0, G2, G7, G15.",
         "def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length",
         "def neutral (l : List Nat) : List Nat := (List.range 17).filterMap (fun i => if i == 0 || i == 2 || i == 7 || i == 15 then none else l[i]?)",
         "def word (p f p' f' : Nat) : Nat := if p == p' && f == f' then 1 else if p ≥ p' && f ≤ f' then 0 else if (p > p' && f > f') || (p < p' && f < f') then 2 else 3",
         "-- word: 0 BEATS, 1 TIES, 2 TRADE, 3 DOES NOT BEAT"]
    for k, l in CARD.items():
        v = list(l)
        if mut and k == "VRule": v[10] = 0                       # MUTANT: V's G10 flipped to PASSES; the stated tallies must then fail
        L.append(f"def {k} : List Nat := {v}")
        t, n = RES["tallies"][k]["letter"], RES["tallies"][k]["neutral"]
        L.append(f"theorem t_{k} : (count 0 {k}, count 1 {k}, count 2 {k}, count 3 {k}, count 4 {k}) = {tuple(t)} := by decide")
        L.append(f"theorem n_{k} : (count 0 (neutral {k}), count 1 (neutral {k}), count 2 (neutral {k}), count 3 (neutral {k}), count 4 (neutral {k})) = {tuple(n)} := by decide")
    for k in ("VRule", "VLaw", "VA"):
        for ref in ("FormB", "Mut1Member"):
            for tal, nm in (("letter", ""), ("neutral", "neutral ")):
                L.append(f"theorem b_{tal}_{k}_{ref} : word (count 0 ({nm}{k})) (count 1 ({nm}{k})) (count 0 ({nm}{ref})) (count 1 ({nm}{ref})) = {WC[RES['words'][k][ref][tal]]} := by decide")
    return "\n".join(L) + "\n"
for mut, nm in ((False, "EGA1"), (True, "EGA1_MUTATE")):
    open(os.path.join(HERE, nm + ".lean"), "w").write(lean(mut))
    p = subprocess.run(["lean", nm + ".lean"], cwd=HERE, capture_output=True, text=True)
    open(os.path.join(HERE, nm + "_lean.out"), "w").write(p.stdout + p.stderr + f"exit {p.returncode}\n"); RES[f"lean_{nm}"] = p.returncode
    P(f"Lean {nm}.lean exit {p.returncode}")
RES["lean_ok"] = RES["lean_EGA1"] == 0 and RES["lean_EGA1_MUTATE"] != 0; P(f"Lean certificate: {'OK' if RES['lean_ok'] else 'NOT OK'}")
json.dump(RES, open(os.path.join(HERE, "ega1_card.json"), "w"), indent=1)
open(os.path.join(HERE, "ega1_card.out"), "w").write("\n".join(OUT) + "\n")
