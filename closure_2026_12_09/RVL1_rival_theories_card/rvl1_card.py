#!/usr/bin/env python3
"""RVL1 card: the 17 words per theory and footing from rvl1_g10.json, rvl1_g11a.json, rvl1_g13a.json and the frozen
fill rules (FROZEN_CRITERIA.md section 2), the letter and neutral tallies, BEATS / TIES / TRADE words, RVL1.lean and
RVL1_MUTATE.lean.   python3 -B rvl1_card.py -> rvl1_card.json / .out.  Adopts nothing; kappa = 1/2 and 5.41 FITTED."""
import os, json, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
J10 = json.load(open(os.path.join(HERE, "rvl1_g10.json"))); J11 = json.load(open(os.path.join(HERE, "rvl1_g11a.json"))); J13 = json.load(open(os.path.join(HERE, "rvl1_g13a.json"))); J11N = json.load(open(os.path.join(HERE, "rvl1_g11a_null.json")))
W = {"PASSES": 0, "FAILS": 1, "NOT DECIDED": 2, "NOT GRADED": 3, "NOT PREDICTED": 4}; NAMES = {v: k for k, v in W.items()}
FEET = ("canonical", "alt"); NEUTRAL = [i for i in range(17) if i not in (0, 2, 7, 15)]
def w(s): return W[s.split(" (")[0].replace("FAILS (Newtonian)", "FAILS")]
REC = {"form B": [1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2], "MUT1 member": [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2],
       "MUT2 action (erratum)": [1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 0, 1, 0, 2, 2], "LCDM (record)": [3, 0, 1, 0, 0, 0, 0, 1, 3, 3, 1, 1, 0, 1, 0, 2, 3]}
REC["LCDM (LFX1 G13a update)"] = REC["LCDM (record)"][:13] + [0] + REC["LCDM (record)"][14:]
g10c = {n: w(J10["G10c"][n]["word"]) for n in ("SFDM", "SIDM", "MOG", "EG", "FDM")}
an = J10["analytic"]; lcdm_g11 = 1                                      # LFX1 L0: FAILS on both footings
def rivals(f):
    # D4: MOG's lensing rows from the metric (G_N (1 + alpha), no vector Yukawa); its G3 from light bending (universal alpha)
    m11, e11 = w(J11N["words"]["MOGNULL"][f]), w(J11["words"]["EG"][f]); m13, e13 = w(J13["words"]["MOGNULL"][f]), w(J13["words"]["EG"][f])
    return {
        "SFDM": [3, 4, 4, 4, 0, 4, 4, 1, 3, 3, g10c["SFDM"], lcdm_g11, 3, 0, 0, 4, 3],
        "SFDM (record: QX28 / QXA1)": [3, 1, 4, 4, 0, 4, 4, 1, 3, 3, 1, lcdm_g11, 3, 1, 1, 4, 3],   # D2: QX28 G8/G3/X-COP/T1 mapped; rest as SFDM
        "SIDM": [3, 0, 1, 0, 0, 0, 0, 1, 3, 3, g10c["SIDM"], lcdm_g11, 3, 0, 0, 2, 3],
        "MOG": [3, w(an["G1_MOG"]["word"]), 1, 1, 0, 0, w(an["G6_MOG"]["word"]), 0, 3, 3, g10c["MOG"], m11, 3, m13, 4, 2, 3],
        "EG": [1, 4, 4, 4, 4, 4, 4, 0, 4, 4, g10c["EG"], e11, 3, e13, 4, 4, 3],
        "EG (lensing strict: no metric)": [1, 4, 4, 4, 4, 4, 4, 0, 4, 4, g10c["EG"], 4, 3, 4, 4, 4, 3],   # D4
        "FDM": [3, 0, 1, 0, 0, 0, 0, 1, 3, 3, g10c["FDM"], lcdm_g11, 0, 0, 0, 2, 3]}
def tally(l, idx=range(17)): return tuple(sum(1 for i in idx if l[i] == c) for c in range(5))
def beats(t, r):
    if t[0] == r[0] and t[1] == r[1]: return "TIES"
    if t[0] >= r[0] and t[1] <= r[1]: return "BEATS"
    if (t[0] > r[0] and t[1] > r[1]) or (t[0] < r[0] and t[1] < r[1]): return "TRADE"
    return "DOES NOT BEAT"
OUT = []; P = lambda s="": (print(s), OUT.append(s)); RES = dict(words={}, tallies={}, beats={})
TARGETS = ("form B", "MUT1 member", "MUT2 action (erratum)")
for f in FEET:
    T = dict(REC); T.update(rivals(f)); RES["words"][f] = {k: [NAMES[c] for c in v] for k, v in T.items()}
    P(f"== {f}: per gate (0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED, 4 NOT PREDICTED), G0..G16")
    for k, v in T.items():
        tl, tn = tally(v), tally(v, NEUTRAL); RES["tallies"][f"{f}|{k}"] = dict(letter=tl, neutral=tn)
        P(f"  {k:26s} {' '.join(str(c) for c in v)}  letter P/F/ND/NG/NP {'/'.join(map(str, tl))}  neutral {'/'.join(map(str, tn))}")
    for k in list(rivals(f)) + ["LCDM (record)", "LCDM (LFX1 G13a update)"]:
        for t in TARGETS:
            a, b = beats(RES["tallies"][f"{f}|{k}"]["letter"], RES["tallies"][f"{f}|{t}"]["letter"]), beats(RES["tallies"][f"{f}|{k}"]["neutral"], RES["tallies"][f"{f}|{t}"]["neutral"])
            RES["beats"][f"{f}|{k}|{t}"] = dict(letter=a, neutral=b)
        P(f"  {k:26s} vs form B: letter {RES['beats'][f'{f}|{k}|form B']['letter']}, neutral {RES['beats'][f'{f}|{k}|form B']['neutral']}; vs MUT1: {RES['beats'][f'{f}|{k}|MUT1 member']['letter']} / {RES['beats'][f'{f}|{k}|MUT1 member']['neutral']}; vs MUT2: {RES['beats'][f'{f}|{k}|MUT2 action (erratum)']['letter']} / {RES['beats'][f'{f}|{k}|MUT2 action (erratum)']['neutral']}")
any_beat = {tal: sorted({k.split("|")[1] for k, v in RES["beats"].items() if v[tal] == "BEATS" and k.split("|")[2] in ("form B", "MUT1 member") and not k.split("|")[1].startswith("LCDM")}) for tal in ("letter", "neutral")}
RES["any_rival_beats_formB_or_MUT1"] = any_beat; P(f"Rivals that BEAT form B or MUT1's member: letter {any_beat['letter'] or 'none'}; neutral {any_beat['neutral'] or 'none'}")
# Lean
def lean(mut):
    L = ["-- RVL1 bookkeeping, written by rvl1_card.py. Lean checks the bookkeeping, not the numbers.",
         "-- Codes 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED, 4 NOT PREDICTED; gates G0..G16; neutral drops G0, G2, G7, G15.",
         "def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length",
         "def neutral (l : List Nat) : List Nat := (List.range 17).filterMap (fun i => if i == 0 || i == 2 || i == 7 || i == 15 then none else l[i]?)",
         "def word (p f p' f' : Nat) : Nat := if p == p' && f == f' then 1 else if p ≥ p' && f ≤ f' then 0 else if (p > p' && f > f') || (p < p' && f < f') then 2 else 3",
         "-- word: 0 BEATS, 1 TIES, 2 TRADE, 3 DOES NOT BEAT"]
    WC = {"BEATS": 0, "TIES": 1, "TRADE": 2, "DOES NOT BEAT": 3}
    for f in FEET:
        T = dict(REC); T.update(rivals(f))
        if mut and f == "canonical": T["MOG"] = T["MOG"][:10] + [0] + T["MOG"][11:]
        ids = {k: "".join(ch for ch in k.title() if ch.isalnum()) + f.title() for k in T}
        for k, v in T.items():
            L.append(f"def {ids[k]} : List Nat := {v}")
            tl, tn = RES["tallies"][f"{f}|{k}"]["letter"], RES["tallies"][f"{f}|{k}"]["neutral"]
            L.append(f"theorem t_{ids[k]} : (count 0 {ids[k]}, count 1 {ids[k]}, count 2 {ids[k]}, count 3 {ids[k]}, count 4 {ids[k]}) = {tuple(tl)} := by decide")
            L.append(f"theorem n_{ids[k]} : (count 0 (neutral {ids[k]}), count 1 (neutral {ids[k]}), count 2 (neutral {ids[k]}), count 3 (neutral {ids[k]}), count 4 (neutral {ids[k]})) = {tuple(tn)} := by decide")
        for k in rivals(f):
            for t in TARGETS:
                b = RES["beats"][f"{f}|{k}|{t}"]
                for tal, nm in (("letter", ""), ("neutral", "neutral ")):
                    L.append(f"theorem b_{tal}_{ids[k]}_{ids[t]} : word (count 0 ({nm}{ids[k]})) (count 1 ({nm}{ids[k]})) (count 0 ({nm}{ids[t]})) (count 1 ({nm}{ids[t]})) = {WC[b[tal]]} := by decide")
    return "\n".join(L) + "\n"
for mut, nm in ((False, "RVL1"), (True, "RVL1_MUTATE")):
    open(os.path.join(HERE, nm + ".lean"), "w").write(lean(mut))
    p = subprocess.run(["lean", nm + ".lean"], cwd=HERE, capture_output=True, text=True)
    open(os.path.join(HERE, nm + "_lean.out"), "w").write(p.stdout + p.stderr + f"exit {p.returncode}\n"); RES[f"lean_{nm}"] = p.returncode
    P(f"Lean {nm}.lean exit {p.returncode}")
RES["lean_ok"] = RES["lean_RVL1"] == 0 and RES["lean_RVL1_MUTATE"] != 0
json.dump(RES, open(os.path.join(HERE, "rvl1_card.json"), "w"), indent=1)
open(os.path.join(HERE, "rvl1_card.out"), "w").write("\n".join(OUT) + "\n")
