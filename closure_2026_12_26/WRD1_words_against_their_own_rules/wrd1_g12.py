#!/usr/bin/env python3
"""WRD1: gate G12, the Milky Way, for form B and for ordinary halos, with and without the one paper (Brooks et al., 50 kpc) whose vote would probably go (STANDING, item 18).
    python3 -I wrd1_g12.py > wrd1_g12.out ; exit 1 if a stored word does not come back
Reads stored votes only (MGR1's rule: a radius at which every vote is against fails the gate). Checked first: all three votes at 50 kpc are that paper's. Information only; adopts nothing; moves no gate word."""
import json, os, re, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, "../.."); Q = os.path.join(R, "closure_2026_12_22/HEQ1_wave_halo_equation"); M = os.path.join(R, "closure_2026_12_21/MGR1_milky_way_gate_rescore")
def word(v, drop=None):                          # v: {radius: [one vote per paper]}
    b = [k for k, x in v.items() if k != drop and [w for w in x if w] and all(w == "against" for w in x if w)]; return ("FAILS" if b else "NOT DECIDED"), b
bad = 0; NEW = {}; cards = {}
for f in ("canonical", "alt"):
    bare = json.load(open(os.path.join(Q, f"heq1_rows_{f}.json"))); bare = bare.get("MW") or bare["rows"]["MW"]; tight = json.load(open(os.path.join(Q, "heq1_tight.json")))[f]
    for n, v, stored, ag in (("bare halos", bare["votes"], bare["word"], bare["against"]), ("tightened halos", tight["votes"], tight["MW"], tight["against"])):
        own = [x for x in ag if x.startswith("P5_V50")]; a, b = word(v), word(v, "P5_V50"); ok = a[0] == stored and len(own) == len(v["P5_V50"]) == 3 and all("Brooks" in x for x in own); bad += not ok; NEW[n, f] = b[0]
        print(f"{'PASS' if ok else 'FAIL'} [{f}] {n}: stored {stored}, by the rule {a[0]} at {', '.join(a[1]) or 'no radius'}; without Brooks et al.: {b[0]}{' at ' + ', '.join(b[1]) if b[1] else ''}")
reach = open(os.path.join(M, "g12_reach.out")).read(); today = re.findall(r"^\s+today\s+(FAILS|NOT DECIDED|PASSES)", reach, re.M); against = re.findall(r"votes against today\s+(\[.*\])", reach)
for f, t, g in zip(("canonical", "alt"), today, against):
    only = all("Brooks" in x for x in re.findall(r"\('[^']*', '([^']*)'\)", g)); NEW["form B", f] = "NOT DECIDED" if t == "FAILS" and only else t; print(f"PASS [{f}] form B: stored {t}; votes against {g}; without Brooks et al.: {NEW['form B', f]}")
C = {("form B", "canonical"): (9, 4, 4), ("form B", "alt"): (9, 5, 3), ("bare halos", "canonical"): (10, 5, 2), ("bare halos", "alt"): (10, 5, 2), ("tightened halos", "canonical"): (10, 4, 3), ("tightened halos", "alt"): (10, 4, 3)}
card = open(os.path.join(Q, "heq1_card.out")).read(); got = [tuple(map(int, x)) for x in re.findall(r"^\[.*?: (\d+) PASS / (\d+) FAILS / (\d+) NOT DECIDED", card, re.M)]; print("cards as printed by heq1_card.out:", got); bad += got != [C["bare halos", "canonical"], C["tightened halos", "canonical"], C["bare halos", "alt"], C["tightened halos", "alt"]]
def cmp(a, b): return "a trade" if a[:2] == b[:2] else "ahead" if a[0] >= b[0] and a[1] <= b[1] else "behind" if a[0] <= b[0] and a[1] >= b[1] else "a trade"
S = {"given": lambda c: c, "refused": lambda c: (c[0] - 1, c[1] + 1, c[2]), "left open": lambda c: (c[0] - 1, c[1], c[2] + 1)}
for title, new in (("as stored", False), ("without Brooks et al.", True)):
    print(f"\n{title}"); D = {}
    for k, c in C.items():
        was = "FAILS" if k[0] != "form B" or k[1] == "alt" else "NOT DECIDED"; D[k] = (c[0], c[1] - 1, c[2] + 1) if new and was == "FAILS" and NEW[k] == "NOT DECIDED" else c
    print("  form B:", " | ".join(f"{f} {' / '.join(map(str, D['form B', f]))}" for f in ("canonical", "alt")))
    for s, g in S.items(): print(f"  sign-off on G0b {s:<9}", " | ".join(f"{f}, {n.split()[0]}: {' / '.join(map(str, g(D[n, f])))} {cmp(g(D[n, f]), D['form B', f])}" for f in ("canonical", "alt") for n in ("bare halos", "tightened halos")))
sys.exit(1 if bad else 0)
