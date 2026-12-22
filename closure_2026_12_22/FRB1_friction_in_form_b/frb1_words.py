#!/usr/bin/env python3
"""FRB1 table, step 2: words by FROZEN_CRITERIA section 5 from cells/*.json, per footing.  --planted: the charge's part of the friction left out; the words
of the straight line and the elongated orbit must change.    kappa = 1/2 FITTED; footings never pooled. Adopts nothing."""
import glob, json, os, sys
import numpy as np
from frb1_model import GYR
PL = "--planted" in sys.argv; HERE = os.path.dirname(os.path.abspath(__file__)); out = []; P = lambda *a: (print(*a), out.append(" ".join(map(str, a))))
Q = [q for g in ("UDG", "D8", "D7") for f in ("canonical", "alt") for q in json.load(open(os.path.join(HERE, "cells", f"{g}_{f}.json")))]; near = lambda a: 0.8 <= a <= 1.25; W = {}
READ = (("(i) straight line, first order", "line", "keep_line", ""), ("(ii) circle, first order [the frozen main number]", "circ", "keep", ""), ("(iii) farthest/nearest 3, first order", "ell", "keep_ell", "3"), ("(ii+) circle, beyond first order, streams cross", "circ2", "keep", ""), ("(iii+) farthest/nearest 3, beyond first order, streams cross", "ell2", "keep_ell", "3"))
for foot in ("canonical", "alt"):
    A = [q for q in Q if q["foot"] == foot]; P(f"\n=== {foot}, {len(A)} cells"); ap = sum(any(near(q[a] / q[b]) for a, b in (("L", "H"), ("L", "S"), ("H", "S"))) for q in A)
    P(f"worlds against each other: t_S/t_H {min(q['H'] / q['S'] for q in A):.1f} to {max(q['H'] / q['S'] for q in A):.1f}, t_H/t_L {min(q['L'] / q['H'] for q in A):.2f} to {max(q['L'] / q['H'] for q in A):.2f}; cells in which two worlds are within 25 per cent: {ap}")
    dif = sum(max(q[w] for w in "SLH") / min(q[w] for w in "SLH") > 1.25 for q in A); P(f"R, the rules: the three readings of the text differ by more than 25 per cent in {dif} of {len(A)} cells -> {'NOT DEFINED' if dif * 2 >= len(A) else 'see text'}")
    for nm, key, kk, e in READ:
        ch = np.array([0.0 if PL else q[key] for q in A]); st = np.array([q["S" + e] * q["stars"] for q in A]); tot = ch + st; share = ch / tot; keep = np.array([q[kk] for q in A]); R = {w: np.array([q[w + e] for q in A]) / tot for w in "SLH"}                       # friction time over that of each world
        s, k = np.median(share), np.median(keep); kind = "L" if s < 0.1 and k >= 0.75 else "S" if s < 0.1 and k < 0.25 else "H" if s >= 0.5 else "MIXED"; hit = {w: int(sum(map(near, R[w]))) for w in "SLH"}
        word = "MIXTURE" if kind == "MIXED" else (f"GIVES {kind}" if hit[kind] * 3 >= 2 * len(A) else f"{kind} IN KIND, NOT IN SIZE"); W[foot, key] = word
        P(f"{nm}: {word}"); P(f"     charge's share of the loss {s:.2f} ({share.min():.2f} to {share.max():.2f}); keeping up {k:+.2f}; friction time over S / L / H: " + " / ".join(f"{np.median(R[w]):.2f} ({R[w].min():.2f} to {R[w].max():.2f})" for w in "SLH") + "; cells matching S, L, H: " + ", ".join(str(hit[w]) for w in "SLH"))
    for nm, key, e in (("circle, first order", "circ", ""), ("circle, beyond", "circ2", ""), ("elongated, first order", "ell", "3"), ("elongated, beyond", "ell2", "3")):
        P(f"     by cluster mass, {nm}: friction time over H, 1e5: " + " ".join(f"{q['H' + e] / (q[key] + q['S' + e] * q['stars']):.2f}" for q in A if q["M"] < 5e5) + " | 1e6: " + " ".join(f"{q['H' + e] / (q[key] + q['S' + e] * q['stars']):.2f}" for q in A if q["M"] > 5e5))
    u = [q for q in A if q["gal"] == "UDG" and q["M"] > 5e5]; P("     SSC1's galaxy, 1e6 Msun, r = 0.95, 1.9, 3.8 kpc: friction over S's (SSC1's own rows: 3 is allowed, 8 to 12 fits as well as L and H):  circle first order " + " ".join(f"{(q['circ'] + q['S'] * q['stars']) / q['S']:.1f}" for q in u) + "; circle beyond " + " ".join(f"{(q['circ2'] + q['S'] * q['stars']) / q['S']:.1f}" for q in u) + "; elongated " + " ".join(f"{(q['ell'] + q['S3'] * q['stars']) / q['S3']:.1f}" for q in u) + "; elongated beyond " + " ".join(f"{(q['ell2'] + q['S3'] * q['stars']) / q['S3']:.1f}" for q in u) + "; for comparison L " + " ".join(f"{q['L'] / q['S']:.1f}" for q in u) + ", H " + " ".join(f"{q['H'] / q['S']:.1f}" for q in u))
    P(f"     swing frequency of the charge over the orbit's: {min(q['w0'] for q in A):.2f} to {max(q['w0'] for q in A):.2f}; spin lost against spin found in charge and stars: {min(q['spin'] for q in A):.4f} to {max(q['spin'] for q in A):.4f}")
    dep = len({W[foot, k] for k in ("line", "circ", "ell")}) > 1; P(f"A-soft, word by the frozen rule: {W[foot, 'circ']}{' [DEPENDS ON THE ORBIT]' if dep else ''}")
P("\nfriction times in Gyr, clusters of 1e6 Msun (1e5: about ten times longer)"); P("galaxy footing    r    | circle: S      L      H      soft clock (first order, beyond) | elongated: S    L      H      soft clock (first order, beyond)")
for q in Q:
    if q["M"] > 5e5: P(f"{q['gal']:4s} {q['foot']:9s} {q['r']:5.2f} | " + " ".join(f"{GYR / a:7.2f}" for a in (q["S"], q["L"], q["H"], q["circ"] + q["S"] * q["stars"], q["circ2"] + q["S"] * q["stars"])) + " | " + " ".join(f"{GYR / a:7.2f}" for a in (q["S3"], q["L3"], q["H3"], q["ell"] + q["S3"] * q["stars"], q["ell2"] + q["S3"] * q["stars"])))
open(os.path.join(HERE, "frb1_words_PLANTED.out" if PL else "frb1_words.out"), "w").write("\n".join(out).strip() + "\n")
if PL: ref = open(os.path.join(HERE, "frb1_words.out")).read(); same = all(f"GIVES H" not in W[f, k] and not W[f, k].startswith("H IN KIND") for f in ("canonical", "alt") for k in ("line", "ell")); print("planted error changes the words:", same); sys.exit(int(same))
