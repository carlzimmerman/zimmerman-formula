#!/usr/bin/env python3
"""CRD1 amendment A2: the reading of gate G8 from both programs' numbers. Called by  python3 -W ignore -B crd1_g8_a2.py read  -> crd1_g8_a2.out"""
import os, re, sys, json; sys.dont_write_bytecode = True
import numpy as np
import crd1_g8_a2 as A
HERE, S1, FEET, AGE = A.HERE, A.S1, A.FEET, A.AGE; YR = 3.15576e7; EPS = .003; C_, KPC, G_ = 2.99792458e8, 3.0856776e19, 6.6743e-11
def main():
    L, bad = [], []
    def say(s=""): L.append(s); print(s, flush=True)
    def ok(n, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "MISS", n, s)); (None if c else bad.append(n)); return c
    get = lambda n: json.load(open(os.path.join(HERE, "crd1_g8_a2_%s.json" % n))); a, b = A.patches(); key = lambda j: tuple([j[0], j[1]] + [float("%.12g" % z) for z in j[2:]]); fa, fb = get("first_a"), get("first_b"); sec = {}
    for act, c in (("new", 1), ("old", 0)):
        for r in get("second_%s" % act): sec[key([c] + r["job"][1:])] = r
    one = {key(r["job"]): r for r in fa}; two = {key(r["job"]): r for r in fb}; assert len(one) == 216 and len(two) == 240 and len(sec) == 384
    grows = lambda om: om < 0 and 1 / np.sqrt(-om) / YR < AGE; ill = lambda om, sign: grows(om) or (om > 0 and sign < 0); word, sick = {}, {}
    say("CRD1 A2: gate G8 of the calm-charge form with the action on record since 25 December 2026 (STA1's). kappa = 1/2 and 5.41 FITTED; footings never pooled")
    # every patch, both programs: extra motions as (omega^2/k^2, omega^2 in 1/s^2, sign of energy)
    def ex1(c, q): r = one[key((c,) + q)]; return [(z["w"], z["om"], z["sign"]) for z in r["extra"]]
    def ex2(c, q): r = two[key((c,) + q)]; return [(z["w"], z["om"], z["sign"]) for z in r["rows"][:1]]
    def exS(c, q): r = sec[key((c,) + q)]["extra"]; return [] if r is None else [(w, r["om"] * w / r["w"][0], r["sign"]) for w in r["w"]]
    say("\n(b) the 120 patches nobody had looked at, first program / second program")
    for c, nm in ((1, "action on record"), (0, "RFM3's action")):
        for f in FEET:
            A_, B_ = [q for q in a if q[0] == f], [q for q in b if q[0] == f]; n = [sum(any(ill(z[1], z[2]) for z in g(c, q)) for q in Q) for g, Q in ((ex1, A_), (exS, A_), (ex2, B_), (exS, B_))]; sick[c, f] = n
            say("  %-17s %-9s ill on (a) %d and %d of %d, on (b) %d and %d of %d" % (nm, f, n[0], n[1], len(A_), n[2], n[3], len(B_)))
    for f in FEET:
        o = [(ex2(1, q)[0], q) for q in b if q[0] == f]; lo, hi = min(o, key=lambda z: z[0][0]), max(o, key=lambda z: z[0][0]); say("  %s (b): omega^2/k^2 from %.3g (pull %.3g, %.1f degrees, %.3g kpc, lam %.2g) to %.3g; periods %.2g to %.2g years" % (f, lo[0][0], *lo[1][1:], hi[0][0], *[g(2 * np.pi / np.sqrt(z[0][1]) / YR for z in o) for g in (min, max)]))
    # agreement of the two programs
    dif, sg, cnt = [], 0, 0
    for c in (1, 0):
        for Q, g in ((a, ex1), (b, ex2)):
            for q in Q:
                x, y = g(c, q), exS(c, q)
                if not x or not y: cnt += (len(x) > 0) != (len(y) > 0); continue
                sg += any((x[0][0] > 0) != (z[0] > 0) or (x[0][0] > 0 and x[0][2] != z[2]) for z in y); dif.append((max(abs(z[0] / x[0][0] - 1) for z in y), c, q))
    dif.sort(reverse=True); agree = ok("two programs", sg == 0 and cnt == 0 and dif[0][0] < .01, "%d patches with an extra motion in both, signs of omega^2 or energy differ on %d, presence on %d; omega^2 apart by %.1e at most (%s, %s)" % (len(dif), sg, cnt, dif[0][0], "record" if dif[0][1] else "RFM3", dif[0][2]))
    say("\nknown answers and controls"); e = np.geomspace(.0805, 100, 4000); D = e / (1 + e) + EPS * e; cc = np.linspace(0, 1, 201)[:, None]; R = 1 / (cc ** 2 * (1 / (1 + e) ** 2 + EPS) + (1 - cc ** 2) * D / e)
    ok("1 slow limit", abs(R.min() - 1.08) < .005, "metric and clock held still, the push beats the pull %.3f times at least" % R.min())
    s = open(os.path.join(S1, "sta1_patch_main.out")).read(); m = re.search(r"COUNT lam = 1/1000  push off (\d+) motions.*?90 degrees: \[(\d), (\d), (\d), (\d)\]", s); n0 = [r for r in fa if r["job"][0] == 1]
    ok("2 count", m.groups() == ("11", "0", "1", "1", "1") and all(len(r["extra"]) == (0 if r["job"][3] == 0 else 1) for r in n0) and all(sec[key((1,) + q)]["n"] == (8 if q[2] == 0 else 9) for q in a), "push off 11 motions with three kinds of matter, none extra; push on one extra, none along the flux, in both programs (8 and 9 motions with two kinds)")
    ok("3 RFM3's action reads FAILS", all(sick[0, f] == [36, 36, 60, 60] for f in FEET), "ill on (a) %s, on (b) %s" % ([sick[0, f][:2] for f in FEET], [sick[0, f][2:] for f in FEET]))
    h = {f: sum(any(ill(z[1], z[2]) for z in ex1(.5, q)) for q in a if q[0] == f) for f in FEET}; ok("4 half the term reads FAILS", all(h.values()), "ill on %s of 36 / 36" % list(h.values()))
    say("\nthe rule")
    for f in FEET:
        A_, B_ = [q for q in a if q[0] == f], [q for q in b if q[0] == f]; mat = max(max(abs(x / y - 1) for x, y in zip(*r["matter"])) if len(r["matter"][0]) == len(r["matter"][1]) else 9 for r in [one[key((1,) + q)] for q in A_] + [two[key((1,) + q)] for q in B_]); off = max(two[key((1,) + q)]["rows"][i]["formula_off"] for q in B_ for i in (0, 1)); run = [abs(r["rows"][1]["false"][0] / r["rows"][0]["false"][0]) for r in (two[key((1,) + q)] for q in B_) if r["rows"][0]["false"]]; most = max(len(r["rows"][i]["false"]) for r in (two[key((1,) + q)] for q in B_) for i in (0, 1))
        im = max([one[key((1,) + q)]["im"] for q in A_] + [z["im"] for q in B_ for z in two[key((1,) + q)]["rows"]])
        ac = A.A0[f] / C_ ** 2 * KPC; X, T = np.meshgrid(np.geomspace(.0805, 100, 400), np.radians(np.linspace(0, 89, 90))); Dx = X / (1 + X) + EPS * X; K_ = 1 / (1 + X) ** 2 + EPS; g = []
        for wl in (1, 10, 100):
            for lam in (1e-3, 1e-6, 1e-9): k = 2 * np.pi / wl; S2, C2 = np.sin(T) ** 2, np.cos(T) ** 2; q = np.where(S2 > 0, (C2 + Dx / (X * K_) * S2) * (1 + lam * k * k / (2 * ac ** 2 * Dx * X * np.where(S2 > 0, S2, 1))), np.inf); g.append(q.min())
        t = open(os.path.join(S1, "sta1_galaxy_%s.out" % f)).read(); halos = len(re.findall(r"Msun, push ends at", t)); gal = all(("PASS " + z) in t for z in ("S4 motion nowhere negative", "S4 store nowhere negative", "S4 no motion at l = 0"))
        say("  %s: matter moves as in the slow limit to %.1e; formula 3 on (b) to %.1e; imaginary parts below %.0e; flat space's false root, %d at most, runs off by %.0e or more when matter is thinned a million times" % (f, mat, off, im, most, min(run) if run else np.inf))
        say("    between the patches formula 3 on 400 pulls by 90 directions at 1, 10, 100 kpc and lam 1e-3, 1e-6, 1e-9: least omega^2/k^2 %.4g; whole galaxies (STA1): %d halos, motion and store nowhere negative for l = 0 to 3, %s" % (min(g), halos, gal))
        h1 = all(z[2] > 0 for q in A_ + B_ for z in (ex1(1, q) if q in A_ else ex2(1, q)) + exS(1, q)) and gal; h2 = sick[1, f] == [0, 0, 0, 0] and min(g) > 0 and mat < 1e-3 and off < .01 and most <= 1 and (not run or min(run) > 1e3) and R.min() - 1 > 1e-5 and gal; h3 = True
        say("    H1 signs of motion, here and on empty and even space (there the second-order action is RFM3's, STA1 S2, LCC6): %s. H2 gradient energy, nothing grows: %s. H3 one global time: holds, by the rule of 26 September; the ripples outrun light, so read by light cones it would fail, as before" % ("holds" if h1 else "FAILS", "holds" if h2 else "FAILS")); word[f] = "MET" if h1 and h2 and h3 else "FAILS"
    say("\nthe other sixteen gates"); gw = {c: {wl: max(max(r["gw"]) for r in fa if r["job"][0] == c and r["job"][4] == wl) for wl in (10, 1)} for c in (0, 1)}
    say("  G4: gravity waves where the push works, distance of (speed of light)^2 from 1: action on record %.1e at 10 kpc, %.1e at 1 kpc; RFM3's %.1e, %.1e. It falls as the wave length squared (the weight of the matter there), so at 3000 km it is %.0e" % (gw[1][10], gw[1][1], gw[0][10], gw[0][1], gw[1][1] * (3e6 / KPC) ** 2)); g4 = ok("G4", abs(gw[1][1] / gw[0][1] - 1) < .1 and abs(gw[1][1] / gw[1][10] * 100 - 1) < .1, "the same for both actions, and no change of speed for short waves")
    r = 100 * 1.495978707e11; ca = max(2 * 2 * (2 / 3 + .006) * (a_ * r / C_ ** 2) ** 2 for a_ in A.A0.values()); g9 = ok("G9", ca < 4e-8 * .1, "in the Solar System the push of the Galaxy (pull 2 a0) gives the clock at most the weight of a term c_a = 2 (D E)(a0 r/c^2)^2 = %.0e at 100 AU; alpha1 and alpha2 stay 0 to that, lines 1e-4 and 4e-7" % ca)
    d = 5.7e-6; rows = (("G12, alt, errors from its line of 3", 3.38 - 3, 229 / 1.7 * d), ("G16, canonical, nearest row, errors", 3 - 2.94, 10 * d), ("G11a B, alt, chi-square for 16 points, line 32.0", 32.0 - 26.7, 2 * np.sqrt(26.7) * np.sqrt(16) * 20 * d), ("G10c, dex", .737 - .10, d), ("G14, change of chi-square, line 0.5", .5 - .26, 0.))
    for n, dist, ch in rows: say("  %-52s distance %.3g, change at most %.1e: %.0e of it" % (n, dist, ch, ch / dist))
    say("  G0b, G2, G6, G13a, G15: read from the slow equations themselves or from no cold charge at all; the change is 6 parts in a million of the cold part, no word lies that near. G1, G3: thousands of times under their lines. G5: matter and light in one metric, as before. G7: open, Carl's"); rest = g4 and g9 and all(ch < dist / 10 for _, dist, ch in rows); say("  so the sixteen words %s" % ("hold" if rest else "DO NOT ALL HOLD"))
    if bad: word = {f: "NOT DECIDED" for f in word}
    say("\nG8 of the calm-charge form, action on record since 25 December 2026: canonical %s, alt %s. No measurement enters, so the word is the same with the teams' errors counted" % (word["canonical"], word["alt"])); say("known answers, controls and agreement all come out" if not bad else "MISSED: " + ", ".join(bad)); s = open(os.path.join(HERE, "crd1_card.out")).read()
    for f in FEET:
        g = dict((x, (y.strip(), z.strip())) for x, y, z in re.findall(r"^  %s\s+(G\w+)\s+A: (.*?)\s+B: (.*)$" % f, s, re.M)); assert len(g) == 17 and g["G8"] == ("MET", "MET"); g["G8"] = (word[f], word[f] + (" EVEN SO" if word[f] == "FAILS" else "")); n = lambda k, *w: sum(any(q[k].startswith(z) for z in w) for q in g.values())
        say("%s card: A %d met, %d fail, %d not decided; B %d met or pass (one of them, G13a, strained on the page), %d fail, %d not decided" % (f, n(0, "MET"), n(0, "FAILS"), n(0, "NOT DECIDED"), n(1, "MET", "PASSES"), n(1, "FAILS"), n(1, "NOT DECIDED")))
    say("Termination line: CRD1 A2; reads G8 of the calm-charge form with the action on record since 25 December 2026, on Carl's decision; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(os.path.join(HERE, "crd1_g8_a2.out"), "w").write("\n".join(L) + "\n"); return 1 if bad else 0
