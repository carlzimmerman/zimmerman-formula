#!/usr/bin/env python3
"""CRD1 amendment A3: the reading of gate G8 from both programs' numbers. Called by  python3 -W ignore -B crd1_g8_a3.py read  -> crd1_g8_a3.out"""
import os, re, sys, json; sys.dont_write_bytecode = True
import numpy as np
import crd1_g8_a2 as A, crd1_g8_a3 as B3
HERE, FEET, C_, KPC = A.HERE, A.FEET, 2.99792458e8, 3.0856776e19
def galaxies():
    """the clock's equation on whole galaxies: every term that can be negative against -D^2, by Hardy's inequality (Int |D n|^2 >= Int n^2/(4 r^2)). (1) the answer of the flux to the clock: at most A times B, A = sup 2r 8 pi P sqrt(W''), B = sup 2r s/sqrt(W''). (2) the even background: 12 pi nu Y 4 r^2, doubled for the potential's own answer, nu five times today's mean of all cold matter"""
    sys.path.insert(0, os.path.join(HERE, "..", "CCT1_can_one_term_steady_the_action")); import cct1_halo as C; out = []
    for f in FEET:
        for M in (1e9, 1e10, 1e11, 3e11):
            h = C.Halo(M, f); r = np.geomspace(1e-3 * h.re, h.rt * .9999, 20001); q = h.at(r); w2 = 1 / q["Kl"]; a, b = (2 * r * 8 * np.pi * q["P"] * np.sqrt(w2)).max(), (2 * r * q["s"] / np.sqrt(w2)).max(); nu = 5 * 40 * C.GM; out.append((f, M, a * b, 2 * (12 * np.pi * nu * q["y"] * 4 * r * r).max(), (4 * np.pi * q["rho"] * 4 * r * r).max()))
    return out
def main():
    L, bad = [], []
    def say(s=""): L.append(s); print(s, flush=True)
    def ok(n, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "MISS", n, s)); (None if c else bad.append(n)); return c
    get = lambda n: json.load(open(os.path.join(HERE, "crd1_g8_a%s.json" % n))); a, b = A.patches(); P = a + b; key = lambda j: tuple([j[0]] + [float("%.12g" % z) for z in j[1:]]); tab = lambda n: {key(r["job"][1:]): r for r in get(n)}
    ev, old, fo, off, s2, s2o = (tab(n) for n in ("3_first_even", "3_first_lam", "3_first_forced", "3_first_off", "3_second_helper", "3_second_lam")); assert [len(z) for z in (ev, old, fo, off, s2, s2o)] == [192, 192, 72, 72, 192, 12]; ax = lambda q: q[2] == 0; rel = lambda x, y: max(abs(u / v - 1) for u, v in zip(x, y)) if len(x) == len(y) else 9.
    say("CRD1 A3: gate G8 of the calm-charge form with the even clock, on record since 26 December 2026. kappa = 1/2 and 5.41 FITTED; footings never pooled")
    say("\nnumber of patches with a motion beyond two gravity waves and three for each kind of matter")
    for f in FEET:
        n = lambda T, Q: "%d of %d" % (sum(T[key(q)]["n"] != 8 for q in Q if q[0] == f and key(q) in T), sum(q[0] == f and key(q) in T for q in Q)); say("  %-9s even clock, first program: (a) %s, (b) %s; second: (a) %s, (b) %s | old clock, first: (a) %s, (b) %s; second: (b) %s | merely forced: (a) %s | push off: (a) %s" % (f, n(ev, a), n(ev, b), n(s2, a), n(s2, b), n(old, a), n(old, b), n(s2o, b), n(fo, a), n(off, a)))
    nd = sum(ev[key(q)]["n"] != s2[key(q)]["n"] for q in P); md = max((rel(sorted(ev[key(q)]["mat"]), s2[key(q)]["mat"]), q) for q in P); ok("two programs", nd == 0 and md[0] < 1e-3, "the number of motions differs on %d of 192 patches, matter's omega^2 by %.1e at most (%s)" % (nd, *md))
    say("\nknown answers and controls"); a2 = {key(r["job"][1:]): r["extra"][0]["w"] for r in get("2_first_a") if r["job"][0] == 1 and r["extra"]}; a2.update({key(r["job"][1:]): r["rows"][0]["w"] for r in get("2_first_b") if r["job"][0] == 1})
    near = lambda T, q: min([abs((z[0] if isinstance(z, list) else z) / a2[key(q)] - 1) for z in T[key(q)]["ex"]] + [9.]); O = [q for q in P if not ax(q)]
    seen = ok("1 the old clock, the ripple", all(old[key(q)]["n"] == (8 if ax(q) else 9) for q in P), "one extra ripple on %d of %d patches off the flux's line, on %d of %d along it" % (sum(old[key(q)]["n"] == 9 for q in O), len(O), sum(old[key(q)]["n"] != 8 for q in P if ax(q)), len(P) - len(O)))
    GM = 6.6743e-11 * 1.98892e30 / C_ ** 2 / KPC; fac = {key(q): 1 - 8 * np.pi * 4e6 * GM / ((2 * np.pi / q[3]) ** 2 * q[4]) for q in O}; full = {key(q): old[key(q)]["ex"][0][0] / a2[key(q)] for q in O}; Q2 = [q for q in b if key(q) in s2o]
    say("AS THE PAGE HAS IT, MISSED: 1, its omega^2 at full density is off A2's by more than 1 per cent on %d of 168 patches, by a factor of %.3g at worst; the second program the same on its 12 (apart from the first by %.0e). Reason, STA1's D3: matter held by hand charges for tilted slices. The factor is 1 - 8 pi G rho/(lam k^2) to %.1e on all 168, nothing fitted. DEPARTURES.md, A3 D1" % (sum(abs(z - 1) > .01 for z in full.values()), min(full.values()), max(abs(s2o[key(q)]["ex"][0] / old[key(q)]["ex"][0][0] - 1) for q in Q2), max(abs(full[z] - fac[z]) for z in full)))
    to, te, t2 = tab("3_first_lam_thin"), tab("3_first_even_thin"), tab("3_second_lam_thin"); assert [len(z) for z in (to, te, t2)] == [192, 192, 12]
    ok("1 the old clock, its omega^2, matter thinned a billion times", all(to[key(q)]["n"] == (8 if ax(q) else 9) for q in P) and max(near(to, q) for q in O) < .01, "A2's to %.1e at worst on 168 patches" % max(near(to, q) for q in O))
    ok("1 the same, second program", len(Q2) == 12 and all(t2[key(q)]["n"] == 9 for q in Q2) and max(near(t2, q) for q in Q2) < .01, "12 patches of (b), one extra on each; A2's omega^2 to %.1e" % max(near(t2, q) for q in Q2))
    ok("even clock, matter thinned a billion times", all(te[key(q)]["n"] == 8 and not te[key(q)]["ex"] for q in P), "the false term hides nothing: an extra motion on %d of 192" % sum(te[key(q)]["n"] != 8 for q in P))
    ok("2 push off", all(off[key(q)]["n"] == 8 and len(off[key(q)]["gw"]) == 2 and not off[key(q)]["ex"] for q in a), "no extra motion and two gravity waves on %d of 72" % sum(off[key(q)]["n"] == 8 for q in a))
    ok("3 merely forced", all(fo[key(q)]["n"] == 9 for q in a if not ax(q)), "the extra ripple is back on %d of 48 patches off the flux's line" % sum(fo[key(q)]["n"] == 9 for q in a if not ax(q)))
    B3.load(); sg = B3.sign_control(); ok("4 sign", sg[0] and sg[1] and all(z > 0 for z in sg[0]) and all(z < 0 for z in sg[1]), "gravity waves' energy %s; with the sign of gravity's own part turned round %s" % (sg[0], sg[1]))
    say("\nthe rule"); G = galaxies(); word = {}
    for f in FEET:
        Q = [q for q in P if q[0] == f]; R = [ev[key(q)] for q in Q]; S = [s2[key(q)] for q in Q]; slow = max(rel(r["mat"], r["slow"]) for r in R); vs = max(rel(r["mat"], old[key(q)]["mat"]) for q, r in zip(Q, R)); im = max(r["im"] for r in R); ring = [z for r in R for z in r["mat_sign"] if z]; gs = [z for r in R for z in r["gw_sign"]]
        say("  %s: matter as in the slow limit to %.1e, as with the old clock to %.1e; imaginary parts below %.0e; energy positive for %d of %d gravity waves and %d of %d ringing motions of matter; gravity waves at the speed of light to %.1e" % (f, slow, vs, im, sum(z > 0 for z in gs), len(gs), sum(z > 0 for z in ring), len(ring), max(max(r["gw"]) for r in R if r["job"][4] <= 10)))
        for _, M, t1, t2, t3 in [g for g in G if g[0] == f]: say("    %.0e Msun: terms of the clock's equation that can be negative, times 4 r^2: flux %.1e, even background %.1e (allowed 1e-3; the calm charge's own weight, positive, reaches %.1e)" % (M, t1, t2, t3))
        h1 = all(r["n"] == 8 and len(r["gw"]) == 2 for r in R + S) and all(z > 0 for z in gs + ring); h2 = not any(r["ex"] for r in R + S) and slow < 1e-3 and vs < 1e-3 and all(g[2] + g[3] < 1e-3 for g in G if g[0] == f); word[f] = "MET" if h1 and h2 else "FAILS"
        say("    H1 signs of motion: %s. H2 nothing grows, the clock's equation is elliptic: %s. H3 one global time: holds, by the rule of 26 September; clock, helper and push follow from the whole slice at once, so read by light cones it would fail, as before" % ("holds" if h1 else "FAILS", "holds" if h2 else "FAILS"))
    say("\nthe other sixteen gates"); gw = {wl: max(max(ev[key(q)]["gw"]) for q in a if q[3] == wl) for wl in (10, 1)}; g1 = {wl: max(max(old[key(q)]["gw"]) for q in a if q[3] == wl) for wl in (10, 1)}
    g4 = ok("G4", all(abs(gw[w] / g1[w] - 1) < .1 for w in gw), "gravity waves where the push works, distance of (speed of light)^2 from 1: even clock %.1e at 10 kpc, %.1e at 1 kpc; old clock %.1e, %.1e" % (gw[10], gw[1], g1[10], g1[1]))
    d = 3.83e-5; rows = (("G12, alt, errors from its line of 3", 3.38 - 3, 229 / 1.7 * d), ("G16, canonical, nearest row, errors", 3 - 2.94, 10 * d), ("G11a B, alt, chi-square for 16 points, line 32.0", 32.0 - 26.7, 2 * np.sqrt(26.7) * np.sqrt(16) * 20 * d), ("G10c, dex", .737 - .10, d))
    for n, dist, ch in rows: say("  %-52s distance %.3g, change at most %.1e: %.1f per cent of it" % (n, dist, ch, 100 * ch / dist))
    say("  G14: the change of chi-square was 0.06, or 0.26 against the lensing map, at lam = 0.001, line 0.5; with no lam it is 0. G9: with no push the helper is 0 and the equations are Einstein's on even slices; with the Galaxy's push A2's bound, 1e-27 against 4e-7, stands (by hand). G0b, G2, G6, G13a, G15: read from the slow equations at rest, which do not change, or from no cold charge at all. G1, G3: thousands of times under their lines. G5: matter and light in one metric. G7: open, Carl's")
    rest = g4 and all(ch < dist / 10 for _, dist, ch in rows); say("  so the sixteen words %s" % ("hold" if rest else "DO NOT ALL HOLD"))
    if bad: word = {f: "NOT DECIDED" for f in word}
    say("\nG8 of the calm-charge form, action on record since 26 December 2026: canonical %s, alt %s. No measurement enters, so the word is the same with the teams' errors counted" % (word["canonical"], word["alt"])); say("controls and agreement come out, the first one only after it was put right (DEPARTURES.md, A3 D1); by the letter of the page the word would be NOT DECIDED" if not bad else "MISSED: " + ", ".join(bad)); s = open(os.path.join(HERE, "crd1_card.out")).read()
    for f in FEET:
        g = dict((x, (y.strip(), z.strip())) for x, y, z in re.findall(r"^  %s\s+(G\w+)\s+A: (.*?)\s+B: (.*)$" % f, s, re.M)); assert len(g) == 17 and g["G8"] == ("MET", "MET"); g["G8"] = (word[f], word[f] + (" EVEN SO" if word[f] == "FAILS" else "")); n = lambda k, *w: sum(any(q[k].startswith(z) for z in w) for q in g.values())
        say("%s card: A %d met, %d fail, %d not decided; B %d met or pass (one of them, G13a, strained on the page), %d fail, %d not decided" % (f, n(0, "MET"), n(0, "FAILS"), n(0, "NOT DECIDED"), n(1, "MET", "PASSES"), n(1, "FAILS"), n(1, "NOT DECIDED")))
    say("Termination line: CRD1 A3; reads G8 of the calm-charge form with the action on record since 26 December 2026, on Carl's decision; kappa = 1/2 and 5.41 FITTED; footings never pooled."); open(os.path.join(HERE, "crd1_g8_a3.out"), "w").write("\n".join(L) + "\n"); return 1 if bad else 0
