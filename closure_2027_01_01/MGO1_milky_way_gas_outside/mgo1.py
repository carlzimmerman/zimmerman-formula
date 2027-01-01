#!/usr/bin/env python3
"""MGO1 (FROZEN_CRITERIA.md): does the ordinary matter counted around the Milky Way reach what the capture rule (CPT1) needs?
Capture: X >= 5.41 P / D, P = ordinary matter of the patch, D = 66e9 Msun (stars 54e9, cold gas 12e9; CAN1, MTL1).
Census C = D + H + W + M + L_out; L_out = max(0, L - (Z_halo/Z_sun)(H + W)), L = MTL1's loss by metals.
Every mass and its source is in SRC below; how each was read is in RESULT.md.
python3 -I -B mgo1.py
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
LOG, OK = [], []
def P(s=""): print(s, flush=True); LOG.append(s)
def check(s, good): OK.append(bool(good)); P("  %s  %s" % ("PASS" if good else "FAIL", s))

NAT, R_ = 5.41, 0.4
S_STARS, G_COLD = 54e9, 12e9; D = S_STARS + G_COLD
X_LO = {"alt": 11.9, "canonical": 16.0}; X_MID, X_TOP = 17.6, 23.2
YIELD = {"low": 0.97, "high": 2.05}                                   # MTL1, solar metals per mass of stars formed
need = lambda X: X / NAT * D
loss = lambda y: max(0.0, y / (1 - R_) * S_STARS - S_STARS - G_COLD)   # MTL1's count, gas at the Sun's share of metals

# ---- the census's inputs, Msun; each (value, source, radius, how read) ----
HOT = {}      # filled from the look-up: name -> (mass inside 200-300 kpc, source, note)
COOL = {}     # Milky Way's own cool/warm gas, outside the disc, Magellanic material not in it
COS = {}      # other galaxies of the Milky Way's size (shown, no vote)
MAG = {}      # Magellanic system: gas and stars
exec(open(os.path.join(HERE, "mgo1_sources.py")).read())             # the table of sources (data only)

def census(H, W, Mg, y, zh, mag_stars=True):
    Mtot = Mg["gas"] + (Mg["stars"] if mag_stars else 0.0)
    L = loss(YIELD[y]); Lout = max(0.0, L - zh * (H + W))
    return D + H + W + Mtot + Lout, Lout

def word(C, foot):
    lo, top = need(X_LO[foot]), need(X_TOP)
    if C > top: return "PASSES THE TOP"
    if C >= lo: return "THE CENSUS REACHES IT"
    return "FALLS SHORT, BY %.1fe9 Msun (%.0f per cent)" % ((lo - C) / 1e9, 100 * (lo - C) / lo)
short = lambda w: w.split(",")[0]

def line(lab, C, Lout, foot="alt"):
    w = word(C, foot); xs = NAT * C / D
    beyond = lambda X: max(0.0, 1 - C / need(X))
    P("  %-58s C %6.1fe9 (lost outside %5.1fe9)  X by census %5.1f  beyond the virial radius at X %4.1f / 17.6 / 23.2: %4.2f %4.2f %4.2f  %s"
      % (lab, C / 1e9, Lout / 1e9, xs, X_LO[foot], beyond(X_LO[foot]), beyond(X_MID), beyond(X_TOP), w))
    return w

P("MGO1: the census of ordinary matter around the Milky Way against the capture rule's need")
P("  D = %.0fe9; need at X = 11.9 (alt) %.1fe9, at 16 (canonical) %.1fe9, at 17.6 %.1fe9, top 23.2 %.1fe9" % (D / 1e9, need(11.9) / 1e9, need(16) / 1e9, need(17.6) / 1e9, need(23.2) / 1e9))
P("\nsources (mass in 1e9 Msun)")
for tab, T in (("hot corona", HOT), ("cool and warm gas, Milky Way", COOL), ("cool gas, other galaxies like it (shown)", COS), ("Magellanic system", MAG)):
    P("  " + tab)
    for k, v in T.items():
        if isinstance(v, tuple): P("    %-16s %7.1f   %s" % (k, v[0] / 1e9, v[1]))
        else: P("    %-16s %7.1f" % (k, v / 1e9))

P("\nknown answers")
nomag = {"gas": 0.0, "stars": 0.0}
for y, want in (("low", 7.2), ("high", 15.1)):
    C, _ = census(0.0, 0.0, nomag, y, ZH_MAIN); check("no halo gas, %s yield: X at least %.2f (MTL1 %.1f)" % (y, NAT * C / D, want), abs(NAT * C / D - want) < 0.05)
check("need at 11.9 = %.1fe9 (145.2e9 by hand), top 23.2 = %.1fe9 (283.0e9)" % (need(11.9) / 1e9, need(23.2) / 1e9), abs(need(11.9) - 145.2e9) < 0.1e9 and abs(need(23.2) - 283.0e9) < 0.1e9)
check("every mass in the vote has a source read at least by abstract", all(len(v) >= 3 and v[2] for T in (HOT, COOL) for v in T.values()))

Hm = HOT[MAIN_HOT][0]; W = COOL_MAIN; Mg = {"gas": MAG["gas"][0], "stars": MAG["stars"][0]}
hot_sorted = sorted(HOT, key=lambda k: HOT[k][0]); LOW_HOT, HIGH_HOT = hot_sorted[0], hot_sorted[-1]

P("\nthe vote (alt)")
C, Lo = census(Hm, W, Mg, "low", ZH_MAIN); WORD = line("main: %s, low yield, Z_halo %.1f" % (MAIN_HOT, ZH_MAIN), C, Lo)
P("\nrows that can add FRAGILE")
fr = []
for lab, args in (("lowest corona: " + LOW_HOT, (HOT[LOW_HOT][0], W, Mg, "low", ZH_MAIN)), ("highest corona: " + HIGH_HOT, (HOT[HIGH_HOT][0], W, Mg, "low", ZH_MAIN)),
                  ("high yield", (Hm, W, Mg, "high", ZH_MAIN)), ("all the loss inside (Z_halo 1)", (Hm, W, Mg, "low", 1.0))):
    c, l = census(*args); w = line(lab, c, l); fr += [lab] * (short(w) != short(WORD))
P("\nsabotage")
c, l = census(0.0, W, Mg, "low", ZH_MAIN); ws = line("S1: corona at zero", c, l); check("S1 gives FALLS SHORT", short(ws) == "FALLS SHORT")

P("\nshown, no vote")
P("  every corona, low and high yield (alt)")
for k in hot_sorted:
    for y in ("low", "high"): c, l = census(HOT[k][0], W, Mg, y, ZH_MAIN); line("%s, %s yield" % (k, y), c, l)
P("  canonical (need %.1fe9)" % (need(16) / 1e9))
for lab, args in (("main", (Hm, W, Mg, "low", ZH_MAIN)), ("lowest corona", (HOT[LOW_HOT][0], W, Mg, "low", ZH_MAIN)), ("highest corona", (HOT[HIGH_HOT][0], W, Mg, "low", ZH_MAIN)), ("high yield", (Hm, W, Mg, "high", ZH_MAIN)), ("highest corona, high yield", (HOT[HIGH_HOT][0], W, Mg, "high", ZH_MAIN))):
    c, l = census(*args); line(lab, c, l, "canonical")
P("  cool gas as in other galaxies of the Milky Way's size, in place of the Milky Way's own")
for k, v in COS.items():
    for y in ("low", "high"): c, l = census(Hm, v[0], Mg, y, ZH_MAIN); line("W = %s, %s yield" % (k, y), c, l)
for zh in (0.1, 1.0):
    c, l = census(Hm, W, Mg, "high", zh); line("Z_halo %.1f, high yield" % zh, c, l)
c, l = census(Hm, W, Mg, "low", ZH_MAIN, mag_stars=False); line("Magellanic stars left out", c, l)

ok = all(OK)
P("\nWORD: %s%s" % (WORD, (", FRAGILE (" + "; ".join(fr) + ")") if fr else "") if ok else "\nWORD: NOT EVALUABLE")
P("checks: %d of %d pass" % (sum(OK), len(OK)))
P("MGO1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
open(os.path.join(HERE, "mgo1.out"), "w").write("\n".join(LOG) + "\n")
