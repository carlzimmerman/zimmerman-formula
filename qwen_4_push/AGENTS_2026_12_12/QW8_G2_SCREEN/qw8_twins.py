"""QW8_G2_SCREEN twins T1-T4: each must FAIL on content (the harness must catch it).

T1 DROP-PHI  the best ambient-only screen (F2, ON where g_amb > a0) offered as a one-invariant screen
T2 DROP-AMB  the best potential-only screen (F1, ON where |Phi|/c^2 is shallow) offered as a one-invariant screen
T3 LAW-OFF   S = 0 everywhere offered as a screen
T4 LAW-ON    S = 1 everywhere offered as a screen

Convention (the record's MUTATE convention): this script EXITS 1 when every twin is caught, and exits 0 if
any twin passes -- a passing twin means the criteria are wrong, and DEPARTURES.md says so.

kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.
"""
import json
import sys

import qw8_common as Q

OUT = []
VERD = {}


def P(s=""):
    OUT.append(str(s))
    print(s, flush=True)


KEYS = ("C1", "C2a", "C3C4", "C5", "C6a", "C6b")


def run(tag, scr):
    rec = dict(tag=tag, p=dict(scr.get("p", {})), fam=scr.get("fam"), feet={}, caught=None)
    for foot in Q.FOOT:
        a0 = Q.A0[foot]
        p4 = Q.c2a_pal4(scr, foot, a0)
        ln = Q.c6a_lengths(scr, foot, a0)
        su = Q.c3_c4_sun(scr, foot, a0)
        mw = Q.c6b_mw(scr, foot, a0)
        hl = Q.c5_health(scr, foot, a0)
        g2 = Q.c1_g2(scr, foot, a0, full=True)
        c7 = Q.c7_sfr1(scr, foot, a0)
        fails = []
        if not g2["ok"]:
            fails.append("C1")
        if not p4["ok"]:
            fails.append("C2a")
        if not su["ok"]:
            fails.append("C3C4")
        if not hl["ok"]:
            fails.append("C5")
        if not ln["ok"]:
            fails.append("C6a")
        if not mw["ok"]:
            fails.append("C6b")
        if not c7["ok"]:
            fails.append("C7")
        rec["feet"][foot] = dict(chi2=g2["chi2"], S4=g2["S4"], pal4=p4["maxS"], park=su["park"],
                                 lenSP=ln["minS_inside"], mwS=mw["S"], health=hl["ok"], minF=c7["minF"],
                                 fails=fails)
    rec["caught"] = any(rec["feet"][f]["fails"] for f in Q.FOOT)
    return rec


P("QW8_G2_SCREEN twins -- each twin must be caught on content")
TW = [
    ("T1_DROP_PHI", Q.screen("F2", v0=0.0, w=0.25)),
    ("T2_DROP_AMB", Q.screen("F1", u0=-11.0, w=0.25)),
    ("T3_LAW_OFF", Q.M.member(scr=Q.M.single(Q.M.factor("B", "step", L=1e30 * Q.PC)))["scr"]),
    ("T4_LAW_ON", Q.M.member(scr=Q.M.single(Q.M.factor("B", "step", L=1e-30 * Q.PC)))["scr"]),
]
for tag, scr in TW:
    rec = run(tag, scr)
    VERD[tag] = rec
    P("")
    P("  [%s] %s" % (tag, "CAUGHT" if rec["caught"] else "PASSED -- CRITERIA WRONG"))
    for foot in Q.FOOT:
        d = rec["feet"][foot]
        P("     %-9s chi2 %8.3f  S4 %s  pal4 %.3g  park %.3g  SPARC minS %.3g  MW S %s  health %s  minF %.4f  fails %s"
          % (foot, d["chi2"], ("%.4f" % d["S4"]) if d["S4"] is not None else "-", d["pal4"], d["park"],
             d["lenSP"], ["%.3g" % x for x in d["mwS"]], d["health"], d["minF"], d["fails"]))
P("")
allc = all(VERD[t]["caught"] for t, _ in TW)
P("QW8_G2_SCREEN TWINS: %d/%d caught on content." % (sum(1 for t, _ in TW if VERD[t]["caught"]), len(TW)))
json.dump(VERD, open("qw8_twins.json", "w"), indent=1, default=str)
if allc:
    P("exit 1 = every twin caught (the harness bites).")
    sys.exit(1)
P("exit 0 = A TWIN PASSED: the criteria are wrong (see DEPARTURES.md).")
sys.exit(0)
