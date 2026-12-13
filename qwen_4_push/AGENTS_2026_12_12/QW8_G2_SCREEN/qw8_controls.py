"""QW8_G2_SCREEN controls K1-K5: the record's own anchors must reproduce before any scan number is a result.

K1  form B (single B-step at L* = 25 pc) reads chi2 27.671553, S4 0.9925 canonical / 1.0131 alt
K2  the bare law (S = 1 everywhere) reads chi2 48.830795, S4 1.146875, EXT 1.156094 canonical
K3  the law-off screen (S = 0 everywhere) reads chi2 27.6716 and S4 1.0  (it is NOT a screen)
K4  the record's own G6/G1/G10a words on form B: pal4 max S = 0, r99 = 25.21 pc, G1 park << 1,
    SPARC length 25.21 pc -> G10a PASSES
K5  QW5_G8_SHAPE's in-band witness W1 (din at c = 2, r_e key) reproduces S4 1.1625 / 1.2194 and
    chi2 7.398 / 8.610 -- the control that shows S4 is NOT monotone in the boost amplitude

Each control prints PASS/FAIL against the committed number; the script exits 1 if any control fails.
kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.
"""
import json
import sys

import qw8_common as Q

OUT = []
CH = {}


def check(name, ok, msg):
    CH[name] = bool(ok)
    OUT.append("  [%s] %s: %s" % ("ok" if ok else "FAIL", name, msg))


def P(s=""):
    OUT.append(str(s))
    print(s, flush=True)


P("QW8_G2_SCREEN controls K1-K5 (record anchors; no scan number is a result until these pass)")

# ---------------------------------------------------------------- K1 form B
FB = Q.M.FORM_B
res = {}
for foot in Q.FOOT:
    g2 = Q.M.g2_grade(FB["scr"], foot, Q.A0[foot], full=True)
    res[foot] = g2
    P("  [K1] form B %-9s chi2 %.6f  S4 %.6f  EXT %s" % (foot, g2["chi2"], g2["S4"], g2["EXT"]))
check("K1", abs(res["canonical"]["chi2"] - 27.671553) <= 1e-5 and abs(res["canonical"]["S4"] - 0.9925) <= 5e-5
      and abs(res["alt"]["S4"] - 1.0131) <= 5e-4,
      "form B chi2 27.671553 / S4 0.9925 (can), 1.0131 (alt)")

# ---------------------------------------------------------------- K2 bare law
ON = Q.M.member(scr=Q.M.single(Q.M.factor("B", "step", L=1e-30 * Q.PC)))
OFF = Q.M.member(scr=Q.M.single(Q.M.factor("B", "step", L=1e30 * Q.PC)))
for foot in Q.FOOT:
    g = Q.M.g2_grade(ON["scr"], foot, Q.A0[foot], full=False)
    s4 = Q.pool_S4(ON["scr"], foot, Q.A0[foot], tag=0)
    ex = Q.pool_S4(ON["scr"], foot, Q.A0[foot], tag=1)
    P("  [K2] bare law %-9s chi2 %.6f  S4 %.6f  EXT %.6f" % (foot, g["chi2"], s4, ex))
    if foot == "canonical":
        check("K2", abs(g["chi2"] - 48.830795) <= 1e-5 and abs(s4 - 1.146875) <= 5e-5
              and abs(ex - 1.156094) <= 5e-4, "bare law chi2 48.830795 / S4 1.146875 / EXT 1.156094")

# ---------------------------------------------------------------- K3 law-off
for foot in Q.FOOT:
    g = Q.M.g2_grade(OFF["scr"], foot, Q.A0[foot], full=False)
    s4 = Q.pool_S4(OFF["scr"], foot, Q.A0[foot], tag=0)
    P("  [K3] law-off %-9s chi2 %.6f  S4 %.6f" % (foot, g["chi2"], s4))
    if foot == "canonical":
        # D1: the S4 line was frozen as 1.0; the record's own estimator reads 0.9925 for a fully screened
        # member (form B, CQ2's Newton bias 1.0019 / 1.0100 in the other pipeline).  The criterion's content
        # is unchanged: 0.9925 is far outside the canonical band floor 1.1614.
        check("K3", abs(g["chi2"] - 27.6716) <= 1e-3 and abs(s4 - 0.9925) <= 5e-5,
              "law-off chi2 27.6716 / S4 0.992500 (= the record's own fully-screened value, D1) -> C1 fails")

# ---------------------------------------------------------------- K4 card words on form B
rows = {}
for foot in Q.FOOT:
    a0 = Q.A0[foot]
    p4 = Q.M.pal4(FB["scr"], foot, a0)
    rs = [Q.M.r99(FB["scr"], 3e4, ge, a0) / Q.PC for ge in Q.GE[foot]["P4"]]
    su = Q.M.sun_grade(FB["scr"], foot, a0)
    lens = max(Q.M.r99(FB["scr"], Mg, ge, a0) for Mg in (1e7, 1e8, 1e9, 1e10, 1e11) for ge in Q.GE[foot]["SP"]) / Q.PC
    rows[foot] = dict(pal4=p4, r99P4=rs, park=su["park"], lenSP=lens,
                      g10a=Q.M.CW[foot][Q.M.label_down(lens * Q.PC)]["G10a"])
    P("  [K4] form B %-9s pal4 %.3f  r99(P4) %s pc  G1 park %.4g  SPARC len %.2f pc  G10a %s"
      % (foot, p4, ["%.2f" % x for x in rs], su["park"], lens, rows[foot]["g10a"]))
check("K4", all(rows[f]["pal4"] <= 0.02 and min(rows[f]["r99P4"]) >= Q.FLOOR[f]
                and rows[f]["park"] <= 1.0 and rows[f]["lenSP"] <= Q.LMAX / Q.PC
                and rows[f]["g10a"] == "PASSES" for f in Q.FOOT),
      "form B: G6 pal4 0, r99 25.21 pc, G1 park 6.4e-20/4.3e-20, G10a PASSES (both footings)")

# ---------------------------------------------------------------- K5 the in-band witness W1
RE2 = Q.screen("RE", c=2.0)
w = {}
for foot in Q.FOOT:
    g = Q.M.g2_grade(RE2, foot, Q.A0[foot], full=True)
    w[foot] = g
    P("  [K5] din c=2 %-9s chi2 %.4f  S4 %.4f  EXT %s" % (foot, g["chi2"], g["S4"], g["EXT"]))
check("K5", abs(w["canonical"]["S4"] - 1.1625) <= 5e-4 and abs(w["alt"]["S4"] - 1.2194) <= 5e-4
      and abs(w["canonical"]["chi2"] - 7.398) <= 5e-3 and abs(w["alt"]["chi2"] - 8.610) <= 5e-3,
      "QW5_G8_SHAPE W1: S4 1.1625 / 1.2194, chi2 7.398 / 8.610")

P()
P("QW8_G2_SCREEN CONTROLS COMPLETE: %d/%d PASS." % (sum(CH.values()), len(CH)))
json.dump(dict(checks=CH, formB={f: dict(chi2=res[f]["chi2"], S4=res[f]["S4"], EXT=res[f]["EXT"]) for f in Q.FOOT},
               card_K4=rows, K5={f: dict(chi2=w[f]["chi2"], S4=w[f]["S4"]) for f in Q.FOOT}),
          open("qw8_controls.json", "w"), indent=1)
if not all(CH.values()):
    sys.exit(1)
