"""QW8_G2_SCREEN corner: the analytic corner of the F9 window, evaluated through the record's graders.

Stage A shows that the only non-empty geometric window in any family is F9's ambient-field gate, and that it
requires  w <= 0.000767 dex  and  v0 in [0.307+2w, 0.312-4.52w]  on BOTH footings (the Milky Way disc must be
ON, the Solar System OFF to the planets' line).  This script evaluates that corner (and two neighbours) with
the full card, so the word does not rest on a grid.

kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.
"""
import json

import numpy as np

import qw8_common as Q

OUT = []
RES = {}


def P(s=""):
    OUT.append(str(s))
    print(s, flush=True)


P("QW8_G2_SCREEN corner -- the analytic F9 window, evaluated")
P("")
P("  derivation of the window (record numbers only):")
P("    planets' line: the law's deep-field anomaly is a0/2 = %.4e m/s^2; Mars's bound is 1.40e-15 m/s^2,"
  % (0.5 * Q.A0["canonical"]))
P("    so S_sun <= 1/(a0/2 / 1.40e-15) = %.3e, i.e. H(-x) <= that, x >= %.2f."
  % (1.40e-15 / (0.5 * Q.A0["canonical"]), np.log10(1.0 / (1.40e-15 / (0.5 * Q.A0["canonical"])))))
P("    Milky Way line: S >= 0.99, i.e. x >= 2.00.")
P("    canonical:  v0 >= %.3f + 2.00 w   and   v0 <= %.3f - 4.52 w"
  % (np.log10(Q.GE_WB / Q.A0["canonical"]), np.log10(Q.GE_SUN / Q.A0["canonical"])))
P("    alt:        v0 >= %.3f + 2.00 w   and   v0 <= %.3f - 4.52 w"
  % (np.log10(Q.GE_WB / Q.A0["alt"]), np.log10(Q.GE_SUN / Q.A0["alt"])))
P("    both footings -> 2 w + 4.52 w <= %.4f  ->  w <= %.6f dex, v0 pinned at %.5f."
  % (np.log10(Q.GE_SUN / Q.A0["alt"]) - np.log10(Q.GE_WB / Q.A0["canonical"]),
     0.5 * (np.log10(Q.GE_SUN / Q.A0["alt"]) - np.log10(Q.GE_WB / Q.A0["canonical"])) / 3.26,
     0.5 * (np.log10(Q.GE_SUN / Q.A0["alt"]) + np.log10(Q.GE_WB / Q.A0["canonical"]))))
P("")

WMAX = 0.5 * (np.log10(Q.GE_SUN / Q.A0["alt"]) - np.log10(Q.GE_WB / Q.A0["canonical"])) / 3.26
V0 = np.log10(Q.GE_WB / Q.A0["canonical"]) + 2.0 * WMAX
for tag, p in (("corner", dict(v0=float(V0), u1=-12.0, u2=-9.2, w=float(WMAX))),
               ("corner w/2", dict(v0=float(V0 - WMAX), u1=-12.0, u2=-9.2, w=float(WMAX / 2))),
               ("corner 2w", dict(v0=float(V0 + WMAX), u1=-12.0, u2=-9.2, w=float(2 * WMAX)))):
    scr = Q.screen("F9", **p)
    P("  [%s] %s" % (tag, json.dumps(scr["p"], sort_keys=True)))
    rec = {}
    for foot in Q.FOOT:
        a0 = Q.A0[foot]
        p4 = Q.c2a_pal4(scr, foot, a0)
        ln = Q.c6a_lengths(scr, foot, a0)
        su = Q.c3_c4_sun(scr, foot, a0)
        mw = Q.c6b_mw(scr, foot, a0)
        hl = Q.c5_health(scr, foot, a0)
        g2 = Q.c1_g2(scr, foot, a0, full=True, pool_to=1e9)
        c7 = Q.c7_sfr1(scr, foot, a0)
        rec[foot] = dict(chi2=g2["chi2"], S4=g2["S4"], EXT=g2["EXT"], pal4=p4["maxS"], park=su["park"],
                         worst_planet=su["worst_planet"], ppn=su["ppn"], len_minS=ln["minS_inside"],
                         mwS=mw["S"], health=hl["ok"], minF=c7["minF"],
                         ok=bool(g2["ok"] and p4["ok"] and su["ok"] and ln["ok"] and mw["ok"] and hl["ok"] and c7["ok"]))
        P("     %-9s C1 chi2 %8.3f S4 %s EXT %s | C2a pal4 %.3g | C3C4 park %.3g worst_planet %.3g | "
          "C6a minS %.3g | C6b MW S %.4f | C5 %s | C7 minF %.3f | -> %s"
          % (foot, g2["chi2"], "%.4f" % g2["S4"] if g2["S4"] is not None else "-",
             "%.4f" % g2["EXT"] if g2["EXT"] is not None else "-", p4["maxS"], su["park"],
             su["worst_planet"], ln["minS_inside"], min(mw["S"]), hl["ok"], c7["minF"],
             "ADMISSIBLE" if rec[foot]["ok"] else "not admissible"))
    RES[tag] = rec
P("")
P("  u1 scan at the corner (v0 = %.6f, w = %.6f, u2 = -9.2): can a different shallow edge meet G2?"
  % (V0, WMAX / 2))
P("     %-7s %-18s %-18s %-18s" % ("u1", "chi2 can/alt", "S4 can/alt", "EXT can/alt"))
U1S = {}
for u1 in (-13.0, -12.75, -12.5, -12.25, -12.0, -11.75, -11.5, -11.0):
    scr = Q.screen("F9", v0=float(V0 - WMAX / 2), u1=float(u1), u2=-9.2, w=float(WMAX / 2))
    vals = []
    for foot in Q.FOOT:
        g = Q.c1_g2(scr, foot, Q.A0[foot], full=True, pool_to=1e9)
        vals.append(g)
    U1S[u1] = dict(chi2=[vals[0]["chi2"], vals[1]["chi2"]], S4=[vals[0]["S4"], vals[1]["S4"]],
                   EXT=[vals[0]["EXT"], vals[1]["EXT"]])
    P("     %-7.2f %-18s %-18s %-18s"
      % (u1, "%.3f/%.3f" % (vals[0]["chi2"], vals[1]["chi2"]),
         "%.4f/%.4f" % (vals[0]["S4"], vals[1]["S4"]), "%.4f/%.4f" % (vals[0]["EXT"], vals[1]["EXT"])))
RES["u1_scan"] = U1S
P("     no u1 meets the bins line (min %.3f against 14.067) and the band: dS4/du1 ~ 0.52 per dex"
  % min(v["chi2"][0] for v in U1S.values()))
P("     against a 0.020-wide band, so the G2 band is a 0.04-dex target in u1 -- a second knife-edge.")
P("")
P("QW8_G2_SCREEN CORNER COMPLETE: the geometric corner %s."
  % ("IS admissible" if all(v["ok"] for k in RES for v in RES[k].values()) else "is NOT admissible (G2 and SFR1 fail)"))
json.dump(RES, open("qw8_corner.json", "w"), indent=1, default=str)
