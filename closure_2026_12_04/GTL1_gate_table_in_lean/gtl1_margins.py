#!/usr/bin/env python3
"""GTL1 margins: for every arithmetic line, the distance from the deciding number to the line in the row's own units and
as a ratio (number / line), from gtl1_facts.json only (exact rationals, printed to 4 significant figures). Arithmetic
on quoted numbers; no new physics. The chi^2 quantile for G11a's p >= 0.01 clause is computed here for the margin only
and is not certified.

    python3 gtl1_margins.py -> gtl1_margins.out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import json
import os
from decimal import Decimal
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
FA = json.load(open(os.path.join(HERE, "gtl1_facts.json")))
V = {f["id"]: Fraction(Decimal(f["value"])) for f in FA["facts"]}


def g(x):
    return "%.4g" % float(x)


rows = []


def row(gate, foot, word, what, number, line, distance, ratio, move):
    rows.append((gate, foot, word, what, g(number), g(line), distance, ratio, move))


for ft, k in (("canonical", "c"), ("alt", "a")):
    p = V["line.g1.park"]
    for nm in ("q2max", "rich", "routeF"):
        x = V["g1.%s.%s" % (k, nm)]
        row("G1", ft, "PASSES", "Q2 %s <= Park" % nm, x, p, g(p - x) + " s^-2 below", g(x / p), "-")
    row("G1", ft, "PASSES", "moving-Sun Cassini, ratio to its line", V["g1.cassini_ms"], 1, g(1 - V["g1.cassini_ms"]) + " below", g(V["g1.cassini_ms"]), "-")
    lo, hi = V["line.g2.%s.lo" % k], V["line.g2.%s.hi" % k]
    gv = 1 + V["g2.gv_minus_1"]
    row("G2", ft, "FAILS", "gamma_v in [%s, %s]" % (g(lo), g(hi)), gv, lo, g(lo - gv) + " below the band's low edge",
        "(gamma_v-1)/(lo-1) = " + g(V["g2.gv_minus_1"] / (lo - 1)),
        "gamma_v - 1 must rise from 8.1e-6 to >= %s (x %s)" % (g(lo - 1), g((lo - 1) / V["g2.gv_minus_1"])))
    row("G3", ft, "PASSES", "|gamma-1| < 2.3e-5", V["g3.%s.gamma" % k], V["line.s1.gamma"], g(V["line.s1.gamma"] - V["g3.%s.gamma" % k]) + " below", g(V["g3.%s.gamma" % k] / V["line.s1.gamma"]), "-")
    row("G3", ft, "PASSES", "|beta-1| < 1e-4", V["g3.%s.beta" % k], V["line.s1.beta"], g(V["line.s1.beta"] - V["g3.%s.beta" % k]) + " below", g(V["g3.%s.beta" % k] / V["line.s1.beta"]), "-")
    fl = V["line.g6.%s.floor" % k]
    resc = V["g3.mars"] * (V["g3.lstar_ref"] / fl) ** 2
    row("G3", ft, "PASSES", "Mars / bound at 24 pc", V["g3.mars"], 1, g(1 - V["g3.mars"]), g(V["g3.mars"]), "-")
    row("G3", ft, "PASSES", "Mars / bound rescaled to the floor %s pc" % g(fl), resc, 1, g(1 - resc), g(resc), "-")
    row("G3", ft, "PASSES", "moving-Sun Mars / bound (24 pc)", V["g3.mars_ms"], 1, g(1 - V["g3.mars_ms"]), g(V["g3.mars_ms"]), "-")
    dv = V["g4.%s.dv" % k]
    row("G4", ft, "PASSES", "|dv/c| inside [-3e-15, 7e-16]", dv, V["line.g4.hi"], g(V["line.g4.hi"] - dv) + " below the upper edge", g(dv / V["line.g4.hi"]), "-")
    ls, fl = V["g6.%s.lstar" % k], V["line.g6.%s.floor" % k]
    row("G6", ft, "PASSES", "adopted L* >= D10 floor", ls, fl, g(ls - fl) + " pc above", g(ls / fl), "-")
    row("G9", ft, "PASSES", "alpha residual < |alpha2| bound", V["g9.resid"], V["line.g9.alpha2"], g(V["line.g9.alpha2"] - V["g9.resid"]) + " below", g(V["g9.resid"] / V["line.g9.alpha2"]), "-")
    row("G9", ft, "PASSES", "leaf-tilt alpha2-equivalent < bound", V["g9.tilt"], V["line.g9.alpha2"], g(V["line.g9.alpha2"] - V["g9.tilt"]) + " below", g(V["g9.tilt"] / V["line.g9.alpha2"]), "-")
    x = V["g10a.%s.rms" % k]
    row("G10a", ft, "PASSES", "SPARC rms <= 0.0660", x, V["line.g10a"], g(V["line.g10a"] - x) + " dex below", g(x / V["line.g10a"]), "-")
    if k == "c":
        x = V["g10b.c.tilt"]
        row("G10b", ft, "FAILS", "FG1 tilt <= 0.15", x, V["line.g10b"], g(x - V["line.g10b"]) + " above (" + g((x - V["line.g10b"]) / V["g10b.c.sd"]) + " bootstrap sd)", g(x / V["line.g10b"]),
            "tilt must fall by more than %s (to <= 0.15)" % g(x - V["line.g10b"]))
    else:
        x = V["g10b.a.tilt"]
        row("G10b", ft, "PASSES", "FG1 tilt <= 0.15", x, V["line.g10b"], g(V["line.g10b"] - x) + " below", g(x / V["line.g10b"]), "-")
    x = V["g10d.%s" % k]
    row("G10d", ft, "FAILS", "ellipticals offset <= 0.15 dex", x, V["line.g10d"], g(x - V["line.g10d"]) + " dex above", g(x / V["line.g10d"]),
        "offset must fall by more than %s dex (to <= 0.15)" % g(x - V["line.g10d"]))
    s05, d05 = V["g11a.%s.g05_sig" % k], V["g11a.%s.g05" % k]
    row("G11a", ft, "FAILS", "0.5-1.1 Mpc group within 2 sigma", s05, 2, g(s05 - 2) + " sigma beyond", g(s05 / 2),
        "logA must fall from %s to <= %s dex (by %s dex) [clause 1 of 3]" % (g(d05), g(d05 * 2 / s05), g(d05 - d05 * 2 / s05)))
    s13, d13 = V["g11a.%s.g13_sig" % k], V["g11a.%s.g13" % k]
    row("G11a", ft, "FAILS", "1.3-2.7 Mpc group within 2 sigma", abs(s13), 2, g(abs(s13) - 2) + " sigma beyond", g(abs(s13) / 2),
        "|logA| must fall from %s to <= %s dex (by %s dex) [clause 2 of 3]" % (g(abs(d13)), g(abs(d13) * 2 / abs(s13)), g(abs(d13) - abs(d13) * 2 / abs(s13))))
    c2 = V["g11a.%s.chi2" % k]
    row("G11a", ft, "FAILS", "chi^2 p >= 0.01 (48 dof)", c2, Fraction("73.68"), g(c2 - Fraction("73.68")) + " above chi^2(0.99, 48) = 73.68 (scipy, margin only)", g(c2 / Fraction("73.68")),
        "chi^2 must fall from %s to <= 73.68 [clause 3 of 3]" % g(c2))
    for nm, s, ss in (("D1 KiDS isolated", "A", "sA"), ("D2 GH1 hosts", "D2", "sD2")):
        a, sa = V["g11c.%s.%s" % (k, s)], V["g11c.%s.%s" % (k, ss)]
        row("G11c", ft, "PASSES", "|A-1| <= 2 sigma_tot, %s" % nm, abs(a - 1), 2 * sa, g(2 * sa - abs(a - 1)) + " inside", g(abs(a - 1) / (2 * sa)), "-")
    cells = [V["g13a.%s.%s" % (k, c)] for c in ("f1h1", "f1h2", "f2h1", "f2h2")]
    row("G13a", ft, "FAILS", "|Z| <= 2 in a cell (OTA1, 4 cells)", min(cells), 2, g(min(cells) - 2) + " above (smallest cell)", g(min(cells) / 2),
        "smallest cell Z must fall by %s for CELL-DEPENDENT; largest (%s) by %s for every cell to pass" % (g(min(cells) - 2), g(max(cells)), g(max(cells) - 2)))
    chiF, chiH = V["g12.%s.chiF" % k], V["g12.%s.chiH" % k]
    d = chiH - chiF
    row("G12", ft, "PASSES", "LFL1 Delta = chi2_halo - chi2_formB; rival preferred needs Delta <= -9", d, -9, g(d + 9) + " from -9", "-", "-")
    gm, sb, ed = V["g15.%s.gamma" % k], V["g15.%s.sigma_b" % k], V["g15.%s.edge" % k]
    row("G15", ft, "NOT DECIDED", "screened-excluded edge", gm, ed, g(ed - gm) + " below (" + g((ed - gm) / sb) + " sigma_b)", g(gm / ed), "-")

out = ["GTL1 margins (from gtl1_facts.json; exact rationals; 4 significant figures)",
       "gate | footing | word | clause | number | line | distance | ratio | what would have to move (FAILS rows)"]
out += [" | ".join(r) for r in rows]
out.append("NOTE G1: AX1's 'margin >= 2.8e7 (Park)' is 5.2e-27 / 1.86e-34 = %s rounded; from the quoted max 1.9e-34 it is %s."
           % (g(V["line.g1.park"] / V["g1.c.q2max"]), g(V["line.g1.park"] / V["g1.ax1.max"])))
out.append("NOTE G3: TABLE.md's 'Mars 0.21 at 21.68 pc' is 0.173 x (24/21.68)^2 = %s." % g(V["g3.mars"] * (24 / V["line.g6.c.floor"]) ** 2))
out.append("NOTE G15: (gamma-1)/sigma_b canonical %s, alt %s (TABLE.md prints +2.19 / +2.75)."
           % (g((V["g15.c.gamma"] - 1) / V["g15.c.sigma_b"]), g((V["g15.a.gamma"] - 1) / V["g15.a.sigma_b"])))
out.append("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
open(os.path.join(HERE, "gtl1_margins.out"), "w").write("\n".join(out) + "\n")
print("\n".join(out))
