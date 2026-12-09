"""
SR_LAW / sr_budget.py -- the rms budget, which is the wall every candidate hits.

G10a's graded SPARC rms is 0.0563 against a 0.0660 line, so a correction may add at most
sqrt(0.0660^2 - 0.0563^2) = 0.0344 dex in quadrature over the same sample.  This script states
that budget as a number of displaced rows, and puts it beside the demand (>= 53 of the 105 must
move by >= 0.547 dex) and beside what a monotone single-key frontier can deliver (G10C_KEY's
exhaustive interval search, recomputed here from the same rows).

Nothing is fitted.  Run:  python3 -B sr_budget.py
"""
import os, sys, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import srdata as S

A0, LINE = 0.0563, 0.0660
BUD = float(np.sqrt(LINE ** 2 - A0 ** 2))
OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


def main():
    HUD, SP = S.load_table()
    nS = len(SP)
    P("SR_LAW rms budget")
    P("  G10a rms %.4f against a %.4f line -> allowed quadrature add %.4f dex" % (A0, LINE, BUD))
    P("  over the %d SPARC rows that is a total squared displacement of %.4f" % (nS, nS * BUD ** 2))
    P("")
    P("  rows that may move by delta and still fit the budget (k = nS*BUD^2/delta^2):")
    for d in (0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.55, 0.65):
        P("     delta %.2f dex -> k = %5.2f rows" % (d, nS * BUD ** 2 / d ** 2))
    P("")
    P("  the demand: the 105 median is %+0.4f and the line is %+0.3f, so 53 of 105 rows must"
      % (float(np.median([x["D"] for x in HUD])), -0.10))
    P("  move by at least %.3f dex (canonical) / %.3f (alt).  At 0.55 dex the budget allows"
      % (-0.10 - float(np.median([x["D"] for x in HUD])), -0.10 - float(np.median([x["Dalt"] for x in HUD]))))
    P("  %.2f SPARC rows in total -- not one.  At 0.30 dex it allows %.1f."
      % (nS * BUD ** 2 / 0.55 ** 2, nS * BUD ** 2 / 0.30 ** 2))
    P("  The correction therefore has to be a step that misses SPARC almost completely.")
    P("")
    P("  What a step of that shape costs, without assuming any functional form (the same")
    P("  exhaustive interval search over every monotone single key that G10C_KEY §4 reports):")
    P("")
    faint = S.sub(SP, "faint")
    gas = S.sub(SP, "gasrich")
    for f, lab in (("fg", "f_gas"), ("lsig", "Sigma_b"), ("lj", "j_b"), ("lr", "R_meas"),
                   ("lreff", "R_eff"), ("lmb", "M_b"), ("lgb", "g_bar"), ("lv", "V_rot")):
        vh = np.array([x[f] for x in HUD]); vs = np.array([x[f] for x in SP])
        vf = np.array([x[f] for x in faint]); vg = np.array([x[f] for x in gas])
        edges = np.unique(np.concatenate([vh, vs]))
        edges = np.concatenate([[edges[0] - 1e-6], edges, [edges[-1] + 1e-6]])
        chl, ch = np.searchsorted(np.sort(vh), edges, "left"), np.searchsorted(np.sort(vh), edges, "right")
        cfl, cf = np.searchsorted(np.sort(vf), edges, "left"), np.searchsorted(np.sort(vf), edges, "right")
        cgl, cg = np.searchsorted(np.sort(vg), edges, "left"), np.searchsorted(np.sort(vg), edges, "right")
        best = None
        for i in range(len(edges)):
            for j in range(i + 1, len(edges)):
                if int(ch[j] - chl[i]) < 53:
                    continue
                k = (int(cf[j] - cfl[i]), int(cg[j] - cgl[i]))
                if best is None or k < best:
                    best = k
        P("     %-8s 53/105 suppressed costs %d/17 faint, %d/31 gas-rich" % (lab, best[0], best[1]))
    P("")
    P("  Read: every single key that reaches half the 105 displaces at least 2 of the 17 faint")
    P("  rows.  Two rows at 0.30 dex is exactly the quadrature budget (%.2f allowed).  So the"
      % (nS * BUD ** 2 / 0.30 ** 2))
    P("  rms budget and the necessary condition cannot both be met by a monotone function of one")
    P("  key.  A multi-feature expression has to beat the interval frontier, and section 3 of the")
    P("  report grades whether any of the searched expressions does.")
    P("")
    P("  S_need = (10^D nu - 1)/(nu - 1), the transmission that would put each row on the law:")
    for lab, rows in (("105 HUDs", HUD), ("SPARC faint", faint), ("SPARC all", SP)):
        q = np.percentile([S.snip(x["D"], x["nu"]) for x in rows], [5, 50, 95])
        P("     %-12s %+7.3f %+7.3f %+7.3f" % (lab, *q))
    json.dump(dict(budget=BUD, allowed_k={str(d): nS * BUD ** 2 / d ** 2 for d in
                                          (0.10, 0.15, 0.20, 0.25, 0.30, 0.40, 0.55, 0.65)}),
              open(os.path.join(HERE, "budget.json"), "w"), indent=1)
    open(os.path.join(HERE, "budget.txt"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
