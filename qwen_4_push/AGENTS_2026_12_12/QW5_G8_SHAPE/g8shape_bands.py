"""QW5_G8_SHAPE supplementary: the shape geometry against BOTH Pal-4 external-field bands.

For every shape: the 2% point x_002 = h^-1(0.02), the 100% point x_hi = inf{x: h = 1}, the ratio, and the
Pal-4 screen test on (a) the record's own GE["P4"] list that mut1_core.pal4 grades and (b) D10's x_e band
that TWO_LENGTH quotes.  Then the exact c the P2b clause needs on each band.

Fast: no wide-binary grading.  Run:  OMP_NUM_THREADS=1 python3 -B g8shape_bands.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys, math, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import g8shape_common as C
M, G, MSUN, PC = C.M, C.G, C.MSUN, C.PC
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

XE_P4 = {"canonical": (0.0747, 0.1346), "alt": (0.0678, 0.1178)}
P("QW5_G8_SHAPE supplementary: shape geometry vs both Pal-4 external-field bands")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
P("")

def pal4_ge(scr, foot, a0x, ges):
    """M.pal4's own test set, with an explicit external-field list."""
    rlo = (2 * G * 3e4 * MSUN / 1.660e-28) ** (1 / 3)
    r = np.geomspace(min(rlo, M.L95[foot]) * 0.999, M.L95[foot], 200)
    out = []
    for ge in ges:
        ctx = dict(r=r, M=3e4, T=2 * G * 3e4 * MSUN / r ** 3,
                   g=np.sqrt((G * 3e4 * MSUN / r ** 2) ** 2 + ge ** 2), rho=0.0 * r)
        out.append(float(np.max(M.S_member(scr, ctx, a0x, ge))))
    return max(out)

# ---- the shape geometry
P("## The shape geometry (x in units of the shape's own length ell)")
P("")
P("| shape | x_002 (h=0.02) | x_hi (h=1) | x_002/x_hi | h(0.867) | note |")
P("|---|---|---|---|---|---|")
GEO = {}
for s in C.SHAPES:
    xs = np.geomspace(1e-8, 1e4, 4000001)
    h = C.h_shape(s, xs, None)
    i2 = int(np.argmax(h >= 0.02))
    x002 = float(xs[i2])
    xhi = C.SHAPES[s]["x_hi"]
    h867 = float(C.h_shape(s, np.array([0.8672]), None)[0])
    GEO[s] = dict(x002=x002, x_hi=xhi, ratio=x002 / xhi if xhi != math.inf else 0.0, h_0867=h867)
    P("| `%s` | %.4f | %s | %s | %.4f | %s |"
      % (s, x002, ("%.4f" % xhi) if xhi != math.inf else "inf",
         ("%.4f" % (x002 / xhi)) if xhi != math.inf else "0 (asymptotic)", h867, C.SHAPES[s]["note"]))
P("")

# ---- both bands
P("## Pal 4 with the shape alone: the record's GE band vs D10's x_e band")
P("")
P("| foot | band | r_e at M = 3e4 (pc) | floor (pc) | P2b needs |")
P("|---|---|---|---|---|")
for foot in C.FOOT:
    a0 = C.A0[foot]
    for lab, ges in (("record GE", M.GE[foot]["P4"]),
                     ("D10 x_e", [XE_P4[foot][0] * a0, XE_P4[foot][1] * a0])):
        re_lo = min(math.sqrt(G * 3e4 * MSUN / g) / PC for g in ges)
        re_hi = max(math.sqrt(G * 3e4 * MSUN / g) / PC for g in ges)
        P("| %s | %s | %.2f-%.2f | %.2f | x_002 >= floor/(c r_e) = %.3f/c |"
          % (foot, lab, re_lo, re_hi, C.FLOOR[foot], C.FLOOR[foot] / re_lo))
P("")
P("## The P2b word and the Pal-4 max S, per shape and c (both bands; footings separate)")
P("")
P("| foot | band | shape | c | ell_P4 pc | pal4_shape | P2b |")
P("|---|---|---|---|---|---|---|")
ROWS = []
for foot in C.FOOT:
    a0 = C.A0[foot]
    for lab, ges in (("record GE", M.GE[foot]["P4"]),
                     ("D10 x_e", [XE_P4[foot][0] * a0, XE_P4[foot][1] * a0])):
        for s in C.SHAPES:
            for c in C.CGRID:
                sm_ = C.single_member(s, c, "I")
                p4 = pal4_ge(sm_["scr"], foot, a0, ges)
                re_lo = min(math.sqrt(G * 3e4 * MSUN / g) / PC for g in ges)
                ell = c * re_lo
                ok = bool(p4 <= C.PAL4_LINE)
                ROWS.append(dict(foot=foot, band=lab, shape=s, c=c, ell_pc=ell, pal4=p4, P2b=ok))
                P("| %s | %s | `%s` | %g | %.2f | %.3g | %s |" % (foot, lab, s, c, ell, p4, "Y" if ok else "n"))
P("")
P("## What the two bands say together")
P("")
for foot in C.FOOT:
    for lab in ("record GE", "D10 x_e"):
        rs = [r for r in ROWS if r["foot"] == foot and r["band"] == lab]
        ok = [r for r in rs if r["P2b"]]
        P("  %-9s %-9s: P2b passes in %d of %d (shape, c) cells; %s"
          % (foot, lab, len(ok), len(rs),
             ("e.g. " + ", ".join("`%s` c=%g" % (r["shape"], r["c"]) for r in ok[:6])) if ok else "none"))

# ---- the hard-minimum cap (IIIh): the beside-variant of class III
P("")
P("## The HARD cap at L* (class IIIh: ell = min(c r_e, L*)), the variant printed beside class III")
P("")
P("| foot | shape | c | ell_P4 pc | pal4_shape | P2b | switch_ok (G8c) |")
P("|---|---|---|---|---|---|---|")
HROWS = []
for foot in C.FOOT:
    a0 = C.A0[foot]
    for s in C.SHAPES:
        for c in C.CGRID:
            sm_ = C.single_member(s, c, "IIIh")
            p4 = M.pal4(sm_["scr"], foot, a0)
            g8c, _ = M.switch_ok(M.switch(a0, [C.factor(s, c, "IIIh")], [dict(C.STEP25)]), a0)
            re_lo = min(math.sqrt(G * 3e4 * MSUN / g) / PC for g in M.GE[foot]["P4"])
            ell = C.ell_of(c, re_lo, "IIIh")
            HROWS.append(dict(foot=foot, shape=s, c=c, ell_pc=ell, pal4=p4, P2b=bool(p4 <= C.PAL4_LINE), g8c=bool(g8c)))
            P("| %s | `%s` | %g | %.2f | %.3g | %s | %s |"
              % (foot, s, c, ell, p4, "Y" if p4 <= C.PAL4_LINE else "n", "Y" if g8c else "n"))
P("")
for foot in C.FOOT:
    rs = [r for r in HROWS if r["foot"] == foot]
    both = [r for r in rs if r["P2b"] and r["g8c"]]
    P("  %-9s hard cap: P2b %d/%d, G8c %d/%d, both %d/%d %s"
      % (foot, sum(r["P2b"] for r in rs), len(rs), sum(r["g8c"] for r in rs), len(rs), len(both), len(rs),
         ("(" + ", ".join("`%s` c=%g" % (r["shape"], r["c"]) for r in both[:8]) + ")") if both else ""))
json.dump(dict(geometry=GEO, rows=ROWS, hard_cap=HROWS, termination=C.TERMINATION),
          open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "g8shape_bands.json"), "w"),
          indent=1, default=float)

P("")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "g8shape_bands.out"), "w").write("\n".join(OUT) + "\n")
