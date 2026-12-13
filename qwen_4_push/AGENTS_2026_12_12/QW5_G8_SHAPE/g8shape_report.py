"""QW5_G8_SHAPE table builder: reads QW5_G8_SHAPE_results.json and prints the markdown tables of REPORT.md.
Run:  python3 -B g8shape_report.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import g8shape_common as C
J = os.path.join(HERE, "QW5_G8_SHAPE_results.json")
R = json.load(open(J))
rows = R["rows"]
BAND = {"canonical": C.BAND["canonical"], "alt": C.BAND["alt"]}
CGRID = sorted({r["c"] for r in rows})
SHAPE_ORDER = list(C.SHAPES)
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

def cell(r):
    return "".join("Y" if r[k] else "n" for k in ("P1", "P2a", "P2b", "P3", "P4"))

P("## The pass matrices (`P1 P2a P2b P3 P4`, Y = passes, n = fails; footings separate)")
P("")
for klass in ("I", "II", "III"):
    for foot in ("canonical", "alt"):
        idx = {(r["shape"], r["c"]): r for r in rows if r["klass"] == klass and r["foot"] == foot}
        P(f"**class {klass}, {foot}** (band {BAND[foot][0]:.4f}-{BAND[foot][1]:.4f})")
        P("")
        P("| shape | " + " | ".join("c=%g" % c for c in CGRID) + " |")
        P("|---" * (len(CGRID) + 1) + "|")
        for s in [s for s in SHAPE_ORDER if (s, CGRID[0]) in idx]:
            P("| `%s` | " % s + " | ".join(cell(idx[(s, c)]) for c in CGRID if (s, c) in idx) + " |")
        P("")

P("## Numeric rows where P1 (graded S4 in band, bins line met) holds on that footing")
P("")
P("| class | shape | c | foot | chi2 | S4 | EXT | pal4_sw | pal4_shape | r99_P4 pc | park | G8a b c | min F^ | P1 P2a P2b P3 P4 |")
P("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for r in rows:
    if r["P1"]:
        P("| %s | `%s` | %g | %s | %.3f | %.4f | %.4f | %.2g | %.3g | %.2f | %.3f | %d%d%d | %+.4f | %s |"
          % (r["klass"], r["shape"], r["c"], r["foot"], r["chi2"], r["S4"], r["EXT"], r["pal4_switch"],
             r["pal4_shape"], r["r99_P4_pc"], r["park"], r["g8a"], r["g8b"], r["g8c"], r["p4F_min"], cell(r)))
P("")

P("## The c-windows per shape and test (c on the frozen grid where the test passes)")
P("")
P("| class | shape | foot | P1 | P2a | P2b | P3 | P4 |")
P("|---|---|---|---|---|---|---|---|")
for klass in ("I", "II", "III"):
    for s in [s for s in SHAPE_ORDER if any(r["shape"] == s and r["klass"] == klass for r in rows)]:
        for foot in ("canonical", "alt"):
            rs = sorted([r for r in rows if r["klass"] == klass and r["shape"] == s and r["foot"] == foot], key=lambda x: x["c"])
            def w(k):
                cs = [("%g" % r["c"]) for r in rs if r[k]]
                return ", ".join(cs) if cs else "-"
            P("| %s | `%s` | %s | %s | %s | %s | %s | %s |" % (klass, s, foot, w("P1"), w("P2a"), w("P2b"), w("P3"), w("P4")))
P("")

P("## Counts")
P("")
for klass in ("I", "II", "III"):
    for foot in ("canonical", "alt"):
        rs = [r for r in rows if r["klass"] == klass and r["foot"] == foot]
        P("class %s %-9s: %d rows | P1 %d | P2a %d | P2b %d | P3 %d | P4 %d | full pass %d"
          % (klass, foot, len(rs), sum(r["P1"] for r in rs), sum(r["P2a"] for r in rs),
             sum(r["P2b"] for r in rs), sum(r["P3"] for r in rs), sum(r["P4"] for r in rs), sum(r["pass"] for r in rs)))
P("")
OUT.append("")
OUT.append(C.TERMINATION)
open(os.path.join(HERE, "tables.md"), "w").write("\n".join(OUT) + "\n")
