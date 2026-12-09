#!/usr/bin/env python3
"""mktables.py -- render the per-row and per-n tables of numbers.json as markdown.

Read-only on numbers.json; writes tables.md.  Deterministic; the parent may re-run it.
"""
import json, os

HERE = os.path.dirname(os.path.abspath(__file__))
N = json.load(open(os.path.join(HERE, "numbers.json")))
out = []
w = out.append

# ---- T1: the 105
w("### T1. The 105 HUDs, row by row (R_out = 3 r_h, f = 0.015 a0)\n")
w("| # | name | r_h [kpc] | R_out [kpc] | M_b [Msun] | g_self [m/s^2] | q can | q alt | D can | nu | S_need |")
w("|---|---|---|---|---|---|---|---|---|---|---|")
for i, r in enumerate(sorted(N["hud_rows"], key=lambda x: -x["q_can"]), 1):
    w("| %d | %s | %.1f | %.1f | %.2e | %.3e | %.2f | %.2f | %+.3f | %.2f | %.3f |"
      % (i, r["name"], r["rh"], r["Rout"], r["Mb"], r["gself"], r["q_can"], r["q_alt"],
         r["D"], r["nu"], r["Sneed"]))
w("")

# ---- T2: SPARC, all 153
w("### T2. SPARC, all 153 graded rows (outer-3 measurement radii; f = 0.015 a0)\n")
w("| name | i | SBd | q can | q alt | q(R_disk) can | D can | nu | sets |")
w("|---|---|---|---|---|---|---|---|---|")
for r in sorted(N["sparc_rows"], key=lambda x: -x["q_can"]):
    w("| %s | %.0f | %.2f | %.2f | %.2f | %.2f | %+.3f | %.2f | %s |"
      % (r["name"], r["inc"], r["SBd"], r["q_can"], r["q_alt"], r["qdisk_can"],
         r["D"], r["nu"], ",".join(r["subset"])))
w("")

# ---- T3: the faint quartile only
w("### T3. SPARC's faint quartile (i >= 60, SBd <= 25th percentile), n = 17\n")
w("| name | i | SBd | q can | q alt | q(R_disk) can | D can | D alt | nu |")
w("|---|---|---|---|---|---|---|---|---|")
for r in sorted([x for x in N["sparc_rows"] if "faint" in x["subset"]], key=lambda x: -x["q_can"]):
    w("| %s | %.0f | %.2f | %.2f | %.2f | %.2f | %+.3f | %+.3f | %.2f |"
      % (r["name"], r["inc"], r["SBd"], r["q_can"], r["q_alt"], r["qdisk_can"],
         r["D"], r["Dalt"], r["nu"]))
w("")

# ---- T4: the monotone per-n table
for foot in ("canonical", "alt"):
    w("### T4%s. Monotone per-n scan, %s\n" % ("a" if foot == "canonical" else "b", foot))
    w("| n | q* | S(WB) | S(105) | D(105) | S(faint) | D(faint) | S(dwarf) | worst/allowance |")
    w("|---|---|---|---|---|---|---|---|---|")
    for r in N["monotone"][foot]["table_record"]:
        w("| %.2f | %.4g | %.4f | %.4f | %+.4f | %.4f | %+.4f | %.4f | %.2f |"
          % (r["n"], r["qstar"], r["S_WB"], r["S105"], r["D105"], r["Sfaint"], r["Dfaint"],
             r["S_dwarf"], r["worst"]))
    w("")

# ---- T5: the band-pass per-n table
for foot in ("canonical", "alt"):
    w("### T5%s. Band-pass per-n scan, %s\n" % ("a" if foot == "canonical" else "b", foot))
    w("| n | q1 | q2 | S(WB) | S(105) | D(105) | S(faint) | D(faint) | S(dwarf) | S(Pal4 core) | worst |")
    w("|---|---|---|---|---|---|---|---|---|---|---|")
    for r in N["bandpass"][foot]["table"]:
        w("| %.1f | %.4g | %.4g | %.4f | %.4f | %+.4f | %.4f | %+.4f | %.4f | %.4f | %.2f |"
          % (r["n"], r["q1"], r["q2"], r["S_WB"], r["S105"], r["D105"], r["Sfaint"],
             r["Dfaint"], r["S_dwarf"], r["S_pal4"], r["worst"]))
    w("")

open(os.path.join(HERE, "tables.md"), "w").write("\n".join(out) + "\n")
print("wrote tables.md (%d lines)" % len(out))
