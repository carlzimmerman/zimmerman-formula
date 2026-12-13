"""QW5_G8_SHAPE determinism check: a fresh process recomputes four members and compares them with the
committed results JSON.  Exit 0 iff every compared field agrees to 1e-12.
Members: `din` c=2 (both footings), `gk` c=2 canonical, `step` c=3 canonical — the decisive rows.
Run:  OMP_NUM_THREADS=1 python3 -B g8shape_det.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import g8shape_common as C
HERE = os.path.dirname(os.path.abspath(__file__))
R = {(r["klass"], r["shape"], r["c"], r["foot"]): r for r in json.load(open(os.path.join(HERE, "QW5_G8_SHAPE_results.json")))["rows"]}
CHECK = [("I", "din", 2.0, "canonical"), ("I", "din", 2.0, "alt"), ("I", "gk", 2.0, "canonical"),
         ("I", "step", 3.0, "canonical")]
FIELDS = ("chi2", "S4", "EXT", "pal4_switch", "pal4_shape", "r99_P4_pc", "park", "p4F_min")
M = C.M
bad, n = 0, 0
for kl, sh, c, foot in CHECK:
    m_ = C.member(sh, c, kl, foot)
    g2 = C.g2_full(m_["scr"], foot, C.A0[foot])
    p2 = C.pal4_shape(sh, c, kl, foot)
    su = M.sun_grade(m_["scr"], foot)
    p4 = C.p4(sh)
    got = dict(chi2=g2["chi2"], S4=g2["S4"], EXT=g2["EXT"],
               pal4_switch=M.pal4(m_["scr"], foot, C.A0[foot]), pal4_shape=p2["pal4"],
               r99_P4_pc=p2["r99_P4_pc"], park=su["park"], p4F_min=p4["min_F"])
    ref = R[(kl, sh, c, foot)]
    dev = max(abs(float(got[f]) - float(ref[f])) for f in FIELDS)
    n += 1
    ok = dev <= 1e-12
    bad += (not ok)
    print("  %-3s %-6s c %-4g %-9s max |dev| %.3e  %s" % (kl, sh, c, foot, dev, "PASS" if ok else "FAIL"))
    if not ok:
        print("     " + "; ".join("%s %.17g vs %.17g" % (f, float(got[f]), float(ref[f])) for f in FIELDS if abs(float(got[f]) - float(ref[f])) > 1e-12))
print("determinism: %d/%d members reproduce the committed JSON to 1e-12" % (n - bad, n))
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(0 if bad == 0 else 1)
