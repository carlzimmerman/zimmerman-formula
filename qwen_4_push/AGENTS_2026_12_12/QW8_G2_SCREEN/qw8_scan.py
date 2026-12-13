"""QW8_G2_SCREEN Stage B: the record-grader scan over the frozen families and the F9 refinement box.

Every member is graded by mut1_core's own graders (BinsHarness + ArmHarness pooled S4/EXT, pal4, r99,
sun_grade, bkey_kinetic_ok content) on BOTH footings; the screen parameters are identical on both footings.

Order (cheap first): C2a pal4 -> C6a SPARC lengths -> C3/C4 the Sun -> C6b MW -> C5 health -> C1 bins chi2
-> C1 pooled S4/EXT (only when the bins line passes) -> C7 SFR1.  A point that fails an early check is not
credited with a later number.

Prints one line per ADMISSIBLE point and a per-family table of counts; writes qw8_scan.json.
kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.
"""
import itertools
import json
import sys
import time

import numpy as np

import qw8_common as Q

T0 = time.time()
OUT = []
REC = []


def P(s=""):
    OUT.append(str(s))
    print(s, flush=True)


U = np.round(np.arange(-13.0, -8.99 + 1e-9, 0.5), 3)          # frozen: 9 values
V = np.round(np.arange(-3.0, 1.0 + 1e-9, 0.5), 3)             # frozen: 9 values
W = (0.15, 0.25, 0.5, 1.0, 2.0)                                # frozen widths
W6 = (0.15, 0.25, 0.5, 1.0)                                    # frozen F6 widths
GRID = dict(u=U, v=V, w=W)


def grade(scr, keep_all=False):
    """both footings; returns compact record."""
    rec = dict(fam=scr["fam"], p=dict(scr["p"]), feet={}, all_ok=False)
    okall = True
    for foot in Q.FOOT:
        a0 = Q.A0[foot]
        d = {}
        d["C2a"] = Q.c2a_pal4(scr, foot, a0)
        if not d["C2a"]["ok"]:
            rec["feet"][foot] = dict(C2a=d["C2a"]["maxS"], stop="C2a")
            okall = False
            continue
        d["C6a"] = Q.c6a_lengths(scr, foot, a0)
        if not d["C6a"]["ok"]:
            rec["feet"][foot] = dict(C2a=d["C2a"]["maxS"], C6a_ok=False, C6a_minS=d["C6a"]["minS_inside"], C6a_r99=d["C6a"]["max_pc"], stop="C6a")
            okall = False
            continue
        d["C3C4"] = Q.c3_c4_sun(scr, foot, a0)
        if not d["C3C4"]["ok"]:
            rec["feet"][foot] = dict(C2a=d["C2a"]["maxS"], C6a_ok=True, C6a_minS=d["C6a"]["minS_inside"],
                                     C6a_r99=d["C6a"]["max_pc"], park=d["C3C4"]["park"],
                                     C3C4_ok=bool(d["C3C4"]["ok"]), worst_planet=d["C3C4"]["worst_planet"],
                                     ppn=d["C3C4"]["ppn"], stop="C3C4")
            okall = False
            continue
        d["C6b"] = Q.c6b_mw(scr, foot, a0)
        d["C5"] = Q.c5_health(scr, foot, a0)
        if not (d["C6b"]["ok"] and d["C5"]["ok"]):
            rec["feet"][foot] = dict(C2a=d["C2a"]["maxS"], C6a_ok=True, C6a_minS=d["C6a"]["minS_inside"],
                                     C6a_r99=d["C6a"]["max_pc"], mwS=d["C6b"]["S"], health=d["C5"]["ok"], stop="C6b/C5")
            okall = False
            continue
        d["C1"] = Q.c1_g2(scr, foot, a0, full=True)
        d["C7"] = Q.c7_sfr1(scr, foot, a0)
        rec["feet"][foot] = dict(C2a=d["C2a"]["maxS"], C6a_ok=True, C6a_minS=d["C6a"]["minS_inside"],
                                 C6a_r99=d["C6a"]["max_pc"], park=d["C3C4"]["park"],
                                 C3C4_ok=bool(d["C3C4"]["ok"]), worst_planet=d["C3C4"]["worst_planet"],
                                 ppn=d["C3C4"]["ppn"],
                                 mwS=d["C6b"]["S"], health=d["C5"]["ok"], chi2=d["C1"]["chi2"],
                                 S4=d["C1"]["S4"], EXT=d["C1"]["EXT"], minF=d["C7"]["minF"],
                                 growth=d["C7"]["growth"],
                                 ok=all(d[k]["ok"] for k in ("C1", "C2a", "C5", "C6a", "C6b", "C7"))
                                 and d["C3C4"]["ok"])
        if not rec["feet"][foot]["ok"]:
            okall = False
    rec["all_ok"] = okall
    return rec


def dumps(rec):
    return json.dumps(rec, default=str, sort_keys=True)


P("QW8_G2_SCREEN Stage B -- record-grader scan (mut1_core read-only; both footings; no pooling)")
P("start %.1f s" % (time.time() - T0))

# ---------------------------------------------------------------- the frozen grids
FROZEN = []
for u0 in U:
    for w in W:
        FROZEN.append(Q.screen("F1", u0=u0, w=w))
for v0 in V:
    for w in W:
        FROZEN.append(Q.screen("F2", v0=v0, w=w))
for u0 in U:
    for v0 in V:
        for w in W:
            FROZEN.append(Q.screen("F3", u0=u0, v0=v0, w=w))
            FROZEN.append(Q.screen("F4", u0=u0, v0=v0, w=w))
for i, u0 in enumerate(U):
    for u1 in U:
        if u1 < u0:
            for w in W:
                FROZEN.append(Q.screen("F5", u0=u0, u1=u1, w=w))
for v0 in V:
    for u1 in U:
        for u2 in U:
            if u1 < u2:
                for w in W6:
                    FROZEN.append(Q.screen("F6", v0=v0, u1=u1, u2=u2, w=w))
for v0 in V:
    for u2 in U:
        for w in W:
            FROZEN.append(Q.screen("F8", v0=v0, u2=u2, w=w))
for v0 in V:
    for u1 in U:
        for u2 in U:
            if u1 < u2:
                for w in W6:
                    FROZEN.append(Q.screen("F9", v0=v0, u1=u1, u2=u2, w=w))
P("frozen grid members: %d" % len(FROZEN))

# ---------------------------------------------------------------- the F9 refinement box (Stage A window)
REFINE = []
for v0 in (0.308, 0.310, 0.312, 0.320, 0.330, 0.350):
    for u1 in (-12.5, -12.0, -11.5, -11.0):
        for u2 in (-9.9, -9.5, -9.2, -9.0, -8.8):
            if u1 < u2:
                for w in (0.001, 0.0025, 0.005, 0.01, 0.02, 0.05):
                    REFINE.append(Q.screen("F9", v0=float(v0), u1=float(u1), u2=float(u2), w=float(w)))
P("F9 refinement members (Stage B2, D3): %d" % len(REFINE))

for tag, lst in (("FROZEN", FROZEN), ("REFINE", REFINE)):
    P("")
    P("== %s" % tag)
    for i, scr in enumerate(lst):
        rec = grade(scr)
        rec["set"] = tag
        REC.append(rec)
        if rec["all_ok"]:
            P("  ADMISSIBLE %s" % dumps(scr))
        if (i + 1) % 500 == 0:
            P("   ... %d/%d, %.0f s" % (i + 1, len(lst), time.time() - T0))

# ---------------------------------------------------------------- summary
P("")
P("== summary per family (both footings required)")
ADM = [r for r in REC if r["all_ok"]]
P("%-4s %-6s %-6s %-8s %-9s %-9s %-8s %-8s %s"
  % ("fam", "n", "adm", "noC7", "noC7noC1", "bestC2a", "bestS4c", "bestS4a", "best p"))

KEYS = ("C1", "C2a", "C2b", "C3C4", "C5", "C6a", "C6b", "C7")


def nfail(r, drop=()):
    """number of failed checks over both footings, ignoring the checks in `drop`."""
    n = 0
    for foot in Q.FOOT:
        d = r["feet"].get(foot, {})
        if "stop" in d:
            # stopped early: count the checks we know fail plus the rest as failed
            n += len([k for k in KEYS if k not in drop]) - 1
            continue
        for k in KEYS:
            if k in drop:
                continue
            if k == "C2b":
                continue                     # reported beside C2a, never gating
            if k == "C1":
                ok = (d.get("chi2") is not None and d["chi2"] <= Q.CHI2_LINE
                      and d.get("S4") is not None and Q.band_ok(d["S4"], foot)
                      and d.get("EXT") is not None and Q.band_ok(d["EXT"], foot))
            elif k == "C2a":
                ok = d.get("C2a") is not None and d["C2a"] <= Q.PAL4_LINE
            elif k == "C3C4":
                ok = bool(d.get("C3C4_ok"))
            elif k == "C5":
                ok = bool(d.get("health"))
            elif k == "C6a":
                ok = bool(d.get("C6a_ok"))
            elif k == "C6b":
                ok = d.get("mwS") is not None and min(d["mwS"]) >= 0.99
            elif k == "C7":
                ok = d.get("minF") is not None and d["minF"] >= 0.5
            if not ok:
                n += 1
    return n


for fam in ("F1", "F2", "F3", "F4", "F5", "F6", "F8", "F9"):
    rows = [r for r in REC if r["fam"] == fam]
    adm = [r for r in rows if r["all_ok"]]
    noC7 = [r for r in rows if nfail(r, drop=("C7",)) == 0]
    noC7C1 = [r for r in rows if nfail(r, drop=("C7", "C1")) == 0]
    best = min(rows, key=lambda r: (nfail(r), nfail(r, drop=("C7",), ))) if rows else None
    b = best["feet"].get("canonical", {}) if best else {}
    ba = best["feet"].get("alt", {}) if best else {}
    P("%-4s %-6d %-6d %-8d %-9d %-9s %-9s %-9s %s" % (
        fam, len(rows), len(adm), len(noC7), len(noC7C1),
        ("%.3g" % b["C2a"]) if b.get("C2a") is not None else "-",
        ("%.4f" % b["S4"]) if b.get("S4") is not None else "-",
        ("%.4f" % ba["S4"]) if ba.get("S4") is not None else "-",
        dumps(best["p"]) if best else "-"))
P("")
P("ADMISSIBLE (all checks, both footings): %d of %d graded members." % (len(ADM), len(REC)))
if ADM:
    for r in ADM:
        P("  %s  %s" % (r["fam"], dumps(r["p"])))
P("")
P("QW8_G2_SCREEN STAGE B COMPLETE: %d admissible of %d graded, %.0f s."
  % (len(ADM), len(REC), time.time() - T0))
json.dump(dict(n=len(REC), admissible=[dict(fam=r["fam"], p=r["p"]) for r in ADM], rows=REC),
          open("qw8_scan.json", "w"), indent=1, default=str)
