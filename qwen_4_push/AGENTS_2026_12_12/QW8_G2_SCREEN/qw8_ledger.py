"""QW8_G2_SCREEN ledger: the constraint-by-constraint census of the scan (reads qw8_scan.json).

For every family it prints, per check, the number of graded members that pass that check on BOTH footings,
and the number that pass every check EXCEPT the named one -- i.e. which single line is binding where.
It also prints the closest member to a full pass and its numbers.

kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.
"""
import json

import qw8_common as Q

OUT = []


def P(s=""):
    OUT.append(str(s))
    print(s, flush=True)


SC = json.load(open("qw8_scan.json"))
ROWS = SC["rows"]
CHECKS = ("C1", "C2a", "C3C4", "C5", "C6a", "C6b", "C7")


def fdict(r, foot):
    return r["feet"].get(foot, {})


def ok_check(r, foot, k):
    d = fdict(r, foot)
    if k == "C1":
        return bool(d.get("chi2") is not None and d["chi2"] <= Q.CHI2_LINE
                    and d.get("S4") is not None and Q.band_ok(d["S4"], foot)
                    and d.get("EXT") is not None and Q.band_ok(d["EXT"], foot))
    if k == "C2a":
        return bool(d.get("C2a") is not None and d["C2a"] <= Q.PAL4_LINE)
    if k == "C3C4":
        return bool(d.get("C3C4_ok"))
    if k == "C5":
        return d.get("health") is True
    if k == "C6a":
        return bool(d.get("C6a_ok"))
    if k == "C6b":
        return bool(d.get("mwS") is not None and min(d["mwS"]) >= 0.99)
    if k == "C7":
        return bool(d.get("minF") is not None and d["minF"] >= 0.5)
    raise KeyError(k)


def both(r, k):
    return all(ok_check(r, f, k) for f in Q.FOOT)


def npass(r, drop=()):
    return sum(1 for k in CHECKS if k not in drop and both(r, k))


P("QW8_G2_SCREEN ledger -- constraint census over %d graded members (both footings required)" % len(ROWS))
P("")
P("%-4s %-5s %s" % ("fam", "n", "  ".join("%-6s" % k for k in CHECKS) + "   full  closest"))
for fam in ("F1", "F2", "F3", "F4", "F5", "F6", "F8", "F9"):
    rows = [r for r in ROWS if r["fam"] == fam]
    counts = [sum(1 for r in rows if both(r, k)) for k in CHECKS]
    full = sum(1 for r in rows if all(both(r, k) for k in CHECKS))
    best = max(rows, key=lambda r: (sum(1 for k in CHECKS if both(r, k)),))
    P("%-4s %-5d %s   %-5d %s" % (fam, len(rows), "  ".join("%-6d" % c for c in counts), full,
                                  json.dumps(best["p"], sort_keys=True)))
P("")
P("== which single line, dropped, would let a member through (per family)")
P("%-4s %s" % ("fam", "  ".join("drop %-4s" % k for k in CHECKS)))
for fam in ("F1", "F2", "F3", "F4", "F5", "F6", "F8", "F9"):
    rows = [r for r in ROWS if r["fam"] == fam]
    v = []
    for k in CHECKS:
        n = sum(1 for r in rows if all(both(r, kk) for kk in CHECKS if kk != k))
        v.append(n)
    P("%-4s %s" % (fam, "  ".join("%-9d" % x for x in v)))
P("")
P("== the closest member overall (most checks passed on both footings)")
best = max(ROWS, key=lambda r: (sum(1 for k in CHECKS if both(r, k)),))
P("   %s %s" % (best["fam"], json.dumps(best["p"], sort_keys=True)))
for foot in Q.FOOT:
    d = fdict(best, foot)
    P("   %-9s %s" % (foot, json.dumps(d, sort_keys=True)[:400]))
P("   checks passed on both footings: %s"
  % ([k for k in CHECKS if both(best, k)]))
P("")
P("QW8_G2_SCREEN LEDGER COMPLETE: %d admissible of %d." % (len(SC["admissible"]), len(ROWS)))
json.dump(dict(n=len(ROWS), per_family={fam: dict(n=len([r for r in ROWS if r["fam"] == fam]),
                                                  per_check={k: sum(1 for r in ROWS if r["fam"] == fam and both(r, k))
                                                             for k in CHECKS})
                                          for fam in ("F1", "F2", "F3", "F4", "F5", "F6", "F8", "F9")},
               closest=dict(fam=best["fam"], p=best["p"], passed=[k for k in CHECKS if both(best, k)])),
          open("qw8_ledger.json", "w"), indent=1, default=str)
