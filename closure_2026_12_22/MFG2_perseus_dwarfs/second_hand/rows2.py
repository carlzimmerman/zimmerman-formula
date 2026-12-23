#!/usr/bin/env python3
"""MFG2 second hand: all rows of the comparison, per footing.   python3 rows2.py canonical|alt [quick]
Readings: B made-up skies' own spread and chance to get a radius (fair by cross2.py); Bc the same with no radius under 0.55 kpc; C plain half-number radius with published errors, no bias; A the plan's mix (not fair, see cross2.py). Information only."""
import sys
from compare2 import *
foot = sys.argv[1]; R_ = {"B": dict(full=1), "Bc": dict(full=1, cutoff=55), "C": dict(plain=1), "A": dict()}; have = lambda v: os.path.exists(os.path.join(H, "cache", f"tab_{foot}_{v}.npz")); top = {}
for k, o in R_.items(): r = show(foot, dict(o), 300, True, "reading " + k); top[k] = r["gal"]; [print("   carry %s in %s:" % (q, k), " ".join("%s %+.1f" % (a[5:], b) for a, b in r["gal"][q][:6])) for q in ("LH", "LS", "ES")]
print("\nvariations: D (share of redraws), * where the word differs from the reading's own; pairs L-H, L-S, E-H, E-S, H-S")
VR = [("as is", {})] + [(n, dict(var=v)) for n, v in (("friction x 0.67", "f067"), ("friction x 1.5", "f150"), ("stars' mass x 2", "m2"), ("stars' mass / 2", "mhalf"), ("sizes made round", "circ"), ("halo cut at 3 R_e", "cut")) if have(v)] + [("8 billion years", dict(age=8)), ("one nucleus in every world", dict(read=2)), ("rings weighted evenly", dict(read=1)), ("start rule with a bend", dict(quad=1)), ("no usual start beyond 4 R_e", dict(smax=400)), ("starts scatter by 0.3 or more", dict(tmin=30)), ("true radii near the paper's stacks", dict(stack=1)), ("only nucleated", dict(only="nuc")), ("N of 15 or more", dict(only="rich")), ("flag 0", dict(only="flag0")), ("above 1e8 Msun only", dict(only="heavy")), ("below 1e8 Msun only", dict(only="light"))]
for k in ("B", "Bc", "C"):
    print("reading", k); w0 = None
    for nm, v in VR + [("without the 3 that carry L-S most", dict(drop=tuple(a for a, b in top[k]["LS"][:3]))), ("without the 3 that carry L-H most", dict(drop=tuple(a for a, b in top[k]["LH"][:3]))), ("without the 5 that carry L-S for S most", dict(drop=tuple(a for a, b in sorted(top[k]["LS"], key=lambda t: t[1])[:5])))]:
        if k == "C" and v.get("read"): continue
        r = words(foot, dict(R_[k], **v), gof=False)[0]; P = ("LH", "LS", "EH", "ES", "HS"); w = {q: word(r["D"][q], r["share"][q], q[0], q[1]) for q in P}; w0 = w0 or w
        print("  %-40s" % nm + " | ".join("%+6.1f (%.2f)%s" % (r["D"][q], r["share"][q], "*" if w[q] != w0[q] else " ") for q in P) + " | starts of light: " + " ".join("%s %.1f" % (x, r["start"][x][0]) for x in W), flush=True)
