#!/usr/bin/env python3
"""CIRN: the paper's three main numbers counted again from positions and redshifts alone, with nothing but Python 3. python3 -B cirn_recount.py -> exit 0 only if they are the stored ones
Reads cirn_companions.csv and cirn_pairs_2024.csv (their first lines say what is in them). Shares no code with cir1.py; angles by spherical trigonometry, distances by its own integral.
Errors are worked out by formula: each big galaxy, or each patch of sky, is one unit, and the squares of what the units add to a share are summed; the larger of the two counts. The paper's own errors come from random draws.
What this cannot check is the choice of the galaxies, since that takes the whole lists.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import csv, json, os, sys
from math import *
H = os.path.dirname(os.path.abspath(__file__)); K = os.path.join(H, "..", "CIR1_do_companions_circle"); C = 299792.458; bad = []
def table(n): return list(csv.DictReader(l for l in open(os.path.join(H, n)) if not l.startswith("#")))
def ok(s, t): print(("ok     " if t else "WRONG  ") + s); t or bad.append(s)
def dist(z, n=40):
    """Mpc, angular diameter distance; flat, H0 67.74, matter 0.3089; Simpson's rule"""
    f = lambda x: 1 / sqrt(.3089 * (1 + x) ** 3 + .6911); h = z / n; return C / 67.74 * h / 3 * (f(0) + f(z) + sum((4 if i % 2 else 2) * f(i * h) for i in range(1, n))) / (1 + z)
def place(a0, d0, a, d):
    """angle between two places on the sky and the direction from the first to the second, both in radians"""
    a0, d0, a, d = map(radians, (a0, d0, a, d)); s = 2 * asin(sqrt(sin((d - d0) / 2) ** 2 + cos(d0) * cos(d) * sin((a - a0) / 2) ** 2)); return s, atan2(cos(d) * sin(a - a0), sin(d) * cos(d0) - cos(d) * sin(d0) * cos(a - a0))
def off(p, q): x = abs(p - q) % (2 * pi); return degrees(abs(pi - x))      # 0: exactly opposite, 180: the same direction
def patch(a, d): return floor(a / 15), floor((sin(radians(d)) + 1) / .15)
def share(rows, minus=None):
    """rows (big galaxy, patch, hit 0 or 1) -> share, error, number; with `minus` the difference of two shares"""
    parts = [(rows, 1)] + ([(minus, -1)] if minus else []); v, e = 0, []
    for r, s in parts: v += s * sum(x[2] for x in r) / len(r)
    for g in (0, 1):
        u = {}
        for r, s in parts:
            p = sum(x[2] for x in r) / len(r)
            for x in r: u[x[g]] = u.get(x[g], 0) + s * (x[2] - p) / len(r)
        e.append(sqrt(sum(y * y for y in u.values())))
    return v, max(e), len(rows)
def same(name, got, st):
    """the counts must be equal, the errors by formula within a tenth of those by draws"""
    ok("%s: %.4f +- %.4f from %d pairs; stored %.4f +- %.4f from %d" % (name, *got, *st), got[2] == st[2] and abs(got[0] - st[0]) < 1e-9 and abs(got[1] / st[1] - 1) < .1)
V = lambda R: 300 * exp(-(R / 300) ** .8)
# ------------------------------------------------------------- first claim
S = {}; [S.setdefault(int(r["system"]), []).append(r) for r in table("cirn_companions.csv")]; P = []; faults = 0; nh = [0, 0]
for n, g in S.items():
    b, c = g[0], g[1:]; assert b["role"] == "big" and len(c) > 1 and all(r["role"] == "sat" for r in c); a0, d0, z0 = float(b["ra"]), float(b["dec"]), float(b["cz"]) / C; D = dist(z0) * 1e3; w = []; M = float(b["lgM"]); faults += not (10 < M + 6e-4 and M - 6e-4 < 11.6 and .002 < z0 < .08); nh[0] += 1; nh[1] += b["rules2014"] == "1"
    for r in c:
        s, t = place(a0, d0, float(r["ra"]), float(r["dec"])); R, v, o = s * D, (float(r["cz"]) - float(b["cz"])) / (1 + z0), r["rules2014"] == "1"; w.append((t, v, r["sdss"] == "1", o)); faults += not (20 <= R * 1.0001 and R * .9999 < 300 and 35.4 < abs(v) < 400 and (r["lgM"] == "" or float(r["lgM"]) <= M - .4 + 2e-3)); faults += o and not (R * .9999 < 150 and abs(v) < V(R) * 1.0001 and z0 < .05)
    P += [(off(w[i][0], w[j][0]), n, patch(a0, d0), int(w[i][1] * w[j][1] < 0), b["sdss"] == "1" and w[i][2] and w[j][2], w[i][3] and w[j][3]) for i in range(len(w)) for j in range(i)]
print("lone galaxies with a pair: %d by the wider rules, %d by those of 2014; pairs %d and %d" % (*nh, len(P), sum(p[5] for p in P))); ok("galaxies that break a rule of Table 1: %d" % faults, faults == 0)
J = json.load(open(os.path.join(K, "cir1_read_A.json"))); cut = lambda lo, hi, new, o14: [p[1:4] for p in P if lo <= p[0] < hi and p[4] != new and (p[5] or not o14)]
for nm, new in (("new pairs", True), ("pairs SDSS could see", False)): q = cut(0, 8, new, True); same("within 8 degrees by the rules of 2014, %s: %d of %d against each other" % (nm, sum(x[2] for x in q), len(q)), share(q), J["claim, " + nm]["0-8"])
q = cut(0, 15, True, False), cut(60, 120, True, False); print("wider rules, new pairs: %d of %d against each other within 15 degrees, %d of %d at 60 to 120" % (sum(x[2] for x in q[0]), len(q[0]), sum(x[2] for x in q[1]), len(q[1]))); same("D, new pairs", share(*q), J["wide, new pairs"]["D"])
# ------------------------------------------------------------- the readable list of pairs
R = table("cirn_pairs_2014.csv"); f = sorted((round(p[0], 2), p[3]) for p in P if p[5] and p[0] < 8); g = sorted((float(r["off"]), int(r["direction"] == "against")) for r in R); h = [(place(*(float(r[k]) for k in ("ra0", "dec0", "ra%d" % j, "dec%d" % j)))[1], (float(r["z%d" % j]) - float(r["z0"])) * C / (1 + float(r["z0"])), float(r["v%d" % j])) for r in R for j in (1, 2)]
ok("cirn_pairs_2014.csv: %d pairs, the same angles and directions as in the long table" % len(R), len(f) == len(g) and all(abs(a[0] - b[0]) < .011 for a, b in zip(f, g)) and sum(a[1] for a in f) == sum(b[1] for b in g) and all(abs(x[1] - x[2]) < .5 for x in h) and all((h[2 * i][2] * h[2 * i + 1][2] < 0) == (r["direction"] == "against") and abs(off(h[2 * i][0], h[2 * i + 1][0]) - float(r["off"])) < .02 for i, r in enumerate(R)))
# ------------------------------------------------------------- second claim
P = []; faults = 0
for n, r in enumerate(table("cirn_pairs_2024.csv")):
    a, d, z, M = ([float(r[k + str(j)]) for j in range(3)] for k in ("ra", "dec", "z", "lgM")); D = dist(z[0]) * 1e3; p = [place(a[0], d[0], a[j], d[j]) for j in (1, 2)]; v = [(z[j] - z[0]) * C / (1 + z[0]) for j in (1, 2)]; P.append((off(p[0][1], p[1][1]), n, patch(a[0], d[0]), int(v[0] * v[1] > 0), z[0] < .065 and all(r["sdss%d" % j] == "1" for j in range(3)), all(r["desi%d" % j] == "1" for j in range(3)), all(r["sdss%d" % j] == "1" for j in range(3))))
    faults += not (11 < M[0] + 6e-4 and M[0] - 6e-4 < 11.5 and .01 < z[0] < .15 and all(100 < s * D * 1.0001 and s * D * .9999 < 1000 for s, _ in p) and all(35.4 < abs(x) < 1000 for x in v) and all(10.08 < x + 6e-4 for x in M[1:]) and M[1] >= M[2] and all(x <= M[0] + 1e-3 for x in M[1:]))
print("heavier galaxies with two companions: %d" % len(P)); ok("galaxies that break a rule of Table 1: %d" % faults, faults == 0); q = [p[1:4] for p in P if p[0] < 90 and not p[4]]; same("within 90 degrees of opposite, new pairs: %d of %d the same way" % (sum(x[2] for x in q), len(q)), share(q), json.load(open(os.path.join(K, "cir1_read_B.json")))["new systems"]["0-90"])
q = [[p[1:4] for p in P if p[0] < 90 and not p[4] and p[5] == t] for t in (True, False)]; print("  all three redshifts from DESI %.3f +- %.3f (%d), the others %.3f +- %.3f (%d)" % (*share(q[0]), *share(q[1])))
q = [[p[1:4] for p in P if p[0] < 90 and not p[4] and p[6] == t] for t in (True, False)]; print("  all three redshifts in SDSS, beyond redshift 0.065: %.3f +- %.3f (%d), the others %.3f +- %.3f (%d)" % (*share(q[0]), *share(q[1])))
print("the same numbers again" if not bad else "NOT the same: %s" % bad); sys.exit(1 if bad else 0)
