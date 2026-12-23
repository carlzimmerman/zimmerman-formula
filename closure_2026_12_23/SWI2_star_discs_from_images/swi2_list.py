#!/usr/bin/env python3
"""SWI2: the galaxies of SWI1 that are in the atlas, with place, tilt of the image and angular size. No speed is read here.
python3 -B swi2_list.py     writes swi2_targets.csv
Information only. Adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import sys, os, csv
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "SWI1_stars_weighed_inside"))
import swi1 as S
E, LI = S.E, S.E.LI
rows = list(csv.DictReader(open(LI.SGA)))
if "-v" in sys.argv: print("atlas columns:", ", ".join(rows[0].keys())); print(rows[0])
at = {}
for x in rows: at.setdefault((round(float(x["ra"]), 5), round(float(x["dec"]), 5)), x)
name = {LI.key(x["galaxy"]): x for x in rows if x["galaxy"]}
old = E.mk; E.mk = lambda n, D_, a, *r: dict(old(n, D_, a, *r), at=(round(a["ra"], 5), round(a["dec"], 5)))
out = [("fresh", g["n"], at[g["at"]]) for g in S.sample("fresh")] + [("sparc", g["n"], name[LI.key(g["n"])]) for g in S.sample("sparc") if LI.key(g["n"]) in name]
f = lambda x, k: float(x[k]) if x.get(k) not in (None, "") else float("nan")
with open(os.path.join(HERE, "swi2_targets.csv"), "w", newline="") as h:
    w = csv.writer(h); w.writerow(["sample", "name", "ra", "dec", "pa", "ba", "d26_arcmin", "ebv", "z", "pixscale"])
    for s, n, x in out: d = f(x, "d26"); w.writerow([s, n, x["ra"], x["dec"], x["pa"], x["ba"], x["d26"], x["ebv"], x.get("z", ""), round(max(0.262, 2.0 * d * 60 / 256), 3)])
print({s: sum(o[0] == s for o in out) for s in ("fresh", "sparc")}, "galaxies with a place in the atlas; angular size (arcmin)", sorted(round(f(o[2], "d26"), 1) for o in out)[::25])
