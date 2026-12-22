"""SCL1, a look and not a test: Skydex's starless candidates beside the law. A settled disc on the law has a line width of at most 2 V (seen edge-on). Usage: python3 -I scl1_look.py"""
import math, os
G, MS = 6.674e-11, 1.98892e30; rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "skydex_clouds.tsv")) if not l.startswith("#")]
for ft, a0 in (("canonical", 9.3603e-11), ("alt", 1.1312e-10)):
    q = sorted((float(w) / (2 * (G * 1.33 * 10 ** float(m) * MS * a0) ** .25 / 1e3), n) for n, w, m in rows); r = [x for x, _ in q]; n = len(r); low = sum(x < .55 for x in r); exp = n * (1 - math.sqrt(1 - .55 ** 2))
    print(f"{ft}: {n} candidates, width / widest the law allows: median {r[n // 2]:.2f} (random tilts of settled discs: 0.87); below 0.55: {low} (random tilts: {exp:.1f}); above 1: {sum(x > 1 for x in r)}, above 1.1: {sum(x > 1.1 for x in r)} (settled single discs: 0)")
    print("   " + ", ".join(f"{b.split(' ')[1][:12]} {a:.2f}" for a, b in q))
