"""BLW3, post hoc: if sharp balls take the longer cut that the outer clusters ask for, what happens to the dwarfs (rows 35, 37)? python3 -B blw3_extra.py -> blw3_extra.out. Test and intervals as in blw3_bodies.py; systems alone."""
from blw3_lib import *
import csv
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, *[".."] * 3)); O = open(HERE + "/blw3_extra.out", "w")
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
LOW = {"canonical": {"MW ultra-faint": -.043, "MW classical": -.264, "bright M31": -.245}, "alt": {"MW ultra-faint": -.087, "MW classical": -.305, "bright M31": -.271}}; X1 = list(csv.DictReader(open(REPO + "/rebuild_2026_10_22/X1_hosted_recount/x1_per_system.csv"))); r12 = 4 / 3
for f, a0 in FOOT.items():
    LL = (24., 49.26, 103.23) if f == "canonical" else (24., 54.99, 113.73); B = {}
    for r in X1:
        if r["footing"] != f or r["cls"] not in LOW[f]: continue
        y, a = float(r["y_plummer"]), float(r["rh_pc"]); gl = float(law(y * r12 / (1 + r12 ** 2) ** 1.5)); B.setdefault(r["cls"], []).append([math.log10(gl / v) for v in plummer_window([r12], y, Lcuts=[l / a for l in LL])[0]])
    for c, v in B.items(): m = np.median(np.array(v), 0); P(f"{f:9s} {c:15s}: median fall of the forecast (log10) with sharp balls cut at {LL} pc: " + ", ".join(f"{x:+.3f} {'FAILS HIGH' if LOW[f][c] + x > 0 else 'NOT EXCLUDED'}" for x in m))
from scipy.special import k1
t = np.linspace(1e-6, 40, 40001); c_ = t * k1(t) / np.pi; h = np.concatenate([[0], np.cumsum(.5 * (c_[1:] + c_[:-1]) * np.diff(t))]); h *= .5 / h[-1]; ph = (np.arange(400) + .5) / 400 * np.pi
def psh(ro, mu): x = ro * np.cos(ph); p = np.maximum(.5 - np.sign(x) * np.interp(np.abs(x), t, h), 0); return (np.sqrt(p + mu) - np.sqrt(p)).mean()
P("sharp balls, far neighbour, deep regime: push at 4 and 8 R_d over the centre for a neighbour of 0.1, 1, 10, 100 times the disc's mass: " + "; ".join(f"{psh(4, m)/psh(0, m):.3f} {psh(8, m)/psh(0, m):.3f}" for m in (.1, 1, 10, 100)))
