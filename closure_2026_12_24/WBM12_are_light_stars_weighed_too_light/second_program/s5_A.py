"""step 5: part A on the real numbers, with the rows of the rules"""
from s1_lib import *
import partA as A
np.seterr(all="ignore"); P = load_pairs(); C = Colours(P); D, _, _ = load_systems()


def orb(d, name, C=C):
    x = A.orbit_xy(d, C); f = lambda i: orbit_fit(*[q[i] for q in x])[1]; b, sc = orbit_fit(*x, full=True); e = np.std(boot(f, len(x[0]), 400)); print("  orbits %-34s n %3d  b %.2f +- %.2f  level %.3f  brightness %.3f  own scatter %.3f" % (name, len(x[0]), b[1], e, b[0], b[2], sc)); return b[1], e


def prs(T, name):
    o = {}
    for est in ("middle", "shape"): b = A.b_pairs(T, est); o[est] = b, np.std(boot(lambda i: A.b_pairs(T[i], est), len(T), 60)); 
    print("  pairs  %-34s n %5d  middle %.2f +- %.2f   shape %.2f +- %.2f" % (name, len(T), *o["middle"], *o["shape"])); return o["middle"]


def word(o, p):
    j = np.hypot(o[1], p[1]); a, d = o[0] / o[1], (p[0] - o[0]) / j; w = "NOT MASS ALONE" if d >= 2.5 else "REDNESS IS MASS" if a >= 2.5 and abs(d) <= 2 else "CANNOT TELL"; return "%s (orbit slope %.1f errors above 0; pairs minus orbits %.1f joint errors)" % (w, a, d)


base = A.pick(D); o0 = orb(base, "main"); p0 = prs(A.table(P, C), "main"); print("MAIN:", word(o0, p0))
ex5 = A.pick(D, 5, 5); T5 = A.table(P, C, lo=5); print("ROW both beyond 5:", word(orb(ex5, "beyond 5"), prs(T5, "beyond 5")))
e02 = lambda p: (np.abs(p["c1"] - C.line(p["MG1"])) < .2) & (np.abs(p["c2"] - C.line(p["MG2"])) < .2); d2 = A.pick(D, extra=lambda d: np.abs(d["c"] - C.together(d["MG1"], d["MG2"])) < .2); print("ROW excess below 0.2:", word(orb(d2, "excess below 0.2"), prs(A.table(P, C, extra=e02), "excess below 0.2")))
d3 = A.pick(D, extra=lambda d: (d["m1"] * d["sl1"] + d["m2"] * d["sl2"]) / (d["m1"] + d["m2"]) < .15); print("ROW stated error below 0.15:", word(orb(d3, "stated error below 0.15"), p0))
d4 = A.pick(D, 2, 4.5); print("ROW one star brighter (no vote):", word(orb(d4, "one star down to 2"), p0))
print("ROW RUWE below 1.05:", word(o0, prs(A.table(P, C, extra=lambda p: (p["ruwe1"] < 1.05) & (p["ruwe2"] < 1.05)), "RUWE below 1.05"))); print("ROW old lists:", word(o0, prs(A.table(P, C, lists=("U", "R", "cU", "cR")), "old lists"))); print("ROW new lists:", word(o0, prs(A.table(P, C, lists=("N", "cN")), "new lists")))
print("mine, no vote:"); orb(A.pick(D, extra=lambda d: d["how"] == "ORBITAL_SB2"), "ORBITAL_SB2 only"); prs(A.table(P, C, extra=lambda p: p["sep"] / p["d"] > 5), "farther than 5 arcsec apart")
for l in LISTS: prs(A.table(P, C, lists=(l,)), "list " + l)
