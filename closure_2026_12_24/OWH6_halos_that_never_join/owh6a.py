"""OWH6 addendum A: discs that swallowed a known share f. Page: ADDENDUM_A.md. python3 -B owh6a.py -> owh6a.out"""
import math, os
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = "/".join(HERE.split("/")[:-2]); OUT = []
G, MS, KPC = 6.674e-11, 1.989e30, 3.0857e19; A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; X0 = (1 - .0741) / .0741
def P(*a): s = " ".join(str(x) for x in a); print(s); OUT.append(s)
def law(y): return y + (-y + math.sqrt(y * y + 4 * y)) / 2
def two(y, f, X):
    a = ((1 - y) + math.sqrt((1 - y) ** 2 + 8 * y)) / 4
    return y + 2 * a if X * f * y >= a else law(y + X * f * y)
M31 = [(15.2, 215.97, 13.09), (16.08, 223.22, 13.07), (17.21, 213.32, 13.44), (18.31, 213.85, 15.37), (19.38, 199.73, 15.19), (15.25, 212.91, 36.6),
       (16.91, 212.36, 36.67), (18.68, 204.64, 38.1), (20.41, 220.27, 37.18), (22.26, 213.35, 37.17), (24.12, 219.28, 36.73), (26.26, 217.99, 35.88),
       (28.63, 222.84, 38.16), (31.23, 204.28, 37.89), (34.28, 210.33, 38.76), (39.56, 221.84, 36.68)]          # Zhang et al. 2024, Table 2
def curve(n, stars):                                                                   # r kpc, seen pull, ordinary pull (m/s^2), weight
    if n == "Andromeda": return [(r, v * v * 1e6 / (r * KPC), G * (1.03e11 * stars + .07e11) * MS / (r * KPC) ** 2, (v / dv) ** 2) for r, v, dv in M31]
    q = [list(map(float, l.split())) for l in open(REPO + "/real_research/data/sparc_data/%s_rotmod.dat" % n) if l[0] != "#" and l.strip()]
    q = [c for c in q if c[0] >= q[-1][0] / 2]
    return [(c[0], c[1] ** 2 * 1e6 / (c[0] * KPC), (c[3] * abs(c[3]) + stars * (.5 * c[4] ** 2 + .7 * c[5] ** 2)) * 1e6 / (c[0] * KPC), 1.) for c in q]
F = {"Andromeda": 1.5 / 10.3, "NGC7814": 6.41 / 45, "NGC0891": 2.69 / 53}
def one(n, a0, stars=1., X=X0, k=1., plant=None):
    W = E = Q = Y = 0
    for r, g, b, w in curve(n, stars):
        y = b / a0; L, T = law(y), two(y, F[n] * k, X); o = {None: g / a0, "law": L, "two": T}[plant]
        W += w; E += w * math.log10(o / L); Q += w * math.log10(T / L); Y += w * math.log10(y)
    return E / W, Q / W, 10 ** (Y / W)
def word(a0, names=tuple(F), **k):
    q = [one(n, a0, **k) for n in names]; m = len(q); e, p = sum(x[0] for x in q) / m, sum(x[1] for x in q) / m; s = math.hypot(.10, .06) / math.sqrt(m)
    return "NOT TWO HALOS" if e < p - 2 * s else "TOO FAR ABOVE" if e > p + 2 * s else "ABOVE, AS TWO HALOS ASK" if e >= 2 * s else "CANNOT TELL", e, p, s
P("OWH6 addendum A. e = log10(seen pull / law), p = asked by a second halo with the swallowed share f; outer half of the curve")
for f, a0 in A0.items():
    a, b = word(a0, plant="law"), word(a0, plant="two"); P("\n%s: known answers: %s" % (f, "PASS" if abs(a[1]) < 1e-6 and abs(b[1] - b[2]) < 1e-6 else "FAIL"))
    for n in F: P("  %-10s f %.3f  y %.2f  e %+.3f  p %+.3f" % ((n, F[n]) + (lambda x: (x[2], x[0], x[1]))(one(n, a0))))
    base = word(a0); P("  VOTE %s: %s: mean e %+.3f, p %+.3f, s %.3f (%.1f errors below)" % ((f,) + base + ((base[2] - base[1]) / base[3],)))
    R = {"f at its low end": word(a0, k=.57), "X = 5.41": word(a0, X=5.41), "stars x 0.8": word(a0, stars=.8), "stars x 1.25": word(a0, stars=1.25),
         "without Andromeda": word(a0, ("NGC7814", "NGC0891")), "Andromeda alone": word(a0, ("Andromeda",))}
    for t, r in R.items(): P("    row %-18s %-24s e %+.3f p %+.3f s %.3f" % ((t,) + r))
    d = [t for t, r in R.items() if r[0] != base[0]]; P("  WORD %s: %s%s" % (f, base[0], ", FRAGILE (%s)" % "; ".join(d) if d else ", no row changes it"))
open(os.path.join(HERE, "owh6a.out"), "w").write("\n".join(OUT) + "\n")
