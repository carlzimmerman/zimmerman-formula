"""Step 25 (final look, written after the word was seen): why do some halo relations fit as well as the law, or better? Each line changes one thing in the judge; the real lines stay as they are."""
import sys
WHAT = sys.argv[1:]
sys.argv = ["s25"]
import s21_final as F
from s21_final import *
P = Log("s25_why")
F.P = W.P = lambda *a: None
L = F.lines()
M = F.load("main")
W.MAIN = M
F.P = W.P = P
N = "BCDE"
# halo_line_check, table of sections 2 and 3: slope of B, of C (0 dex), level of B, of C
TAB = dict(UniverseMachine=(1.82, 2.05, .82, .76), Simba=(2.30, 2.01, .71, .76), Wang2021=(2.15, 2.31, .78, .73), ZuMandelbaum2016=(1.98, 1.96, .75, .72), Mandelbaum2006=(2.21, .91, .51, .64), RodriguezPuebla2015=(1.92, 1.43, .59, .62), More2011=(1.40, 1.58, .90, .83),
           Velander2014=(1.49, 1.33, .67, .64), Mandelbaum2016=(1.39, 1.43, .63, .62), Dutton2010=(1.29, 1.40, .75, .71), Bilicki2021=(1.13, 1.31, .80, .74), WojtakMamon2013=(1.10, 1.41, 1.11, 1.01), Zhang2022=(.88, .77, .52, .53))
for ft in FEET:
    y = np.concatenate([M["%s_%s_p" % (n, ft)] for n in N])
    S = F.big(M, ft, "main", N)
    say("rule", ft, N, verdict(y, S, L, ft, N), True)
    # (1) the simulation gives each sample its own line. What if all four shared one (the mean)?
    L1 = {(n, ft, v): np.mean([L[(j, ft, v)] for j in N], 0) for n in N for v in ("n0", "n1")}
    say("halos: one line for all four", ft, N, verdict(y, S, L1, ft, N))
    L1 = {(n, ft, v): np.array([L[(n, ft, v)][0], np.mean([L[(j, ft, v)][1] for j in N])]) for n in N for v in ("n0", "n1")}
    say("halos: own level, one slope", ft, N, verdict(y, S, L1, ft, N))
    # (2) without one of the four
    for n in N:
        k = N.replace(n, "")
        say("without " + n, ft, k, verdict(np.concatenate([M["%s_%s_p" % (j, ft)] for j in k]), F.big(M, ft, "main", k), L, ft, k))
    # (3) the check lane's own simulated lines in place of mine (0 dex; footing alt: my own change with footing), D and E as B, or moved as in my simulation
    for t, mv in (("table's lines, D E as B", 0), ("table's lines, D E moved", 1)):
        r = {}
        A, B = np.tile([1., 0.], 4), np.tile([0., 1.], 4)
        I2 = np.linalg.inv(S + .04*np.outer(B, B) + .16*np.outer(A, A))
        for k, q in TAB.items():
            c = []
            for v in ("n0", "n1"):
                o = []
                for n in N:
                    b = np.array([np.log(q[3]), q[1]]) if n == "C" else np.array([np.log(q[2]), q[0]])
                    j = "C" if n == "C" else "B"
                    b = b + L[(j, ft, "n0")] - L[(j, "canonical", "n0")]
                    if v == "n1":
                        b = b + [0, REL[k][1] - REL[k][0]]
                    if mv and n in "DE":
                        b = b + L[(n, ft, v)] - L[("B", ft, v)]
                    o.append(b)
                d = y - np.concatenate(o)
                c.append(d @ I2 @ d)
            r[k] = min(c)
        v = verdict(y, S, L, ft, N)
        ld = {k: x - v["cl"] for k, x in r.items()}
        k = min(ld, key=ld.get)
        P("%-28s BCDE %-9s: smallest lead %+.1f against %s; ahead by 9 of %d of 13; best halos p %.2g |" % (t, ft, ld[k], k, sum(x >= 9 for x in ld.values()), max(chi2.sf(x, 8) for x in r.values())), "; ".join("%s %+.1f" % z for z in ld.items()))
    # (4) small faults of my own: planted slopes came back low in E by 0.085 +- 0.03; noise of star masses tilts the law's line too (0.08 dex: -0.11 B, D, E, -0.13 C)
    y2 = y.copy()
    y2[7] += .085
    say("E's slope put up by 0.085", ft, N, verdict(y2, S, L, ft, N))
    y3 = y + np.tile([0, .12], 4)
    v = verdict(y3, S, L, ft, N)
    w = verdict(y, S, L, ft, N)
    ld = {k: w["r"][k] - v["cl"] for k in REL}
    k = min(ld, key=ld.get)
    P("%-28s BCDE %-9s: law chi2 %.1f (p %.2g), smallest lead %+.1f against %s" % ("law's line tilted by -0.12", ft, v["cl"], v["pl"], ld[k], k))
    # (5) the samples do not agree among themselves: errors stretched until one free line fits
    for f in (1.5, 2.):
        say("errors^2 times %.1f" % f, ft, N, verdict(y, S*f, L, ft, N))
    # (6) without the relation whose masses the check lane made by subtraction
    ld = {k: x for k, x in w["lead"].items() if k != "Zhang2022"}
    k = min(ld, key=ld.get)
    P("%-28s BCDE %-9s: smallest lead %+.1f against %s" % ("without Zhang2022", ft, ld[k], k))
