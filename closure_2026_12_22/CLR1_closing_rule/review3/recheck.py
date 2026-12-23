"""Number check of addendum 2 (draft). Own sums from the stored numbers only; nothing of addendum2_*.py is imported.
  python3 -W ignore -B recheck.py
Information only; adopts nothing."""
import json, math, os, re
H = os.path.dirname(os.path.abspath(__file__)); C = os.path.dirname(H); U = os.path.dirname(C); out = []
def P(s=""): print(s); out.append(s)
def tail(x, k):                       # chance of a chi-square above x with k numbers, closed forms
    if k % 2 == 0: t = s = 1.; e = math.exp(-x / 2); [None for _ in ()]; r = range(1, k // 2)
    else: t = math.sqrt(2 * x / math.pi); s = 0.; e = math.exp(-x / 2); r = None
    if k % 2 == 0:
        for i in r: t *= x / 2 / i; s += t
        return e * s
    a = math.erfc(math.sqrt(x / 2))
    for i in range((k - 1) // 2): s += t; t *= x / (2 * i + 3)
    return a + e * s
def plain(X, k):                      # two-sided normal equivalent, by halving
    p = tail(X * X, k); a, b = 0., 40.
    for _ in range(200): m = (a + b) / 2; a, b = (m, b) if math.erfc(m / math.sqrt(2)) > p else (a, m)
    return a
assert abs(plain(2.5, 1) - 2.5) < 1e-9 and abs(tail(11.07, 5) - .05) < 1e-4 and abs(tail(12.592, 6) - .05) < 1e-4
W = json.load(open(C + "/addendum2_window_all.json")); S1 = json.load(open(U + "/SCM1_soft_clock_in_the_milky_way/scm1.json")); S2 = json.load(open(U + "/SCM1_soft_clock_in_the_milky_way/scm1_outer.json"))
def grid(f, S, i, th=None):
    m = {tuple(float(x) for x in k.split("|")): v for k, v in S[f]["S"].items()}; r = []
    for b in W[f]:
        k = (b["mu"], b["th"])
        if b["bullet"] and k in m and (th is None or th == b["th"]): r.append((math.sqrt(b["rest"][0] ** 2 + b["bullet"][i] ** 2 + m[k] ** 2), k))
    return r
P("1. least of the sum over all settings: squares (plain errors) at per Mpc, theta")
for nm, S, i, k in (("every pass", S1, 1, 5), ("starts up to 300 kpc off", S1, 0, 5), ("gas where it is seen", S1, 2, 5), ("with the start speed", S1, 3, 6), ("Milky Way to 273 kpc, every pass", S2, 1, 5), ("Milky Way to 273 kpc, start speed", S2, 3, 6)):
    P("  %-34s " % nm + " / ".join("%.3f (%.3f) at %g, %g" % (x, plain(x, k), *q) for x, q in (min(grid(f, S, i)) for f in W)))
P("\n2. table of section 3 (every pass), and the same per theta")
for mu in (3.5, 5., 6.3, 7., 8., 10.):
    row = []
    for f in W: r = [b for b in W[f] if b["bullet"] and b["mu"] == mu]; m = min(b["rest"][0] for b in r); a = min(x for x in grid(f, S1, 1) if x[1][0] == mu)[0]; row.append("rest %.2f (%.2f), Bullet %.2f, MW %.2f, all %.2f (%.2f)" % (m, plain(m, 3), min(b["bullet"][1] for b in r), min(v for k, v in S1[f]["S"].items() if float(k.split("|")[0]) == mu), a, plain(a, 5)))
    P("  %4g: " % mu + " / ".join(row))
for th in (.95, .8, .5, .4, .25): P("  theta %g, least: " % th + " / ".join("%.2f" % min(grid(f, S1, 1, th))[0] for f in W))
P("  theta 0.1, no Milky Way: " + " / ".join("%.2f" % min(math.hypot(b["rest"][0], b["bullet"][1]) for b in W[f] if b["bullet"] and b["th"] == .1) for f in W))
P("\n3. with lone pairs (theta 0.5; the last column of addendum2_window.out, first number) and the Milky Way")
T = open(C + "/addendum2_window.out").read(); f = None; D = {}; Lc = {}; sect = ""
for l in T.split("\n"):
    m = re.match(r"(canonical|alt), (.*)", l)
    if m: f = m[1]; sect = m[2]
    m = re.match(r"  (the sky as it was|DESI's crowds|TNG300's speeds|Simba's speeds), +([\d.]+) per Mpc: .*\| ([\d.]+) \(", l)
    if m: D.setdefault((m[1], f), []).append((math.hypot(float(m[3]), S1[f]["S"]["%g|0.5" % float(m[2])]), float(m[2])))
    m = re.match(r"  theta ([\d.]+), +([\d.]+) per Mpc: ([\d.]+) \| ([\d.]+) ", l)
    if m: Lc[f, float(m[1]), float(m[2])] = float(m[3]), float(m[4])
for s in dict.fromkeys(k[0] for k in D): P("  %-18s " % s + " / ".join("%.2f at %g: plain with 5, 6, 7 numbers %.2f %.2f %.2f" % (*min(D[s, f]), *(plain(min(D[s, f])[0], k) for k in (5, 6, 7))) for f in W))
P("\n4. light alone | clusters alone at each setting that the sum likes")
for th in (.5, .4): P("  theta %g: " % th + "; ".join("%s %s" % (f, " ".join("%g: %.2f|%.2f" % (m, *Lc[f, th, m]) for m in (6.3, 7., 8., 10.))) for f in W))
P("  light alone, all thetas, 6.3 to 10: " + " / ".join("%.2f to %.2f" % (min(v), max(v)) for v in ([Lc[k][0] for k in Lc if k[0] == f and 6 < k[2] < 11] for f in W)))
P("  at the best place: " + " / ".join("light %.2f, clusters %.2f" % Lc[f, min(grid(f, S1, 1))[1][1], min(grid(f, S1, 1))[1][0]] for f in W))
P("\n5. start speeds of the passes that read WINDOW, soft clock")
J = json.load(open(U + "/CXC4_soft_clock_in_the_bullet/cxc4_start.json")); g = [z for z in J if z["kind"] == "soft" and z["word"] == "WINDOW"]; v = sorted(z["v0"] for z in g)
P("  %d passes; slowest %s; fastest %.0f; fall %.0f to %.0f" % (len(g), " ".join("%.0f" % x for x in v[:4]), v[-1], min(z["fall"] for z in g), max(z["fall"] for z in g))); P("  keys: " + " ".join(sorted(g[0])))
sp = [k for k in g[0] if k in ("v", "speed", "vnow", "out")]
if sp: E = 3139. ** 2 - 2651. ** 2; d = sorted(z["v0"] - math.sqrt(z[sp[0]] ** 2 + E) for z in g); P("  clock's start less that of crossing streams at the same speed after the crash (energy, from the control 3139 -> 2651): %.0f to %.0f km/s" % (d[0], d[-1]))
P("\n6. real clusters over the law (TCL3, ln 1.43 and 1.86; 1.32 and 1.73): " + " ".join("%.1f" % math.exp(x) for x in (1.43, 1.86, 1.32, 1.73)))
open(H + "/recheck.out", "w").write("\n".join(out) + "\n")
