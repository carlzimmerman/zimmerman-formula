"""OWH6: do two textbook merger leftovers lie above the law as two halos ask? Page: FROZEN_CRITERIA.md (b639f411af).
python3 -B owh6.py -> owh6.out"""
import math, os, re
HERE = os.path.dirname(os.path.abspath(__file__)); EXT = "/".join(HERE.split("/")[:-3]) + "/_external_data/alabi2017/src/halov3.tex"
G, MS, KPC = 6.674e-11, 1.989e30, 3.0857e19; A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; D0 = .0741; X0 = (1 - D0) / D0
VOTE = ("1316", "5128"); GROUP = ("4486", "4472", "1399", "4374", "4649", "5846", "1407", "4636", "4365"); OUT = []
def P(*a): s = " ".join(str(x) for x in a); print(s); OUT.append(s)
def law(y): return y + (-y + math.sqrt(y * y + 4 * y)) / 2
def two(y, f=.3, X=X0):                                                    # two halos in one place; the lesser brought the share f
    a = ((1 - y) + math.sqrt((1 - y) ** 2 + 8 * y)) / 4
    return y + 2 * a if X * f * y >= a else law(y + X * f * y)
def num(s): return re.sub(r"[^0-9.\-]", "", s)
tex = open(EXT).read(); T = tex.split("\\begin{table*}"); size, rows, cur = {}, {}, None
for l in T[1].split("\n"):
    c = [x.strip() for x in l.split("&")]
    if len(c) >= 14 and re.match(r"^\$?\s*\d{3,4}", c[0]): size[re.search(r"\d{3,4}", c[0]).group()] = (float(num(c[9].split("^")[0])), float(num(c[10])))
for l in (T[2] + T[3]).split("\n"):
    c = [x.strip() for x in l.split("&")]
    if len(c) < 6 or "pm" not in c[4]: continue
    m = re.search(r"\d{3,4}", c[0]); cur = m.group() if m else cur
    v = [float(num(x)) for x in c[4].split("\\pm")]; w = [float(num(x)) for x in c[5].split("\\pm")]
    rows[cur, float(num(c[1]))] = (v[0] * 1e11, v[1] * 1e11, w[0])
def one(n, a0, beta=0., heavy=1., X=X0, plant=None):
    Mt, dM, fd = rows[n, beta]; Re = size[n][0]; Ms = max(1 - rows[n, 0.][2], .05) * rows[n, 0.][0] * heavy
    y = G * Ms * MS / (5 * Re * KPC) ** 2 / a0; L, T2 = law(y) / y * Ms, two(y, X=X) / y * Ms
    if plant: Mt = {"law": L, "two": T2}[plant]
    return y, math.log10(Mt / L), math.log10(T2 / L), math.sqrt((dM / rows[n, beta][0] / math.log(10)) ** 2 + .02), Ms, Mt, Re
def word(names, a0, s1=None, **k):
    q = [one(n, a0, **k) for n in names]; e = sum(r[1] for r in q) / len(q); p = sum(r[2] for r in q) / len(q)
    s = math.sqrt(sum((s1 or r[3]) ** 2 for r in q)) / len(q)
    w = "NOT TWO HALOS" if e < p - 2 * s else "TOO FAR ABOVE" if e > p + 2 * s else "ABOVE, AS TWO HALOS ASK" if e >= 2 * s else "CANNOT TELL"
    return w, e, p, s
P("OWH6. e = log10(M seen / M law) at 5 half-light radii; p = what two halos in one place ask. Alabi et al. 2017, even orbits. X = %.2f" % X0)
for f, a0 in A0.items():
    a = word(VOTE, a0, plant="law"); b = word(VOTE, a0, plant="two"); c = word(VOTE, a0, s1=.03, plant="law")
    P("\n%s: known answers: planted law e %.1e, planted two e-p %.1e: %s; sabotage reads %s: %s" % (f, a[1], b[1] - b[2], "PASS" if abs(a[1]) < 1e-6 and abs(b[1] - b[2]) < 1e-6 else "FAIL", c[0], "PASS" if c[0] == "NOT TWO HALOS" else "FAIL"))
    for n in VOTE:
        y, e, p, s, Ms, Mt, Re = one(n, a0); P("  NGC %s  5 Re = %.1f kpc  stars %.2e  seen %.2e  y %.2f  e %+.3f +- %.3f  p %+.3f" % (n, 5 * Re, Ms, Mt, y, e, s, p))
    base = word(VOTE, a0); P("  VOTE %s: %s: mean e %+.3f, p %+.3f, s %.3f" % (f, *base)); R = {}
    for t, k in (("beta +0.5", dict(beta=.5)), ("beta -0.5", dict(beta=-.5)), ("stars x 1.5", dict(heavy=1.5)), ("X = 5.41", dict(X=5.41))): R[t] = word(VOTE, a0, **k)
    for n in VOTE: R["NGC %s alone" % n] = word((n,), a0)
    for t, r in R.items(): P("    row %-15s %-24s e %+.3f p %+.3f s %.3f" % (t, *r))
    d = [t for t, r in R.items() if r[0] != base[0]]; P("  WORD %s: %s%s" % (f, base[0], ", FRAGILE (%s)" % "; ".join(d) if d else ", no row changes it"))
    P("  beside 1, all others (e / p):"); allq = [(n, one(n, a0)) for n in sorted({k[0] for k in rows}, key=int) if n not in VOTE and n in size and (n, 0.) in rows]
    for t, g in (("centres of groups", True), ("others", False)):
        q = [(n, r) for n, r in allq if (n in GROUP) == g]; es = sorted(r[1] for _, r in q); m = len(es)
        P("   %s: %d; middle e %+.3f, mean e %+.3f, mean p %+.3f; nearer the law than p: %d" % (t, m, es[m // 2], sum(es) / m, sum(r[2] for _, r in q) / m, sum(r[1] < r[2] / 2 for _, r in q)))
        P("     " + "; ".join("%s y%.2f %+.2f/%+.2f" % (n, r[0], r[1], r[2]) for n, r in q))
    P("  beside 3, share a disc may have swallowed for 0.057 dex: " + ", ".join("y %.1f: %.3f" % (y, next(k / 1e4 for k in range(1, 9999) if math.log10(two(y, k / 1e4) / law(y)) > .057)) for y in (.1, .2, .5, 1.)))
open(os.path.join(HERE, "owh6.out"), "w").write("\n".join(OUT) + "\n")
