"""FLS1 (FROZEN_CRITERIA.md): where does the floor of a small satellite end? A sum at rest for every body of the table with a measured spread.
SSP1's functions are read and not changed (its text up to its first printed line is run as a library); one thing is added, an end of the floor.
usage: python3 -B fls1.py [double|halve|host100]        sabotage runs write fls1_SAB_<name>.out
FLS1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, csv, math, json; sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); SAB = sys.argv[1] if len(sys.argv) > 1 else ""
SSP = os.path.join(ROOT, "closure_2026_12_31", "SSP1_satellites_with_their_measured_star_profiles", "ssp1.py")
S = {"__file__": SSP, "__name__": "ssp1_lib"}; av, sys.argv = sys.argv, ["ssp1.py"]; exec(compile(open(SSP).read().split('\nP("SSP1:')[0], "ssp1.py", "exec"), S); sys.argv = av
LS, fw, G, A0, num, layout, charge, Z0, med = (S[k] for k in ("LS", "fw", "G", "A0", "num", "layout", "charge", "Z0", "med")); o = fw.o
FOOT = dict(alt=A0, canonical=o.A0["canonical"]); LEFT = ("lmc", "smc", "sagittarius_1"); IN26 = {z["name"]: z for z in Z0}; RNG = np.random.default_rng(20270101)
LOG, OK = [], []
def P(s=""): print(s, flush=True); LOG.append(s)
def check(s, good): OK.append(bool(good)); P("  %s  %s" % ("PASS" if good else "FAIL", s))
def fin(x, k):
    try: return float(x[k])
    except (ValueError, KeyError, TypeError): return float("nan")


# ---------- the bodies
def table():
    """every body of the table that is real, a galaxy, with a measured spread (error under 0.35 of it), a radius and a brightness; three left out by name"""
    out = []
    for x in csv.DictReader(open(o.DATA)):
        n = x["key"]; sg, e, mv = fin(x, "vlos_sigma"), .5 * (fin(x, "vlos_sigma_em") + fin(x, "vlos_sigma_ep")), fin(x, "M_V")
        if n in LEFT or x["confirmed_real"] != "1" or x["confirmed_galaxy"] != "1" or not (sg > 0 and e / sg < .35) or not (fin(x, "rhalf_physical") > 0 and mv == mv): continue
        z = dict(IN26[n]) if n in IN26 else dict(name=n, Rh=fin(x, "rhalf_physical") / 1e3, sig=sg, esig=e, Ms=2 * 10 ** (.4 * (4.83 - mv)), MV=mv, classical=mv < -7.7)
        z.update(new=n not in IN26, dgc=fin(x, "distance_gc"), host=x["host"], row=x, long=z["Rh"]); out.append(z)
    return out
def vary(Z, radius="round", ml=1., fac=1.):
    """as SSP1's bodies(): round-equivalent radius where the table has one, stars 2 x ml solar masses per unit of light, spreads x fac"""
    out = []
    for z in Z:
        q = num(z["row"]["rhalf_sph_physical"]) / 1e3; out.append(dict(z, Rh=q if radius == "round" and q == q else z["long"], Ms=z["Ms"] * ml, sig=z["sig"] * fac, esig=z["esig"] * fac))
    return out
def shp(z):
    n = num(z["row"].get("n_sersic", "")); return max(.3, n) if n == n else med          # SSP1's median, over the measured ones of the 26
UNIT, PARTS = {}, {}
def lay(z):
    """SSP1's Sersic body depends on r/Rh alone, so it is built once for each index (SSP1's own sersic) and scaled: the same two functions as SSP1's layout()"""
    k = round(shp(z), 6)
    if k not in UNIT: UNIT[k] = S["sersic"](k, 1.)
    nu, m = UNIT[k]; Rh, Ms = z["Rh"], z["Ms"]; return (lambda q: nu(q / Rh)), (lambda q: Ms * m(q / Rh))
def r_point(z, a0):
    """threshold radius of a point with all the stars' mass: where its pull falls to the edge of the law, 13.26 sqrt(G M / a0); the cold mass inside is 13.07 M"""
    e1 = LS.D0 / (1 - LS.D0); return math.sqrt(G * z["Ms"] / (a0 * (e1 - (LS.D0 + LS.EPS * e1))))


# ---------- one body at rest
def parts(z, a0):
    """grid, stars' density and mass, cold mass on a floor without end, threshold radius (LSS1's letter: the outermost place where the stars' pull reaches the edge)"""
    key = (z["name"], z["Rh"], z["Ms"], a0)
    if key in PARTS: return PARTS[key]
    Rh = z["Rh"]; r = np.geomspace(1e-5 * Rh, 3e4 * Rh, 30000); nu, mst = lay(z); mcF = charge(z, mst, r, "F", a0)
    g = G * mst(r) / (r * r * a0); e1 = LS.D0 / (1 - LS.D0); ok = g >= e1 - (LS.D0 + LS.EPS * e1); rth = float(r[np.flatnonzero(ok)[-1]]) if ok.any() else 0.
    PARTS[key] = dict(r=r, nu=nu, mst=mst, mcF=mcF, rth=rth, rpt=r_point(z, a0), mcH=charge(z, mst, r, "H", a0)); return PARTS[key]
def spread_mc(z, p, mc): return LS.spread(p["nu"], lambda q: G * (p["mst"](q) + np.interp(q, p["r"], mc)) / (q * q), z["Rh"])
def cut(p, re): return np.zeros_like(p["r"]) if re <= 0 else np.where(p["r"] <= re, p["mcF"], np.interp(re, p["r"], p["mcF"]))
def spread_end(z, p, re): return spread_mc(z, p, cut(p, re))
def tide_end(r, gbody, k):
    """the first radius at which the body's pull over its radius has fallen to k = 3 x the host's pull over the distance"""
    i = np.flatnonzero(gbody / r <= k); return float(r[i[0]]) if len(i) else float(r[-1])
def find_end(z, p, sig, sA, sB):
    """the end at which the predicted spread is sig; None with a word if sig is outside what the letter and the floor without end give"""
    if sig < sA: return None, "below the letter"
    if sig > sB: return None, "above the floor"
    lo, hi = math.log(max(p["rth"], p["r"][0])), math.log(p["r"][-1])
    for _ in range(46):
        m = .5 * (lo + hi); lo, hi = (m, hi) if spread_end(z, p, math.exp(m)) < sig else (lo, m)
    return math.exp(.5 * (lo + hi)), ""


# ---------- the host and the nearest pass
HOSTS, PASS = {}, {}
def host(foot, Mb=6.6e10):
    if (foot, Mb) not in HOSTS: HOSTS[foot, Mb] = o.Host(foot, Mb)
    return HOSTS[foot, Mb]
def nearest(z, foot, Mb=6.6e10):
    """least distance on SDR1's backward path of ten billion years in this host; today's distance if the table has no proper motion"""
    k = (z["name"], foot, Mb)
    if k not in PASS:
        x = z["row"]; v = [fin(x, c) for c in ("ra", "dec", "distance", "pmra", "pmdec", "vlos_systemic")]
        if all(q == q for q in v): Pth = o.follow(*o.sixd(*v), host(foot, Mb)); PASS[k] = (float(np.linalg.norm(Pth[:, 1:4], axis=1).min()), True)
        else: PASS[k] = (z["dgc"], False)
    return PASS[k]


# ---------- the five rules, the grade, the vote
RULES = ("A the letter", "B no end", "C birth", "D tide today", "E tide at the nearest pass")
def predict(Z, foot, tide=3., Mb=6.6e10, heavy=1.):
    a0 = FOOT[foot]; h = host(foot, Mb); out = []
    for z in Z:
        p = parts(z, a0); gb = G * (p["mst"](p["r"]) + p["mcF"]) / p["r"] ** 2; dp, has = nearest(z, foot, Mb); e = {}
        for key, d in (("D", z["dgc"]), ("E", dp)): e[key] = tide_end(p["r"], gb, tide * heavy * float(np.interp(d, h.r, h.g)) / d)
        s = dict(A=spread_end(z, p, p["rth"]), B=spread_mc(z, p, p["mcF"]), C=spread_mc(z, p, p["mcH"]), D=spread_end(z, p, e["D"]), E=spread_end(z, p, e["E"]))
        out.append(dict(z=z, p=p, s=s, endD=e["D"], endE=e["E"], pass_=dp, has_pm=has))
    return out
def nmax(N): return int(math.ceil(3 * N / 26 - 1e-9))
def carry(Z, Sp, low=False):
    g, n, off, lg = fw.grade(Z, Sp, low); return g, n, len(Z), abs(g) <= .10 and n <= nmax(len(Z))
GROUPS = (("all", lambda z: True), ("the 26", lambda z: not z["new"]), ("the new ones", lambda z: z["new"]))
def vote(R, low=False, keep=lambda z: True):
    """for each rule and group: G, number off, size, carries; the word"""
    T = {}; R = [q for q in R if keep(q["z"])]
    for rule in RULES:
        k = rule[0]; T[k] = {}
        for gname, sel in GROUPS:
            Q = [q for q in R if sel(q["z"])]; T[k][gname] = carry([q["z"] for q in Q], [q["s"][k] for q in Q], low) if Q else (float("nan"), 0, 0, False)
    won = [k for k in T if all(T[k][g][3] for g, _ in GROUPS)]
    return T, ("ONE RULE CARRIES THEM (%s)" % ", ".join(won) if won else "NO RULE HERE CARRIES THEM")
def show(T):
    for rule in RULES:
        k = rule[0]; P("  %-27s %s" % (rule, "   ".join("%s: G %+.3f (%.2f), %d of %d off%s" % (g, T[k][g][0], 10 ** T[k][g][0], T[k][g][1], T[k][g][2], " CARRIES" if T[k][g][3] else "") for g, _ in GROUPS)))


# ---------- what is read off
def spearman(a, b):
    ra, rb = np.argsort(np.argsort(a)).astype(float), np.argsort(np.argsort(b)).astype(float); return float(np.corrcoef(ra, rb)[0, 1])
def chance(a, b, n=10000):
    s = abs(spearman(a, b)); b = np.array(b); return float(np.mean([abs(spearman(a, RNG.permutation(b))) >= s for _ in range(n)]))
def read_off(R, foot, table_out=True):
    a0 = FOOT[foot]; rows = []; P("\nread off, %s" % foot)
    for q in sorted(R, key=lambda q: q["z"]["Rh"]):
        z, p, s = q["z"], q["p"], q["s"]; E = [find_end(z, p, x, s["A"], s["B"]) for x in (z["sig"], z["sig"] - z["esig"], z["sig"] + z["esig"])]; re, w = E[0]
        xs = float(np.interp(re, p["r"], p["mcF"])) / z["Ms"] if re else float("nan"); r43 = 4 / 3 * z["Rh"]; gs = G * float(p["mst"](np.array([r43]))[0]) / r43 ** 2; gc = 3 * z["sig"] ** 2 / r43 - gs
        rng = "%s to %s" % tuple(("%.3g" % x[0]) if x[0] else x[1] for x in E[1:])
        rows.append(dict(name=z["name"], new=z["new"], host=z["host"], dgc=z["dgc"], nearest=q["pass_"], has_pm=q["has_pm"], Rh=z["Rh"], rth=p["rth"], Ms=z["Ms"], sig=z["sig"], esig=z["esig"], pred=s, endD=q["endD"], endE=q["endE"],
                         end=re, end_word=w, end_range=rng, rpt=p["rpt"], end_in_rth=(re / p["rpt"] if re else None), cold_over_stars=xs, cold_pull_over_a0=gc / a0, ratio_B=z["sig"] / s["B"]))
        if table_out: P("  %-18s %s %4.0f kpc, pass %4.0f%s  radius %5.0f pc, threshold %5.0f pc (a point: %5.0f)  stars %.1e  measured %5.1f +- %-4.1f  A %5.2f  B %5.2f  C %5.2f  D %5.2f  E %5.2f  end: %s" % (
            z["name"], "new" if z["new"] else "   ", z["dgc"], q["pass_"], " " if q["has_pm"] else "*", 1e3 * z["Rh"], 1e3 * p["rth"], 1e3 * p["rpt"], z["Ms"], z["sig"], z["esig"], s["A"], s["B"], s["C"], s["D"], s["E"],
            ("%.3g kpc = %.1f threshold radii of a point, cold %.0f x stars (one error: %s)" % (re, re / p["rpt"], xs, rng)) if re else "%s (one error: %s)" % (w, rng)))
    if table_out: P("     * no proper motion in the table: today's distance stands for the pass.   threshold 0 pc: the stars' own pull reaches the edge of the law nowhere, so by the letter the body has no cold charge")
    n = len(rows); nb = sum(r["end_word"] == "below the letter" for r in rows); na = sum(r["end_word"] == "above the floor" for r in rows); mid = [r for r in rows if r["end"]]
    P("  1. the measured end: %d of %d lie between the letter and the floor without end, %d above the floor, %d below the letter" % (len(mid), n, na, nb))
    if mid:
        t = [r["end_in_rth"] for r in mid]; P("     those in between: end %.3g to %.3g kpc, middle %.3g; in threshold radii of a point %.1f to %.1f, middle %.1f; cold over stars %.0f to %.0f, middle %.0f" % (
            min(r["end"] for r in mid), max(r["end"] for r in mid), np.median([r["end"] for r in mid]), min(t), max(t), np.median(t), min(r["cold_over_stars"] for r in mid), max(r["cold_over_stars"] for r in mid), np.median([r["cold_over_stars"] for r in mid])))
    q = [math.log10(r["ratio_B"]) for r in rows]; P("  2. measured over the floor without end, against three things (rank correlation, chance of one as large by 10,000 shuffles):")
    for lab, key in (("distance today", "dgc"), ("nearest pass", "nearest"), ("half-light radius", "Rh")):
        v = [r[key] for r in rows]; P("     %-18s %+.2f  (chance %.4f)" % (lab, spearman(q, v), chance(q, v)))
    pos = [r for r in rows if r["cold_pull_over_a0"] > 0]; x = np.log10([4 / 3 * r["Rh"] for r in pos]); y = np.log10([r["cold_pull_over_a0"] for r in pos]); sl = np.polyfit(x, y, 1)[0]
    bs = [np.polyfit(x[i], y[i], 1)[0] for i in (RNG.integers(0, len(x), len(x)) for _ in range(2000))]; er = float(np.std(bs))
    P("  3. cold pull at 4/3 of the half-light radius against that radius, %d bodies (%d need no cold pull and are left out): slope %+.2f +- %.2f (a floor says 0: %.1f errors away); middle %.3f a0, the floor is %.4f" % (
        len(pos), len(rows) - len(pos), sl, er, abs(sl) / er, float(np.median([r["cold_pull_over_a0"] for r in pos])), LS.D0))
    return rows, dict(slope=float(sl), slope_err=er, between=len(mid), above=na, below=nb)


# ---------- the run
ALL = table(); Z = vary(ALL, fac={"double": 2., "halve": .5}.get(SAB, 1.))
P("FLS1: %d bodies of the table (%d of SDR1's 26, %d new), left out by name: %s%s" % (len(Z), sum(not z["new"] for z in Z), sum(z["new"] for z in Z), ", ".join(LEFT), "   SABOTAGE: " + SAB if SAB else ""))
P("  new: " + ", ".join(z["name"] for z in Z if z["new"]))
P("known answers")
Zs = S["bodies"](); Ks = [S["shape"](z) for z in Zs]; row = S["row"]
a = row("", Zs, Ks, "H", show=False); check("K1 SSP1's body H for the 26: G %+.4f, %d off (stored +0.078, 3)" % a[:2], abs(a[0] - .078) <= .002 and a[1] == 3)
b = row("", Zs, Ks, "L", show=False); check("K1 SSP1's body L: G %+.4f, %d off (stored +1.037, 18)" % b[:2], abs(b[0] - 1.037) <= .002 and b[1] == 18)
c = row("", Zs, Ks, "F", show=False); check("K1 SSP1's body F: G %+.4f, %d off (stored +0.078, 3)" % c[:2], abs(c[0] - .078) <= .002 and c[1] == 3)
d = row("", Zs, Ks, "H", o.A0["canonical"], show=False); check("K1 canonical body H: G %+.4f, %d off (stored +0.117, 4)" % d[:2], abs(d[0] - .117) <= .002 and d[1] == 4)
Z26 = vary([z for z in ALL if not z["new"]]); R26 = predict(Z26, "alt"); T26, _ = vote(R26)
check("K2 this program on the 26: no end G %+.4f (body F %+.4f), end at the threshold radius G %+.4f (body L %+.4f), birth G %+.4f (body H %+.4f)" % (T26["B"]["all"][0], c[0], T26["A"]["all"][0], b[0], T26["C"]["all"][0], a[0]),
      abs(T26["B"]["all"][0] - c[0]) <= .002 and abs(T26["A"]["all"][0] - b[0]) <= .002 and abs(T26["C"]["all"][0] - a[0]) <= .002 and T26["B"]["all"][1] == c[1] and T26["A"]["all"][1] == b[1])
far = [spread_end(q["z"], q["p"], float(q["p"]["r"][-1])) / q["s"]["B"] - 1 for q in R26]; check("K2 an end far outside is the floor without end: largest difference %.1e" % max(abs(x) for x in far), max(abs(x) for x in far) < 1e-6)
r_ = np.geomspace(1e-3, 1e3, 200001); m_, V_, d_ = 3e6, 180., 70.; rt = tide_end(r_, G * m_ / r_ ** 2, 3 * V_ ** 2 / d_ ** 2); ex = d_ * (m_ / (3 * V_ ** 2 * d_ / G)) ** (1 / 3)
check("K3 the tide of a point of 3e6 Msun at 70 kpc in a host of flat speed 180: %.4f kpc, by the formula %.4f" % (rt, ex), abs(rt / ex - 1) < .01)
k4 = []
for q in R26:
    p = q["p"]
    if q["z"]["name"] in ("draco_1", "sextans_1", "segue_1", "fornax_1"):
        re0 = max(3. * p["rpt"], 1.5 * p["rth"]); s0 = spread_end(q["z"], p, re0); got, w = find_end(q["z"], p, s0, q["s"]["A"], q["s"]["B"]); k4.append((q["z"]["name"], re0, got))
check("K4 a made-up end (3 threshold radii of a point) comes back: " + ", ".join("%s %.4g (%.4g)" % (n, g_ if g_ else float("nan"), r0) for n, r0, g_ in k4), len(k4) >= 3 and all(g_ and abs(g_ / r0 - 1) < .02 for n, r0, g_ in k4))
def save():
    open(os.path.join(HERE, "fls1.out" if not SAB else "fls1_SAB_%s.out" % SAB), "w").write("\n".join(LOG) + "\n")
if not all(OK): P("WORD: NOT EVALUABLE (a known answer fails)"); save(); sys.exit(1)

R = predict(Z, "alt"); T, W = vote(R)
if SAB in ("double", "halve"):
    g = [T["B"][k][0] for k, _ in GROUPS]; good = all(x > .10 for x in g) if SAB == "double" else all(x < -.10 for x in g)
    P("SABOTAGE %s: under B the three groups have G %s: %s" % (SAB, ", ".join("%+.3f" % x for x in g), "TURNS" if good else "DOES NOT TURN")); save(); sys.exit()
if SAB == "host100":
    Rh_ = predict(Z, "alt", heavy=100.); Th, _ = vote(Rh_); dg = Th["D"]["all"][0] - T["D"]["all"][0]
    P("SABOTAGE host100: under D, all bodies, G %+.3f with the Galaxy as it is, %+.3f with a Galaxy 100 times heavier: rises by %.3f (needs more than 0.10): %s" % (T["D"]["all"][0], Th["D"]["all"][0], dg, "TURNS" if dg > .10 else "DOES NOT TURN")); save(); sys.exit()

P("\nthe vote, alt: G = median log10(measured / predicted), a rule carries a group if |G| <= 0.10 and at most 3 in 26 are off (all %d: %d; the new %d: %d)" % (len(Z), nmax(len(Z)), sum(z["new"] for z in Z), nmax(sum(z["new"] for z in Z))))
show(T); P("  word: " + W)
P("\nrows that can add FRAGILE"); fr = []
for lab, f in (("stars 1 solar mass per unit of light", lambda: vote(predict(vary(ALL, ml=.5), "alt"))), ("stars 3 solar masses per unit of light", lambda: vote(predict(vary(ALL, ml=1.5), "alt"))),
               ("long-axis radius", lambda: vote(predict(vary(ALL, "long"), "alt"))), ("spreads lower by one error", lambda: vote(R, low=True)), ("2 in place of 3 in the tide", lambda: vote(predict(Z, "alt", tide=2.))),
               ("a Galaxy of 8e10 Msun", lambda: vote(predict(Z, "alt", Mb=8e10))), ("without the Large Cloud's bodies", lambda: vote(R, keep=lambda z: z["host"] != "lmc"))):
    t, w = f(); P("  %s: %s" % (lab, w)); show(t); fr += [lab] * (w.split(" (")[0] != W.split(" (")[0])
rows, summ = read_off(R, "alt")
P("\ncanonical, shown"); Rc = predict(Z, "canonical"); Tc, Wc = vote(Rc); show(Tc); P("  word on canonical: " + Wc); rows_c, summ_c = read_off(Rc, "canonical")
h = host("alt"); P("\nthe Milky Way of this sum (SDR1's host, 6.6e10 Msun): its own charge ends at %.0f kpc on alt, %.0f on canonical" % (h.edge, host("canonical").edge))
P("\nWORD: %s%s" % (W, ", FRAGILE (%s)" % "; ".join(fr) if fr else "")); P("checks: %d of %d pass" % (sum(OK), len(OK))); P("FLS1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
save(); json.dump(dict(word=W, fragile=fr, alt=dict(vote={k: {g: list(map(float, v[:3])) + [bool(v[3])] for g, v in T[k].items()} for k in T}, summary=summ, bodies=rows),
                       canonical=dict(word=Wc, vote={k: {g: list(map(float, v[:3])) + [bool(v[3])] for g, v in Tc[k].items()} for k in Tc}, summary=summ_c, bodies=rows_c)), open(os.path.join(HERE, "fls1.json"), "w"), indent=1, default=lambda x: float(x) if isinstance(x, (np.floating, np.integer)) else None)
