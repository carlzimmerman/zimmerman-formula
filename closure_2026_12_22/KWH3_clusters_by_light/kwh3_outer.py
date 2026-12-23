"""KWH3 amendment A1, after the fact, no vote: are clusters weighed by light bending kinder to the soft clock only because their table stops at 600 kpc?
  python3 -W ignore -B kwh3_outer.py      -> kwh3_outer.out, kwh3_outer.json      (needs kwh3_run.json, kwh3_sum.json)
Count 1: the 12 gas-weighed clusters with 600 kpc in place of R500 (KWH1's own program and offsets). Count 2: the 16 lensing clusters with three more radii from the same survey, R2500, R1000 and R500 (Umetsu and others 2016, tables 1 and 3 on disk); ordinary mass there: the share of the last radius of the table. Then the sum, ways (ii) and (iii), with count 2.
Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."""
import re, sys, json, math, os
import numpy as np
from multiprocessing import Pool
import kwh3 as K
import kwh1_clusters as K1P
SRC = os.path.dirname(K.UP) + "/_external_data/hl3/umetsu16/src"; FT, MUS, THS = K.FT, (5., 6.3, 7., 8., 10.), (.5, .8)

def key(n):
    n = n.replace("~", " "); m = re.search(r"(?:Abell|A)\s*(\d+)", n) or re.search(r"(\d{4})", n); return m.group(1) if m else None

def survey():
    """redshift and M2500c, M1000c, M500c with errors (1e14 suns) by the number in the name"""
    z = {}
    for l in open(SRC + "/table1.tex", errors="replace"):
        c = l.split("&")
        if l.lstrip().startswith("~~") and len(c) > 2: z[key(c[0])] = float(c[1].replace("$", ""))
    o = {}
    for l in open(SRC + "/table3.tex", errors="replace"):
        c = l.split("&")
        if l.lstrip().startswith("~~") and len(c) > 3: o[key(c[0])] = (z[key(c[0])], [tuple(float(v) for v in re.findall(r"\d+\.?\d*", x)[:2]) for x in c[1:4]])
    return o

def longer(t, s, low=1., fix=None):
    """the table with R2500, R1000, R500 added where they lie at least 5 per cent beyond its last radius"""
    r, lb, lt, eb, et = [list(x) for x in t]; z, M = s; rho = 3 * (70. ** 2 * (.3 * (1 + z) ** 3 + .7)) / (8 * math.pi * K.G) / 1e6       # suns per kpc^3: H in km/s per Mpc, G in kpc (km/s)^2 per sun
    share, last = (lb[-1] - lt[-1] if fix is None else math.log10(fix)), r[-1]
    for D, (m, e) in zip((2500., 1000., 500.), M):
        m = m * 1e14 * low; R = (3 * m / (4 * math.pi * D * rho)) ** (1 / 3)
        if R < 1.05 * last or R <= r[-1]: continue
        g = math.log10(K.G * m / R ** 2 / K.UNIT); r.append(R); lt.append(g); lb.append(g + share); et.append(e * 1e14 * low / m / math.log(10)); eb.append(.05)
    return np.array([r, lb, lt, eb, et])

def gas_one(a):
    f, th, mu, i, n = a; c = dict(CC[n], R500=600.); A = K1P.A_of(c, K.A0[f], mu, th)[0]; return A[0], K1P.null(c, K.A0[f], mu, th, i)

def light_one(a):
    """one lensing cluster with the longer table; the table is set here because each worker process starts with the short one"""
    (low, fix, *tie), n = a[0], a[1]; K.T[n] = longer(BASE[n], SV[key(n)], low, fix)
    if not tie: return K.one(a[1:])
    k0 = len(BASE[n][0]); rng0 = np.random.default_rng

    class Tied:      # the blind program's extra row: the three added masses come from one fitted halo, so they share one draw
        def __init__(s, seed): s.g = rng0(seed)
        def standard_normal(s, m): z = s.g.standard_normal(m); z[k0:] = z[k0] if m > k0 else 0.; return z
    np.random.default_rng = Tied
    try: return K.one(a[1:])
    finally: np.random.default_rng = rng0

CC = K1P.load(); SV = survey(); GOOD = K.GOOD; BASE = dict(K.T)
def setT(low=1.):
    for n in GOOD: K.T[n] = longer(BASE[n], SV[key(n)], low)

if __name__ == "__main__":
    P = K.P; P("KWH3 amendment A1, after the fact, no vote"); OUT = {}; setT()
    P("last radius of the longer tables, kpc: " + "; ".join("%s %.0f (%d radii)" % (n, K.T[n][0, -1], len(K.T[n][0])) for n in GOOD))
    with Pool(4) as pool:
        for f in FT:
            for th in THS:
                for mu in MUS:
                    r = pool.map(gas_one, [(f, th, mu, i, n) for i, n in enumerate(K1P.NAMES)]); A = np.array([x[0] for x in r]); off, sd, ok = (np.array([x[1][k] for x in r]) for k in (0, 1, 2)); g = ok if ok.any() else np.ones(12, bool); s = K1P.count(A, np.where(ok, off, off[g].mean()), np.where(ok, sd, sd[g].mean())); OUT["gas600|%s|%g|%g" % (f, th, mu)] = dict(C=s[0], net=s[1], raw=float(A.mean()), ok=int(ok.sum()))
    for low, fix, tag, *tie in ((1., None, "1"), (.8, None, "0.8"), (1., .15, "share"), (1., None, "tied", True)):
        setT(low)
        with Pool(4) as pool:
            for f in FT:
                for th in THS:
                    for mu in MUS: rs = pool.map(light_one, [((low, fix, *tie), n, f, th, mu, 1., 1., False) for n in GOOD]); s, s3 = K.score(rs), K.score(rs, .3); OUT["light|%s|%s|%g|%g" % (tag, f, th, mu)] = dict(C=s[0], net=s[1], err=s[2], C3=s3[0], raw=float(np.mean([r["A"] for r in rs])), off=float(np.mean([r["off"] for r in rs])), ok=sum(r["ok"] for r in rs), rows=rs)
    run = json.load(open(K.H + "/kwh3_run.json")); import kwh3_sum as SM
    for f in FT:
        P("\n%s: C (mean A less offset; mean A). gas to R500 | gas to 600 kpc | light to 600 kpc | light to R500" % f)
        for th in THS:
            for mu in MUS:
                g = SM.gas(f, th, mu); n = g[2] if g[2] is not None else g[0] * SM.E7[f]; a, b, c = OUT["gas600|%s|%g|%g" % (f, th, mu)], run["main|%s|%g|%g" % (f, th, mu)], OUT["light|1|%s|%g|%g" % (f, th, mu)]
                P("    %4g %4g: %.2f (%.2f; %s) | %.2f (%.2f; %.2f) | %.2f (%.2f; %.2f) | %.2f (%.2f; %.2f), usable planted %d; gas less light, both to R500: %+.2f" % (th, mu, g[0], n, "%.2f" % g[3] if g[3] is not None else "-", a["C"], a["net"], a["raw"], b["C"], b["net"], np.mean([q["A"] for q in b["rows"]]), c["C"], c["net"], c["raw"], c["ok"], n - c["net"]))
        W = {(q["th"], q["mu"]): q for q in SM.W[f]}; zero = lambda *a: 0.; m = re.search(r"%s, extra company free in each mass bin, light by without rings beyond 400 kpc: S (.*?);" % f, open(K.UP + "/KWH2_light_on_a_second_sky/kwh2_nolight.out").read()).group(1); co = {float(a): float(b) for a, b in re.findall(r"([\d.]+): ([\d.]+)", m)}; hidden = lambda f_, th, mu: co[mu] if th == .5 else 99.      # KWH2's soft spot: unseen company of any size round lone galaxies, each mass bin its own (theta 0.5 only)
        for name, tag, use, gc, kw in (("light to R500", "1", "C", 0, {}), ("common error 0.3 in both", "1", "C3", 1, {}), ("masses at the new radii 20 per cent lower", "0.8", "C", 0, {}), ("ordinary mass 15 per cent of all at the new radii", "share", "C", 0, {}), ("the masses at the new radii share one error", "tied", "C", 0, {}), ("KiDS's light of galaxies alone", "1", "C", 0, dict(light=SM.kids)), ("no light of galaxies at all", "1", "C", 0, dict(light=zero)), ("unseen company of any size round lone galaxies", "1", "C", 0, dict(light=hidden)), ("starts of the Bullet up to 300 kpc", "1", "C", 0, dict(bu=0)), ("with the Bullet's start speed", "1", "C", 0, dict(bu=3))):
            for th in THS:
                for mu in MUS: SM.R["outer|%s|%g|%g" % (f, th, mu)] = dict(C=OUT["light|%s|%s|%g|%g" % (tag, f, th, mu)][use])
            for w, k in (("ii", 5), ("iii", 6)):
                k2 = k - (name.startswith("no light")) + (name.startswith("with the Bullet")); r = SM.least(f, w, k2, row="outer", gasC=gc, **kw); OUT["sum|%s|%s|%s" % (f, name, w)] = r; P("  sum (%s), %s: %.2f plain errors, %d tests (%.2f in squares; with stiffness and switch paid for %.2f) at theta %g, %g per Mpc: clusters by gas %.2f, by light %.2f; %s" % (w, name, r["plain"], k2, r["x"], r["three"], r["th"], r["mu"], r["gas"], r["byl"], SM.word(r["plain"])))
    json.dump(OUT, open(K.H + "/kwh3_outer.json", "w"), indent=0, default=float); P(K.END); open(K.H + "/kwh3_outer.out", "w").write("\n".join(K.LG) + "\n")
