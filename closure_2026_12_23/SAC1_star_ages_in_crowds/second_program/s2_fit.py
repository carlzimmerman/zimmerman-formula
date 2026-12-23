"""SAC1 second program: the fit. `check`: only dealt-out crowding and planted errors. `read`: the reading."""
import json, sys
import numpy as np, pandas as pd
from s2_common import OUT, MARKS, unit
LIBS = ["main", "smooth", "bursty", "steps", "lowdust", "grown"]
S = json.load(open(f"{OUT}/slopes.json")); D = pd.read_pickle(f"{OUT}/discs.pkl")

class Fit:
    def __init__(s, d, foot, kind="m"):
        s.d = d; n = len(d); s.kind = kind
        fg = 10**d.lms/(10**d.lms+1.33*10**d.lmhi); s.S = d["S_"+foot].values if kind == "m" else np.ones(n)
        s.gam = ((.5-d["S_"+foot])*fg).values
        s.w = 1/d.err.values**2 if kind == "m" else np.ones(n)
        Mr = -.4*d.r0+2*np.log10(d.D); c = lambda v: (np.asarray(v)-np.mean(v))/np.std(v)
        lD, inc = c(np.log10(d.D)), c(d.inc)
        if kind == "m": a, b = c(d.lms), c(1-fg); Z = [a, a*a, b, b*b, lD, inc]
        else: a, b = c(Mr), c(d.gr); Z = [a, a*a, b, b*b, b**3, lD, inc]
        _, s.g = np.unique(d.like.values, return_inverse=True); s.gw = np.bincount(s.g, s.w)
        s.Z = np.stack([s.lev(z) for z in Z], 1); s.q, _ = np.linalg.qr(s.Z*np.sqrt(s.w)[:, None])
        X = unit(d.ra.values, d.dec.values)*d.D.values[:, None]; _, s.cube = np.unique(np.floor(X/40.).astype(int), axis=0, return_inverse=True)
        s.cube = s.cube.ravel(); s.order = np.argsort(s.g, kind="stable"); s.nc = len(np.unique(s.cube))
    def lev(s, v): return v-(np.bincount(s.g, s.w*v)/s.gw)[s.g]
    def out(s, v):                       # levels and own terms out
        r = np.sqrt(s.w)
        with np.errstate(all="ignore"): u = s.lev(v)*r; u = u-s.q@(s.q.T@u)
        return u/r
    def slope(s, t, y):
        # First try (s2_check_first_try.out) used S*y itself; C1 failed on its mean, because S times a group's mean y
        # is not taken out by the levels. y is now set against its own group's mean. Changed before the reading.
        x = s.out(s.S*s.lev(y)); r = s.out(t); X2 = (s.w*x*x).sum(); m = (s.w*x*r).sum()/X2
        sc = np.bincount(s.cube, s.w*x*(r-m*x)); return m, np.sqrt((sc**2).sum()*s.nc/(s.nc-1))/X2
    def deal(s, y, rng):
        o = np.lexsort((rng.random(len(y)), s.g)); r = np.empty(len(y)); r[o] = y[s.order]; return r
    def full(s, t, y, rng, n=300):
        m, e = s.slope(t, y); sh = np.array([s.slope(t, s.deal(y, rng))[0] for _ in range(n)]); return m, max(e, sh.std()), e, sh.std()

def parts(d, o):
    c = d.gr.values-o["gr0"]; col = np.polyval(o["cubic"][::-1], c)-.755*d.gr.values
    return col, sum(b*d["l_"+m].values for b, m in zip(o["slope"], o["use"]))

def target(f, d, o, div, colour=True):
    col, mk = parts(d, o); D_ = mk/(o["share"] if div else 1.)+(col if colour else 0)
    return f.gam*(D_-np.average(D_, weights=f.w))      # overall mass scale off

def check():
    rng = np.random.default_rng(5); y = D.y.values
    fa = Fit(D, "can", "A"); print("discs", len(D), "cubes", fa.nc, "groups", len(fa.gw))
    jobs = [("A Dn4000", fa, D.l_dn.values), ("H-delta", fa, D.l_hd.values)]
    for ft in ["can", "alt"]:
        f = Fit(D, ft)
        for dv in [0, 1]: jobs.append((f"m {ft} {'by share' if dv else 'whole'}", f, target(f, D, S["main"], dv)))
    ok1 = True
    for n, f, t in jobs:
        r = np.array([f.slope(t, f.deal(y, rng)) for _ in range(100)]); sh = r[:, 0].std(); z = r[:, 0]/np.maximum(r[:, 1], sh)
        good = (abs(z) > 3).sum() <= 3 and abs(z.mean()) < .3; ok1 &= good
        print(f"C1 {n:16s} beyond 3 errors {(abs(z)>3).sum()}/100  mean z {z.mean():+.2f}  spread z {z.std():.2f}  cube error {np.median(r[:,1]):.4f} shuffle {sh:.4f}  {'pass' if good else 'FAIL'}")
    print("C1", "PASS" if ok1 else "FAIL")
    for ft in ["can", "alt"]:
        f = Fit(D, ft); mt = f.slope(f.gam*(-.10*(y-y.mean())), y)[0]; print(f"C2 {ft}: planted -0.10 dex per y is m = {mt:.4f}")
        for lib in LIBS:
            o = S[lib]; M = D[["l_"+m for m in o["use"]]].values
            for how, get in [("pushed", lambda t: o["pushed"][t]["marks_per_dex"]), ("at one colour", lambda t: o["traits"][t]["marks_per_dex"])]:
                for t in ["met", "dust"]:
                    k = np.array(get(t)); v = []
                    for _ in range(20):
                        N = M[rng.permutation(len(D))]; a = f.slope(f.gam*((N+np.outer(-.10*(y-y.mean()), k))@np.array(o["slope"])), y)[0]; v.append(a/mt)
                    w = np.mean(v); print(f"   {lib:8s} {how:13s} {t:4s} found whole {w:+.2f} by share {w/o['share']:+.2f}  {'pass' if .6<=w<=1.3 and w/o['share']>=.6 else 'FAIL'}")

def words(m, e):
    return "STAR MASSES DO NOT MAKE IT" if m-2*e > -.04 else "STAR MASSES MAKE HALF OR MORE" if m+2*e < -.04 else "CANNOT TELL"

def read():
    rng = np.random.default_rng(6); y = D.y.values; f = Fit(D, "can", "A")
    a = f.full(D.l_dn.values, y, rng); h = f.full(D.l_hd.values, y, rng)
    print("A Dn4000 slope %.4f +- %.4f (cubes %.4f shuffles %.4f)" % a); print("H-delta slope %.3f +- %.3f (cubes %.3f shuffles %.3f)" % h)
    za, zh = a[0]/a[1], h[0]/h[1]
    w = "OLDER IN CROWDS" if za > 3 and zh < 2 else "YOUNGER IN CROWDS" if za < -3 and zh > -2 else "NO DIFFERENCE THAT MATTERS" if abs(a[0])+2*a[1] < .066 else "CANNOT TELL"
    print("FIRST WORD:", w)
    for c, n in [("l_rz", "r-z"), ("l_rw", "r-WISE")]: print("  side: %s left over on y %.4f +- %.4f" % ((n,)+f.full(D[c].values, y, rng)[:2]))
    lib = {}
    def row(name, d, o, ft, sysm=True, colour=True, loud=True):
        g = Fit(d, ft); res = []
        for dv in [0, 1]:
            m, e, ec, es = g.full(target(g, d, o, dv, colour), d.y.values, rng, 200); tot = np.hypot(e, lib[ft][dv]); wd = words(m, tot); res.append(wd)
            print(f"  {name:22s} n {len(d):5d} {'by share' if dv else 'whole   '} m {m:+.4f} chance {e:.4f} (cubes {ec:.4f} shuffles {es:.4f}) library {lib[ft][dv]:.4f} total {tot:.4f}  {wd}")
        return res[0] if res[0] == res[1] else "CANNOT TELL"
    for ft in ["can", "alt"]:
        g = Fit(D, ft); print("FOOTING", ft); al = {}
        for k in LIBS:
            col, mk = parts(D, S[k]); mc = g.slope(g.gam*(col-np.average(col, weights=g.w)), y); mm = g.slope(g.gam*(mk-np.average(mk, weights=g.w)), y)
            al[k] = [mc[0]+mm[0], mc[0]+mm[0]/S[k]["share"]]; print(f"  library {k:8s} colour part {mc[0]:+.4f} +- {mc[1]:.4f}  marks part {mm[0]:+.4f} +- {mm[1]:.4f}  share {S[k]['share']:.2f}  m whole {al[k][0]:+.4f} by share {al[k][1]:+.4f}")
        lib[ft] = np.std(list(al.values()), axis=0, ddof=1)
        print("LANE WORD (numbers alone, checks apart):", row("main", D, S["main"], ft))
        print(" rows, not voting here:")
        for n, d, o, c in [("without WISE", D, S["main_noW1"], True), ("S/N 15", D[D.sn >= 15].reset_index(drop=True), S["main"], True), ("beyond 70 Mpc", D[D.D > 70].reset_index(drop=True), S["main"], True),
                        ("lone", D[D.lone].reset_index(drop=True), S["main"], True), ("tilt below 60", D[D.inc < 60].reset_index(drop=True), S["main"], True),
                        ("crowded tenth out", D[D.y < D.y.quantile(.9)].reset_index(drop=True), S["main"], True), ("colour part out", D, S["main"], False)]: print("   ->", row(n, d, o, ft, colour=c))

{"check": check, "read": read}[sys.argv[1]]()
