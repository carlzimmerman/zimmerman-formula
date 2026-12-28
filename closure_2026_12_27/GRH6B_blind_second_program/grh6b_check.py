"""GRH6B known answers 1 to 5 of GRH6's page, section 5.  nice -n 10 python3 -W ignore -B grh6b_check.py N -> grh6b_check.out
F is worked out here a second time, in this file's own code. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import json, time, subprocess
from concurrent.futures import ProcessPoolExecutor
from grh6b_lib import *
HERE = os.path.dirname(os.path.abspath(__file__)); OLDR = ROOT + "/_external_data/gwp14/"; LG = []; bad = 0
def ok(c, s):
    global bad; bad += not c; s = ("PASS " if c else "FAIL ") + s; print(s, flush=True); LG.append(s)
def tell(c, s): s = "     for information (%s the line), " % ("inside" if c else "OUTSIDE") + s; print(s, flush=True); LG.append(s)
class Fpy:
    """the page's F on the program's nodes, in this file's own words"""
    def __init__(s, a0, D0, eps, b, HN):
        s.a0, s.D0, s.eps, s.b, s.HN = a0, D0, eps, b, HN; s.n = int(math.log(1e6 / .01) / HN) + 3; r = .01 * np.exp(HN * np.arange(s.n)); g, c = np.polynomial.legendre.leggauss(3); h = .5 * (r[1:] - r[:-1]); s.x = (.5 * (r[1:] + r[:-1]))[:, None] + h[:, None] * g; s.c = h[:, None] * c * s.x ** 2
    def nodes(s, R, m):
        z = np.clip(np.log(R / .01) / s.HN, 1, s.n - 2); j = (z + .5).astype(int); z = z - j; return sum(np.bincount(j + k, m * w, s.n) for k, w in ((-1, .5 * (.5 - z) ** 2), (0, .75 - z * z), (1, .5 * (.5 + z) ** 2)))
    def U(s, D):
        y0 = s.D0 / (1 - s.D0); B = 1 + s.eps - D; E = np.where(D <= s.D0, 0, np.minimum((D - s.D0) / s.eps, (-B + np.sqrt(B * B + 4 * s.eps * np.abs(D))) / (2 * s.eps))); low = (D - s.D0) ** 2 / (2 * s.eps)
        hi = D * E - s.eps * E * E / 2 - (E - np.log1p(E)) + (y0 - math.log1p(y0)) - s.D0 * y0; return np.where(E <= 0, 0, np.where(E <= y0, np.where(D > s.D0, low, 0), hi))
    def parts(s, R, m, st, cf):
        q = [np.cumsum(s.nodes(R[k], m[k]))[:-1, None] if k.any() else np.zeros((s.n - 1, 1)) for k in ((cf > .5) & (st < .5), (cf > .5) & (st == 1), (cf > .5) & (st == 2))]; D = lambda c: Q.G * c / (s.a0 * s.x ** 2); two = q[2][-1, 0] > 0
        u = s.U(D(q[0] + q[1])) + (s.U(D(q[0] + q[2])) - s.U(D(q[0])) if two else 0); S_ = lambda c: (lambda t: t * t * (3 - 2 * t))(np.clip(2 * D(c) / s.D0 - 1, 0, 1)); z = s.a0 ** 2 / Q.G; return z * float((s.c * u).sum()), -z * s.b * float((s.c * (S_(q[1]) + S_(q[2]))).sum())
def still(foot, M, R, m, L2, nodes=5., seed=7, **o):
    """a body at rest without expansion; ordinary matter M stands in it"""
    n = len(R); s = Q.Run(foot, M, R, m, lambda t: 1., lambda t: 1., y0=.08, v=np.zeros(n), streams=True, j=.35, tab=(0., 20. / Q.TU), cdt=.1 * fine(nodes)); b = Body(s, nodes, seed, **o); s.L2 = L2; b.go(0, 1e-9 / Q.TU); return s, b, Fpy(s.p.a0, s.D0, s.p.eps, num(X, "BW"), math.log(1 + nodes / 100))
def total(s, b, f):
    k = np.argsort(s.R, kind="stable"); r, m = s.R[k], s.m[k]; q = np.cumsum(m) - .5 * m; K = KE(b); U = -Q.G * float((m * (q / r + s.p.Mb / (r + s.p.ah))).sum()); u, w = f.parts(s.R, s.m, b.st, b.cf); return np.array([K, U, u, w, num(X, "HEAT")])
def books_(s, b, f, T_, step=.1):
    a = [total(s, b, f)]
    for t in np.arange(0, T_ - 1e-9, step): b.go(max(t, 1e-9) / Q.TU, (t + step) / Q.TU); a.append(total(s, b, f))
    a = np.array(a); H = a.sum(1); bind = np.abs(a[:, :4].sum(1)); bare = np.abs(a[:, :3].sum(1)); st = np.abs(H - H[0]).max(); return dict(stray=float(st / bind[-1]), least=float(st / min(bare[0], bare[-1])), heat=float(a[-1, 4] / bind[-1]), settled=float((b.st > .5).mean()), broken=float((b.cf < .5).mean()), paid=num(X, "MPAID") / bind[-1], **{c: num(X, c) for c in ("CHEAL", "CREF", "CPOOR", "CREST", "CN4", "COVER", "CLOTNO")})
def ball(foot, Mc=1e11, M=1e10, R0=150., L_=.02, T_=5., n=3000, **o):
    m = np.full(n, Mc / n); q = np.cumsum(m) - .5 * m; R = R0 * (q / Mc) ** (1 / 3); return books_(*still(foot, M, R, m, L_ * Q.G * (q + M) * R, **o), T_)
def halo(foot, M, n=4000, **o):
    Re = Q.edge(M, foot, .08); g = np.geomspace(.02, Re, 4000); qc = np.maximum.accumulate(Q.law_charge(M, foot, g)); m = np.full(n, qc[-1] / n); R = np.interp((np.arange(n) + .5) / n * qc[-1], qc, g); return (*still(foot, M, R, m, np.full(n, 1e-9), stborn=1., **o), Re)
def two(foot, x):
    s, b, f, Re = halo(foot, 1e11); k0 = KE(b); z = b.merge(1e-9, x, Re); o = books_(s, b, f, 5.); d = (b.st == 1).sum(), (b.st == 2).sum(); return dict(o, small=float(min(d) / sum(d)), kick=z["kick"], given=(KE(b) - k0))
def slope(foot):
    s, b, f, Re = halo(foot, 1e11, n=6000, k=1e-30); g = np.random.default_rng(5); b.st[:] = g.integers(0, 3, s.p.n); C.c_int.in_dll(X, "NH").value = 2; b.go(1e-9 / Q.TU, 2e-9 / Q.TU); p = view("npu_now", s.p.n).copy(); out = []; an = []
    for kind in (0, 1, 2):
        c = np.where((b.st == kind) & (s.R > 1) & (s.R < .97 * Re))[0]; c = c[np.argsort(s.R[c])]; w = 0.
        for lo in range(0, len(c), max(1, len(c) // 40)):
            i = c[lo]; R0 = s.R[i]; e = 1e-4 * R0; F = []
            for d in (e, -e): s.R[i] = R0 + d; F.append(sum(f.parts(s.R, s.m, b.st, b.cf)))
            s.R[i] = R0; a = -(F[0] - F[1]) / (2 * e * s.m[i]); w = max(w, abs(p[i] - a) / max(abs(a), .02 * s.p.a0))
        out.append(float(w))
    return dict(off=out)
def early(foot):
    """known answer 4: the galaxy of 1e11 Msun, history 0, with the whole law, against the same body in which nothing ever meets, up to the time when the first bit turns"""
    r = []
    for k in (500., 1e-30):
        s, t = Q.grown(foot, 1e11, "HUBBLE", Q.REAL[0], streams=True, j=.35, y0=.08, each=6, cdt=.1, fine=1., n1=1200); smooth(s, 0); b = Body(s, 5., 1, k=k); now = t; last = None
        while now * Q.TU < 13.:
            nx = now * 1.02; b.go(now, nx)
            if num(X, "NTURN") > 0: break
            now = nx; last = (now * Q.TU, s.R.copy(), s.v.copy(), s.L2.copy(), num(X, "CN1"), float(b.st.max()), float(b.cf.min()), num(X, "HEAT"), num(X, "MSET"))
        r.append(last)
    a, z = r; return dict(t=a[0], same=a[0] == z[0], met=a[4], off=float(max(np.abs(p - q).max() for p, q in zip(a[1:4], z[1:4]))), loose=a[5] == 0 and a[6] == 1, heat=a[7], sett=a[8])
def one(j):
    t = time.time(); k, a = j[0], j[1:]
    if k == "old": o = galaxy(a[0], float(a[1]), a[2], old=True, **OLD14); y = json.load(open(OLDR + "gal/%s_%s_%d_main.json" % a)); o = dict(off=max(abs(p - q) for p, q in zip(o["d"], y["d"])))
    if k == "oldcl": p = BIG + "/plain_%s.json" % a[0]; subprocess.check_call([sys.executable, "-W", "ignore", "-B", HERE + "/grh6b_plain.py", a[0], p]); o = dict(q=json.load(open(p)))
    if k == "ball": o = ball(a[0], **BALL[a[1]])
    if k == "two": o = two(*a)
    if k == "slope": o = slope(*a)
    if k == "early": o = early(*a)
    if k == "full": z = galaxy(a[0], 1e11, 0); o = dict(n1=z["CN1"], on=z["on"], worst=z["worst"])
    if k == "sab": z = galaxy(a[0], 3e11, a[1], merger=(a[2], .5), heal=0., brb=1.); o = dict(broken=z["broken"])
    return j, o, time.time() - t
MID = dict(Mc=3e11, M=3e11, L_=.1); BALL = dict(quiet={}, fierce=MID, fine=dict(MID, nodes=2.5), away=dict(Mc=5e11, M=5e11, R0=100., L_=.1, T_=.7))  # away: one that runs away; told, no line
if __name__ == "__main__":
    J = [("sab", f, i, t) for f in FTS for i in (6, 9) for t in (3.3, 5.9)] + [("old", "canonical", "3e+11", 0), ("old", "alt", "1e+10", 3), ("old", "canonical", "1e+11", 9), ("oldcl", "new"), ("oldcl", "old")] + [("ball", f, b) for f in FTS for b in BALL] + [("two", f, x) for f in FTS for x in (.5, .15)] + [(k, f) for k in ("slope", "early", "full") for f in FTS]
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        R = {}
        for z in ex.map(one, J): R[z[0]] = z[1]; print(z, flush=True)
    for j in J:
        o = R[j]; n = " ".join(str(x) for x in j[1:])
        if j[0] == "old": ok(o["off"] < 1e-9, "1. GWP14's law put back, stored run %s: largest difference %.1e dex" % (n, o["off"]))
        if j[0] in ("ball", "two"): (ok if j[-1] != "away" else tell)(o["stray"] < .01, "2. books, %s %s: stray %.5f of the binding at the end, motion + gravity + F (%.5f of the smaller of its first and last binding without the wall); healings %d, broken %.3f, settled %.3f, warmth %.2f and paid heights %.4f of the binding; refused: healing %d, breaking %d; at rest: breaking %d, touch %d; gone over %d bits, lots refused %d%s" % ("lone ball" if j[0] == "ball" else "law halo in two with the kick, x", n, o["stray"], o["least"], o["CHEAL"], o["broken"], o["settled"], o["heat"], o["paid"], o["CREF"], o["CPOOR"], o["CREST"], o["CN4"], o["COVER"], o["CLOTNO"], "; smaller mark at the end %.3f" % o["small"] if j[0] == "two" else ""))
        if j[0] == "slope": ok(max(o["off"]) < 1e-3, "3. forces against the change of F, %s: worst on loose, first, second mark %.1e %.1e %.1e" % (n, *o["off"]))
        if j[0] == "early": ok(o["met"] > 0 and o["off"] == 0 and o["loose"] and o["heat"] == 0 and o["sett"] == 0 and o["same"], "4. expanding, wall on, %s: %d meetings of spreading charge up to %.2f Gyr, when the first bit turns; places and speeds against the body in which nothing meets: largest difference %.1e; warmth %g, settled %g" % (n, o["met"], o["t"], o["off"], o["heat"], o["sett"]))
        if j[0] == "full": ok(o["n1"] > 0, "4. the same galaxy to today, %s: %d such meetings in all, none did anything" % (n, o["n1"]))
    lg = lambda q, p: float(np.abs(np.log10(np.array(q) / np.array(p))).max()); st = lambda t: json.load(open(OLDR + "cl/canonical_xcop_0.4_%s.json" % t))["q"]; a, b = R["oldcl", "new"]["q"], R["oldcl", "old"]["q"]
    ok(lg(a, b) < 1e-9, "1. GWP14's law put back, X-COP-like cluster, history 0.4: against GWP14's program, both built without reordered sums: largest difference %.1e dex. (GWP14's own program built so stands %.3f from its stored run, and its stored runs with other seeds stand %.3f and %.3f from it: a cluster run is known no better than that)" % (lg(a, b), lg(b, st("main")), lg(st("seed"), st("main")), lg(st("seed3"), st("main"))))
    ok(all(max(R["ball", f, b]["CHEAL"] for b in ("quiet", "fierce", "fine")) >= 20 for f in FTS), "2. at least 20 healings in a ball on each footing")
    for f in FTS: v = [R["sab", f, i, t]["broken"] for i in (6, 9) for t in (3.3, 5.9)]; ok(sum(x > .1 for x in v) >= 3, "5. SABOTAGE, no healing and broken breaks calm, %s: broken share %s: %d of 4 run away (3 needed)" % (f, " ".join("%.3f" % x for x in v), sum(x > .1 for x in v)))
    LG.append("ALL PASS" if not bad else "%d FAILED" % bad); print(LG[-1]); open(HERE + "/grh6b_check.out", "w").write("\n".join(LG + [END]) + "\n"); sys.exit(1 if bad else 0)
