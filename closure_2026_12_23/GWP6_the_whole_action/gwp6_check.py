"""GWP6 known answers (section 4).  python3 -W ignore -B gwp6_check.py -> gwp6_check.out   |   MUTATE -> gwp6_MUTATE.out, exit 1: the change of the speed left out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, time; from concurrent.futures import ProcessPoolExecutor
from gwp6_lib import *; LG = []; bad = 0
def ok(c, s):
    global bad; bad += not c; s = ("PASS " if c else "FAIL ") + s; print(s, flush=True); LG.append(s)
GX, GW = np.polynomial.legendre.leggauss(8)
def field(r, q, a0, D0, eps):
    """energy of the push field, a0^2/G int (D E - L) r^2 dr, for calm charge q[k] between r[k] and r[k+1], out to where the push stops"""
    y0 = D0 / (1 - D0); end = math.sqrt(Q.G * q[-1] / (a0 * D0)); k = r < end; r, q = r[k], q[k]; e = np.append(r, max(end, r[-1])); w = .5 * (e[1:] - e[:-1]); c = .5 * (e[1:] + e[:-1]); x = c[:, None] + w[:, None] * GX; D = Q.G * q[:, None] / (a0 * x * x)
    E1 = (D - D0) / eps; b = 1 + eps - D; E2 = (-b + np.sqrt(b * b + 4 * eps * D)) / (2 * eps); E = np.where(D <= D0, 0., np.where(E1 <= y0, E1, E2)); Lg = np.where(E <= y0, D0 * E, D0 * y0 + (E - np.log1p(E)) - (y0 - math.log1p(y0))) + eps * E * E / 2
    return a0 * a0 / Q.G * float(((D * E - Lg) * x * x * w[:, None] * GW).sum())
def ball(sc, band=1., T_=5., n=3000, stp=6., cdt=.1, Mc=1e11, M=1e10, h=5.):
    HB, stp, cdt = math.log(1 + h / 100), stp / fine(h), cdt * fine(h)
    """a lone ball of charge round ordinary matter, at rest, 150 kpc, no expansion, no loss. Every 0.1 Gyr: energy of motion, gravity, field energy on the nodes, share of the charge where calm matter does not hold together"""
    m = np.full(n, Mc / n); q = np.cumsum(m); R = 150. * ((q - .5 * m) / Mc) ** (1 / 3); s = Q.Run("canonical", M, R, m, lambda t: 1., lambda t: 1., y0=.08, v=np.zeros(n), streams=True, j=.35, tab=(0., 20. / Q.TU), cdt=cdt); s.p.Ec, s.p.sc, s.p.form = 1e30, sc, 1
    s.L2 = .02 * Q.G * (q + M) * s.R; s.met, s.gone = np.zeros(n), np.zeros(1); put(NEW[1], QZ=0., BAND=band, STP=stp, HN=HB); x = NEW[1]; o = []
    for t in np.arange(0, T_ + 1e-9, .1):
        x.slow(C.byref(s.p), t / Q.TU, (t + (1e-7 if t == 0 else 0)) / Q.TU, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, 1e9, .05, s.met, s.gone); N = x.node_count(); S = np.ctypeslib.as_array(x.node_calm(), (N,)).copy(); k = np.argsort(s.R, kind="stable"); r, v, l, q = s.R[k], s.v[k], s.L2[k], np.cumsum(s.m[k])
        K = .5 * (s.m[k] * (v * v + l / (r * r))).sum(); U = -(Q.G * s.m[k] * ((q - .5 * s.m[k]) / r + M / (r + s.p.ah))).sum(); W = field(.01 * np.exp(HB * np.arange(N)), np.maximum(np.cumsum(S), 1e-300), s.p.a0, s.D0, s.p.eps); o.append([t, K, U, W, 0., float(S.sum() / Mc)])
        if t < T_ - 1e-9: x.slow(C.byref(s.p), t / Q.TU, (t + .1) / Q.TU, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, 1e9, .05, s.met, s.gone)
    put(x, BAND=1.); o = np.array(o); H = o[:, 1:4].sum(1); return dict(drift=float(np.abs(H - H[0]).max()), Wmax=float(o[:, 3].max()), calm=float(o[:, 5].min()), K=float(o[:, 1].max()), rows=o.tolist())
EH = (.4, .25, .6)
def one(k):
    """the runs of the check, each by name; old: GWP4's own programs, switch off"""
    t = time.time(); a = k.split("_")
    if a[0] in ("new", "old"):
        if a[0] == "old": W4.NEW = NEW4; L.CL, L.GA = NEW4
        if a[1] == "gal": f, M, i = (("canonical", 1e10, 5), ("alt", 1e11, 3))[int(a[2])]; o = galaxy(f, M, i, sc=1e7)["d"] if a[0] == "new" else W4.galaxy(f, M, i, "OWN", sc=1e7)[2].tolist()
        else: o = cluster(a[1], a[2], float(a[3]), sc=1e7) if a[0] == "new" else W4.cluster(a[1], a[2], float(a[3]), "OWN", sc=1e7)
        W4.NEW = NEW; L.CL, L.GA = NEW; return o, time.time() - t
    return ball(**dict(band=dict(sc=100.), band3=dict(sc=100., h=3.), fine=dict(sc=100., stp=12., cdt=.05), calm=dict(sc=1e7), mutate=dict(sc=100., band=0.))[a[0]]), time.time() - t
def books(o, tx): return ok(o["drift"] < .02 * o["Wmax"], "%s: the energy H strays by %.4f of the largest field energy (0.02 allowed); at the worst time %.0f per cent of the charge is calm" % (tx, o["drift"] / o["Wmax"], 100 * o["calm"]))
if __name__ == "__main__":
    import gwp_grid as G
    if sys.argv[1:] == ["MUTATE"]:
        o, _ = one("mutate"); books(o, "SABOTAGE, the change of the speed left out"); s = "refused, exit 1" if bad else "NOT REFUSED"; print(s); open(HERE + "/gwp6_MUTATE.out", "w").write("\n".join(LG + [s, END]) + "\n"); sys.exit(1 if bad else 0)
    J = ["new_gal_0", "new_gal_1", "old_gal_0", "old_gal_1"] + ["%s_%s_%s_%g" % (o, k, f, e) for o in ("new", "old") for f in FT for e in EH for k in ("xcop", "clash")] + ["band", "band3", "fine", "calm"]
    with ProcessPoolExecutor(int(sys.argv[1]) if sys.argv[1:] else 9) as ex: R = dict(zip(J, ex.map(one, J)))
    for i, tx in enumerate(("canonical, 1e10 Msun", "alt, 1e11 Msun")): d = np.array(R["new_gal_%d" % i][0]) - np.array(R["old_gal_%d" % i][0]); ok(np.abs(d).max() < .02, "(a) switch off, galaxy, %s: GWP4's halo comes back within %.4f dex at all %d radii (0.02 allowed)" % (tx, np.abs(d).max(), len(d)))
    for f in FT:
        d = np.array([[G.score(f, *[R["new_%s_%s_%g" % (k, f, e)][0] for k in ("xcop", "clash")], key=r)[0] - G.score(f, *[R["old_%s_%s_%g" % (k, f, e)][0] for k in ("xcop", "clash")], key=r)[0] for e in EH] for r in (100., 300.)]); ok(np.abs(d.mean(1)).max() < .3, "(a) as amended, switch off, clusters, %s, nodes 3 per cent apart: C minus GWP4's program at histories 0.4 0.25 0.6: at 100 kpc %s, mean %+.2f; at 300 kpc %s, mean %+.2f (mean within 0.3 allowed)" % (f, " ".join("%+.2f" % x for x in d[0]), d[0].mean(), " ".join("%+.2f" % x for x in d[1]), d[1].mean()))
    books(R["band"][0], "(b) a lone ball crosses the band"); books(R["band3"][0], "    the same, nodes 3 per cent apart"); books(R["fine"][0], "    the same, half the step"); books(R["calm"][0], "    the same, switch off")
    LG.append("seconds: " + ", ".join("%s %.0f" % (k, R[k][1]) for k in J)); LG.append("ALL PASS" if not bad else "%d FAILED" % bad); print("\n".join(LG[-2:])); open(HERE + "/gwp6_check.out", "w").write("\n".join(LG + [END]) + "\n"); sys.exit(1 if bad else 0)
