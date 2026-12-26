"""CLS1 test C (FROZEN_CRITERIA.md 0d1c74c1dd, section 3C): does a galaxy inside a cluster keep its halo when settled charge does not break and only its own halo pushes it?
  python3 -W ignore -B cls1_c.py check | run [FOOTING] | grade      Every pull is a plain sum on the graphics chip. Units kpc, km/s, Msun.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from cls1_lib import *
OUT = BIG + "/c"; os.makedirs(OUT, exist_ok=True); D0, ETA = .08 / 1.08, .003; TU = L3.TU; GAL = {"3e10": (3e10, 3.0), "1e11": (1e11, 5.0)}; ORB = dict(alone=None, round500=(500., 500.), o1500_300=(1500., 300.), o1000_150=(1000., 150.)); NS, NC, EPS, DT, T1 = 8000, 20000, .3, 2e-3, 5.
class Cluster:
    """5e14 Msun inside 1.6 Mpc, concentration 5, everything with that one profile; held still. thick: density times this (sabotage)"""
    def __init__(s, M=5e14, R=1600., c=5., thick=1.): s.rs = R / c; s.m0 = thick * M / (math.log(1 + c) - c / (1 + c))
    def M(s, r): y = r / s.rs; return s.m0 * (np.log(1 + y) - y / (1 + y))
    def pull(s, x): r = np.sqrt((x * x).sum(1)); return -(G * s.M(r) / r ** 3)[:, None] * x
    def phi(s, r): return -G * s.m0 * math.log(1 + r / s.rs) / r
    def start(s, ra, rp):
        if ra == rp: return np.array([ra, 0, 0.]), np.array([0, math.sqrt(G * s.M(ra) / ra), 0.])
        v = rp * math.sqrt(2 * (s.phi(ra) - s.phi(rp)) / (ra * ra - rp * rp)); return np.array([ra, 0, 0.]), np.array([0, v, 0.])
def hern(r, Ms, a): return Ms * r * r / (r + a) ** 2
def build(f, Ms, Re, nfw=False, seed=1):
    """stars: Hernquist's ball, seen half-light radius Re, speeds by Eddington's formula in all of the pull. charge: at rest on the law round them, out to where the push begins; or an ordinary halo of the same mass inside 30 kpc, concentration 10, with speeds of its own"""
    g = np.random.default_rng(seed); a = Re / 1.8153; a0 = A0[f]; r = np.geomspace(.01, 3000, 30000); b = G * hern(r, Ms, a) / r ** 2 / a0; E = np.geomspace(D0 / (1 - D0), 1e6, 600000); D = E / (1 + E) + ETA * E; Dr = np.interp(b, E - D, D, left=0.); on = b > (E - D)[0]; edge = r[on].max(); Mc = np.maximum.accumulate(np.where(on, Dr * a0 * r * r / G, 0.)); Mc[~on & (r > edge)] = Mc[on].max(); M30 = float(np.interp(30., r, Mc))
    if nfw: m = lambda y: np.log(1 + y) - y / (1 + y); rv = 210.; [rv := (Mv := M30 * m(10.) / m(300. / rv)) ** (1 / 3) * (3 / (4 * math.pi * 200 * 136.)) ** (1 / 3) for _ in range(200)]; rs = rv / 10; Mc = Mv * m(np.minimum(r, rv) / rs) / m(10.); edge = rv
    Ma = hern(r, Ms, a) + Mc; phi = np.concatenate([-(np.cumsum((.5 * (G * Ma[1:] / r[1:] ** 2 + G * Ma[:-1] / r[:-1] ** 2) * np.diff(r))[::-1])[::-1]), [0.]]) - G * Ma[-1] / r[-1]
    def draw(M_, n, top):
        u = (g.permutation(n) + .5) / n * M_[r <= top].max(); q = np.interp(u, M_[r <= top], r[r <= top]); d = g.normal(size=(n, 3)); return q, d / np.linalg.norm(d, axis=1)[:, None]
    def speeds(M_, q):
        """Eddington: f(e) from the density of M_ in phi, then a speed for each place"""
        rho = np.gradient(M_, r) / (4 * math.pi * r * r); k = (r > .02) & (rho > rho.max() * 1e-14); psi, rh = -phi[k][::-1], rho[k][::-1]; e = np.geomspace(psi.min() * 1.0005, psi.max() * .9995, 500); dr = np.gradient(rh, psi); F_ = np.zeros(len(e))
        for j, e_ in enumerate(e): th = np.linspace(0, math.pi / 2, 400); p = psi.min() + (e_ - psi.min()) * np.sin(th) ** 2; F_[j] = np.trapz(np.interp(p, psi, dr) * 2 * math.sqrt(e_ - psi.min()) * np.sin(th), th)
        fe = np.maximum(np.gradient(F_, e), 0.); w = np.zeros(len(q)); ps = -np.interp(q, r, phi)
        for j in range(0, len(q)): y = np.linspace(0, math.sqrt(max(2 * (ps[j] - psi.min()), 1e-9)), 200); h = np.cumsum(np.interp(ps[j] - y * y / 2, e, fe, left=0.) * y * y); w[j] = np.interp(g.random() * h[-1], h, y) if h[-1] > 0 else 0.
        d = g.normal(size=(len(q), 3)); return w[:, None] * d / np.linalg.norm(d, axis=1)[:, None]
    qs, ds = draw(hern(r, Ms, a), NS, 60 * a); qc, dc = draw(Mc, NC, edge); xs, xc = qs[:, None] * ds, qc[:, None] * dc; vs = speeds(hern(r, Ms, a), qs); vc = speeds(Mc, qc) if nfw else np.zeros((NC, 3)); m = np.r_[np.full(NS, hern(60 * a, Ms, a) / NS), np.full(NC, Mc.max() / NC)]; return np.concatenate([xs, xc]), np.concatenate([vs, vc]), m, dict(edge=float(edge), Mcalm=float(Mc.max()), M30=M30, r=r, Ma=Ma, a=a)
def move(f, x, v, m, orb, nfw=False, thick=1., T=T1, log=None):
    """leapfrog in the cluster's frame. Read each 0.1 billion years: mass inside 4/3 Re and a few more radii round the stars' middle"""
    n = len(m); calm = np.arange(n) >= NS; ef = np.ones(n); Z = L3.Points(m, calm, ef); law = Law(foot=f); law.born(n); law.kind[calm] = 0 if nfw else 1; law.up(); C = Cluster(thick=thick); x, v = x.copy(), v.copy(); c0 = np.zeros(3)
    if orb: X0, V0 = C.start(*orb); x += X0; v += V0
    def acc(x):
        c = np.median(x[:NS], 0); Z.place(x, c); A = law.sums(Z, np.arange(n), x - c, ef, EPS); a = G * A[:, :3]
        if not nfw: ge = G * A[NS:, 3:]; q = np.sqrt((ge * ge).sum(1)) + 1e-30; h = -(A0[f] * L3.push(q / A0[f], D0, ETA) / q)[:, None] * ge; a[NS:] += h - h.mean(0)
        return a + C.pull(x) if orb else a
    a = acc(x); dt = DT / TU; out = []; K = int(round(T / DT)); t0 = time.time()
    for k in range(K + 1):
        if k % int(round(.1 / DT)) == 0:
            c = np.median(x[:NS], 0); near = ((x[:NS] - c) ** 2).sum(1) < 100; c = x[:NS][near].mean(0) if near.any() else c; r = np.sqrt(((x - c) ** 2).sum(1)); out.append([k * DT] + [float(m[r < R].sum()) for R in RR] + [float(m[NS:][r[NS:] < R].sum()) for R in RR] + [float(np.linalg.norm(c)), float(np.sqrt(((v[:NS][near] - v[:NS][near].mean(0)) ** 2).mean()))])
            if log and k % int(round(1. / DT)) == 0: print("   %s %.1f Gyr, %.0f s: mass inside the radii %s" % (log, k * DT, time.time() - t0, " ".join("%.3e" % q for q in out[-1][1:1 + len(RR)])), flush=True)
        if k < K: v += .5 * dt * a; x += dt * v; a = acc(x); v += .5 * dt * a
    return out
RR = []
def one(f, gn, orb, nfw=False):
    global RR; p = "%s/%s_%s_%s%s.json" % (OUT, f, gn, orb, "_ord" if nfw else ""); Ms, Re = GAL[gn]; RR = [4 / 3 * Re, 10., 30., 100.]
    if os.path.exists(p): return json.load(open(p))
    x, v, m, i = build(f, Ms, Re, nfw); o = move(f, x, v, m, ORB[orb], nfw, log="%s %s %s%s" % (f, gn, orb, " ordinary" if nfw else "")); z = dict(foot=f, gal=gn, orb=orb, nfw=nfw, RR=RR, edge=i["edge"], Mcalm=i["Mcalm"], M30=i["M30"], out=o); json.dump(z, open(p + ".part", "w")); os.replace(p + ".part", p); return z
last = lambda z, j=1: float(np.mean([math.log10(o[j]) for o in z["out"] if o[0] > T1 - .501]))
if __name__ == "__main__":
    LG = []; P = lambda s="": (print(s, flush=True), LG.append(s)); md = sys.argv[1]; FO = FT
    if md == "check":
        BAD = []; ok = lambda c, s: (P(("PASS " if c else "FAIL ") + s), BAD.append(s) if not c else None)
        for f in FO:
            Ms, Re = GAL["1e11"]; RR = [4 / 3 * Re, 10., 30., 100.]; x, v, m, i = build(f, Ms, Re); r = np.sqrt((x * x).sum(1)); w = [abs(math.sqrt(m[r < R].sum() / np.interp(R, i["r"], i["Ma"])) - 1) for R in RR]; ok(max(w) < .02, "(2) %s: round speeds from the points against the profile at %s kpc: off by %s (0.02); calm charge %.2e Msun out to %.0f kpc" % (f, " ".join("%.1f" % R for R in RR), " ".join("%.4f" % q for q in w), i["Mcalm"], i["edge"]))
        for f in FO:
            for gn in GAL: z = one(f, gn, "alone"); q = [math.log10(o[1]) for o in z["out"]]; ok(max(abs(a - q[0]) for a in q) < .02, "(1) %s, %s Msun alone for 5 billion years: mass inside the half-light radius moves by %.4f dex at most (0.02); inside 30 kpc %+.4f, 100 kpc %+.4f at the end" % (f, gn, max(abs(a - q[0]) for a in q), *(math.log10(z["out"][-1][j] / z["out"][0][j]) for j in (3, 4))))
        f = "canonical"; RR = [4 / 3 * 3., 10., 30., 100.]; x, v, m, i = build(f, *GAL["3e10"]); o = move(f, x, v, m, ORB["o1000_150"], thick=100., T=1.5); d = math.log10(o[-1][1] / o[0][1]); ok(abs(d) > .07, "(3) sabotage, a cluster 100 times denser, deepest orbit, 1.5 billion years: %+.3f dex, seen" % d)
        P("ALL PASS" if not BAD else "%d FAILED" % len(BAD)); P(END); open(HERE + "/cls1_c_check.out", "w").write("\n".join(LG) + "\n"); sys.exit(bool(BAD))
    if md == "run":
        assert "ALL PASS" in open(HERE + "/cls1_c_check.out").read()
        for nfw in (False, True):
            for f in ([sys.argv[2]] if len(sys.argv) > 2 else FO):
                for gn in GAL:
                    for orb in ORB: one(f, gn, orb, nfw)
        print("done")
    if md == "grade":
        J = {}; P("Test C. Mass inside the half-light radius (in space), inside the cluster less alone, dex, mean of the last half billion years. Measured: +0.011 +- 0.009 and +0.000 +- 0.012; line: within 0.07 of +0.005\n")
        for f in FO:
            S = {}
            for gn in GAL:
                for nfw in (False, True):
                    a = one(f, gn, "alone", nfw); R = {o: one(f, gn, o, nfw) for o in ORB if o != "alone"}; d = {o: last(R[o]) - last(a) for o in R}; S.update({(gn, o): d[o] for o in d} if not nfw else {})
                    P("  %-9s %s Msun of stars, %-16s %s | inside 30 kpc %s | calm or cold inside 100 kpc left %s" % (f, gn, "ordinary halo:" if nfw else "own push:", "  ".join("%s %+.3f" % (o, d[o]) for o in d), " ".join("%+.3f" % (last(R[o], 3) - last(a, 3)) for o in d), " ".join("%.2f" % 10 ** (last(R[o], 8) - last(a, 8)) for o in d)))
            fine = {k: abs(d - .005) < .07 for k, d in S.items()}; w = "HOLDS" if all(fine.values()) else "STRAINED" if all(q for k, q in fine.items() if k[1] != "o1000_150") else "DOES NOT"; J[f] = dict(word=w, d={"%s %s" % k: q for k, q in S.items()}); P("  WORD %s: %s\n" % (f, w))
        P(END); open(HERE + "/cls1_c.out", "w").write("\n".join(LG) + "\n"); json.dump(J, open(HERE + "/cls1_c.json", "w"), indent=1)
