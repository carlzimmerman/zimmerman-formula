"""GIC1 (FROZEN_CRITERIA.md 039615a8f8): test C of CLS1 with all five rules at work.   python3 -W ignore -B gic1.py check | run FOOTING [N] | rows | grade
CLS1's files are imported and never written. Units kpc, km/s, Msun; T in billion years. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math, time; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); C1 = ROOT + "/closure_2026_12_25/CLS1_one_set_of_rules_for_clusters"; sys.path.insert(0, C1)
import numpy as np; from scipy.spatial import cKDTree; from scipy.special import erf
import cls1_c as C; from cls1_lib import L3, Law, A0, G, FT, BIG as OLD
BIG = ROOT + "/_external_data/gic1"; os.makedirs(BIG, exist_ok=True); END = "GIC1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
KV = 500 * 2.0889e-10 * 200.; TU = L3.TU; NS, DT, EVERY = C.NS, C.DT, 2; EDGES = np.geomspace(1., 300., 41); GAL, ORB = C.GAL, C.ORB      # KV: K x 200 km/s in kpc^2/Msun km/s
class Sea:
    """the cluster's cold charge, all of it broken: 6/7 of its mass, with the random speeds that hold up the profile"""
    def __init__(s, cl, cold=6 / 7):
        s.c = cl; r = s.r = np.geomspace(1., 2e4, 4000); y = r / cl.rs; s.rho = cl.m0 / (4 * math.pi * r * (r + cl.rs) ** 2); f = s.rho * G * cl.M(r) / r ** 2; I = np.r_[np.cumsum((.5 * (f[1:] + f[:-1]) * np.diff(r))[::-1])[::-1], 0.]; s.sig = np.sqrt(I / s.rho); s.sig[-1] = s.sig[-2]; s.cold = cold
    def fast(s, V, sg, w=900.):
        """share of meetings at w or more for a charge that moves at V among charges with random speed sg one way"""
        V = np.maximum(V, 1e-3); a, b = (w + V) / (math.sqrt(2) * sg), (w - V) / (math.sqrt(2) * sg); return np.clip(1 - .5 * (erf(a) + erf(b)) + sg / (V * math.sqrt(2 * math.pi)) * (np.exp(-b * b) - np.exp(-a * a)), 0., 1.)
    def odds(s, x, v, dt): r = np.sqrt((x * x).sum(1)); return 1 - np.exp(-KV * s.cold * np.interp(r, s.r, s.rho) * s.fast(np.sqrt((v * v).sum(1)), np.interp(r, s.r, s.sig)) * dt / TU)
class Rules(Law):
    """CLS1's meetings; lam: speed limit w_c^2 = lam y (LETTER: such a pair passes, whatever its speed)"""
    def __init__(s, lam=0., **k): super().__init__(**k); s.lam = lam; s.y = None; s.n.update(limit=0)
    def once(s, x, v, calm, at, P, nb, depth):
        if s.lam:        # partners are drawn here and those under the limit are taken out, the rest go through CLS1's own round one by one
            j = nb[np.arange(len(at)), s.g.integers(0, nb.shape[1], len(at))]; w2 = ((v[at] - v[j]) ** 2).sum(1); out = calm[at] & calm[j] & (w2 < s.lam * .5 * (s.y[at] + s.y[j])); s.n["limit"] += int((out * P).sum()); P = np.where(out, 0., P); nb = j[:, None]
        return super().once(x, v, calm, at, P, nb, depth)
def move(f, x, v, m, orb, on=True, hold=True, lam=0., line=1 / 6, Ms=1e11, T=5., seed=1, thick=1., log=None, sea=True):
    """test C's leapfrog; on: the meetings. Every 0.1 billion years: mass of stars, calm and broken charge inside EDGES and 4/3 Re round the stars' middle"""
    n = len(m); calm = np.arange(n) >= NS; ef = np.ones(n); Z = L3.Points(m, calm, ef); law = Rules(foot=f, lam=lam, hold=hold, seed=seed); law.born(n); law.kind[calm] = 1; law.up(); cl = C.Cluster(thick=thick); S = Sea(cl); x, v = x.copy(), v.copy(); g = np.random.default_rng(1000 + seed); hp = np.zeros(n); V2 = line ** 2 * math.sqrt(G * A0[f] * Ms); cnt = dict(hit=0, sea_broke=0, sea_kept=0)
    if orb: X0, V0 = cl.start(*orb); x += X0; v += V0
    def mid(): c = np.median(x[:NS], 0); near = ((x[:NS] - c) ** 2).sum(1) < 100; return (x[:NS][near].mean(0), v[:NS][near].mean(0)) if near.any() else (c, np.median(v[:NS], 0))
    def acc():
        c = np.median(x[:NS], 0); Z.place(x, c); A = law.sums(Z, np.arange(n), x - c, ef, C.EPS); a = G * A[:, :3]; k = np.flatnonzero(calm); ge = G * A[k, 3:]; q = np.sqrt((ge * ge).sum(1)) + 1e-30; p = A0[f] * L3.push(q / A0[f], C.D0, C.ETA); h = -(p / q)[:, None] * ge; a[k] += h - h.mean(0); hp[:] = 0.; hp[k] = p; return a + cl.pull(x) if orb else a
    def depth(c):
        """y(r): the push summed from r outward, on spheres round the middle"""
        k = np.flatnonzero(calm); r = np.sqrt(((x - c) ** 2).sum(1)); o = np.sort(r[k]); q = np.geomspace(.3, 2000, 600); p = A0[f] * L3.push(G * m[-1] * np.searchsorted(o, q) / q ** 2 / A0[f], C.D0, C.ETA); Y = np.r_[np.cumsum((.5 * (p[1:] + p[:-1]) * np.diff(q))[::-1])[::-1], 0.]; y = np.interp(r, q, Y); y[~calm] = 0.; return y
    def meet():
        c, u = mid(); k = np.flatnonzero(calm); law.rest[:] = False; law.rest[k] = (((v[k] - u) ** 2).sum(1) < V2) & (hp[k] > 0); dt = EVERY * DT; new = []
        if lam: law.y = depth(c)
        cold = np.arange(NS, n); tr = cKDTree(x[cold]); d, nb = tr.query(x[k], 17, workers=4); d = d[:, -1]; many = np.full(len(k), 16.); z = d < C.EPS
        if z.any(): many[z] = tr.query_ball_point(x[k[z]], C.EPS, return_length=True, workers=4) - 1.       # density over the softening length at least (DEPARTURES.md D3)
        rho = many * m[-1] / (4 / 3 * math.pi * np.maximum(d, C.EPS) ** 3); new.append(law.meet(x, v, calm, m, k, rho, cold[nb[:, 1:]], dt, None))
        if orb and sea: k = np.flatnonzero(calm); h = k[g.random(len(k)) < S.odds(x[k], v[k], dt)]; cnt["hit"] += len(h); b = h if not hold else h[~law.rest[h]]; cnt["sea_broke"] += len(b); cnt["sea_kept"] += len(h) - len(b); calm[b] = False; law.kind[b] = 0; new.append(b)
        if sum(map(len, new)): law.kind[~calm] = 0; law.up()
    a = acc(); dt = DT / TU; out = []; K = int(round(T / DT)); t0 = time.time(); law.kx = KV / TU       # odds = kx rho dt with dt in billion years
    for k in range(K + 1):
        if k % int(round(.1 / DT)) == 0:
            c, u = mid(); r = np.sqrt(((x - c) ** 2).sum(1)); q = np.r_[C.RR[0], EDGES]; w = [np.histogram(r[z], np.r_[0., np.sort(q)], weights=m[z])[0].cumsum()[np.argsort(np.argsort(q))] for z in (np.arange(n) < NS, calm, (np.arange(n) >= NS) & ~calm)]; ax = (x[:NS] - c)[r[:NS] < 60 * .55 * C.RR[0]]; R2 = np.sort(np.sqrt((ax[:, :2] ** 2).sum(1)))
            out.append(dict(t=k * DT, stars=w[0].tolist(), calm=w[1].tolist(), free=w[2].tolist(), at=float(np.linalg.norm(c)), left=float(calm.sum() / (n - NS)), rest=float(law.rest[calm].mean()) if calm.any() else 0.))
            if log and k % int(round(1. / DT)) == 0: print("   %s %.1f Gyr, %.0f s: log mass in the half-light radius %.4f, broken %.3f, at rest %.2f, touches %d" % (log, k * DT, time.time() - t0, math.log10(sum(z[0] for z in w)), 1 - out[-1]["left"], out[-1]["rest"], law.n["soft"]), flush=True)
        if k < K:
            v += .5 * dt * a; x += dt * v; a = acc(); v += .5 * dt * a
            if on and (k + 1) % EVERY == 0: meet()
    cnt.update({z: float(law.n[z]) for z in ("soft", "broke", "kept", "limit", "cut")}); return out, cnt
LAM = dict(canonical=0., alt=.2)
def one(f, gn, orb, N=80000, tag="", **k):
    p = "%s/%s_%s_%s_%d%s.json" % (BIG, f, gn, orb, N, tag)
    if os.path.exists(p): return json.load(open(p))
    Ms, Re = GAL[gn]; C.NC = N; C.RR = [4 / 3 * Re, 10., 30., 100.]; x, v, m, i = C.build(f, Ms, Re); k = dict(dict(lam=LAM[f], Ms=Ms), **k); t = time.time(); o, c = move(f, x, v, m, ORB[orb], log="%s %s %s %d%s" % (f, gn, orb, N, tag), **k); z = dict(foot=f, gal=gn, orb=orb, N=N, tag=tag, opts={a: b for a, b in k.items()}, out=o, count=c, sec=time.time() - t); json.dump(z, open(p + ".part", "w")); os.replace(p + ".part", p); return z
last = lambda z, what=("stars", "calm", "free"), j=0: float(np.mean([math.log10(max(sum(o[w][j] for w in what), 1.)) for o in z["out"] if o["t"] > 4.499]))
if __name__ == "__main__" and sys.argv[1] == "speed":       # the galaxy alone, a tenth of a billion years: how long a run takes, nothing else is read
    Ms, Re = GAL["1e11"]
    for N in (20000, 80000): C.NC = N; C.RR = [4 / 3 * Re, 10., 30., 100.]; q = C.build("alt", Ms, Re); t = time.time(); move("alt", *q[:3], None, lam=.2, T=.1); print(N, "%.1f s for 50 steps" % (time.time() - t), flush=True)
def law_mass(f, L, r):
    """a lone galaxy on the law: half its light and the calm charge that goes with it, inside its half-light radius"""
    E = np.geomspace(C.D0 / (1 - C.D0), 1e6, 200000); D = E / (1 + E) + C.ETA * E; b = G * .5 * L / r ** 2 / A0[f]; return .5 * L + float(np.interp(b, E - D, D, left=0.)) * A0[f] * r * r / G
def like(z):
    """DHC1's comparison: mass inside the half-light radius it has now, over that of a lone galaxy on the law with its light and size, dex, mean of the last half billion years. Light: stars inside ten seen half-light radii"""
    Re = GAL[z["gal"]][1]; Q = []
    for o in z["out"]:
        if o["t"] > 4.499: s, t = np.array(o["stars"][1:]), np.sum([o[w][1:] for w in ("stars", "calm", "free")], 0); L = np.interp(math.log(10 * Re), np.log(EDGES), s); r = math.exp(np.interp(.5 * L, s, np.log(EDGES))); Q.append((math.log10(np.interp(math.log(r), np.log(EDGES), t) / law_mass(z["foot"], L, r)), L, r))
    return np.mean(Q, 0)
def passed(f, but=None):
    """no known answer failed for this footing; those without a footing count for both; but: one that is left out"""
    L = open(HERE + "/gic1_check.out").read().splitlines(); L = [l for l in L if l[:4] in ("PASS", "FAIL") and (f in l or not any(q in l for q in FT)) and not (but and but in l)]; assert len(L) >= 4; return all(l.startswith("PASS") for l in L)
MID, LINE = .005, .07; ins = lambda d: abs(d - MID) < LINE; BIGO = ("round500", "o1000_150")
if __name__ == "__main__" and sys.argv[1] == "run":
    f = sys.argv[2]
    if not passed(f):       # known answer failed: no vote on this footing (D4). alt: the six without the speed limit beside, no vote (D5)
        if f == "alt" and passed(f, "(2)"): [one(f, gn, o, 80000, "_nolimit", lam=0.) for gn in ("1e11", "3e10") for o in ("alone",) + BIGO + ("o1500_300",)]
        print("done, no vote"); sys.exit()
    for o in ("round500", "o1000_150", "o1500_300"): one(f, "1e11", o); one(f, "3e10", o)
    for N in (160000, 40000): [one(f, "1e11", o, N) for o in ("alone",) + BIGO]
    for tg, k in ([("_nolimit", dict(lam=0.))] if f == "alt" else []) + [("_third", dict(line=1 / 3))]: [one(f, "1e11", o, 80000, tg, **k) for o in ("alone",) + BIGO]
    print("done")
if __name__ == "__main__" and sys.argv[1] == "grade":
    LG = []; P = lambda s="": (print(s, flush=True), LG.append(s)); J = {}; dd = lambda f, g_, o, N=80000, t="", **k: last(one(f, g_, o, N, t), **k) - last(one(f, g_, "alone", N, t), **k); W = lambda S: "HOLDS" if all(map(ins, S.values())) else "STRAINED" if all(ins(d) for k, d in S.items() if k[1] != "o1000_150") else "DOES NOT"
    P("GIC1. All mass inside the half-light radius, in the cluster less alone, dex, mean of the last half billion years. Line: -0.065 to +0.075. Test C in brackets, tide alone, same number of charges\n")
    for f in FT:
        if not passed(f):
            J[f] = dict(word="NOT EVALUABLE"); P("  WORD %s: NOT EVALUABLE, a known answer fails" % f)
            if f == "alt": D = {(g_, o): dd(f, g_, o, t="_nolimit") for g_ in GAL for o in ORB if o != "alone"}; J[f]["beside_nolimit"] = dict(word=W(D), d={"%s %s" % k: d for k, d in D.items()}); P("  beside, no vote, alt without the speed limit (four rules, 80,000 charges): %s: %s" % ("  ".join("%s %s %+.3f" % (*k, d) for k, d in D.items()), W(D)))
            P(); continue
        V = {(g_, o): dd(f, g_, o) for g_ in GAL for o in ORB if o != "alone"}; old = {k: C.last(json.load(open("%s/c2/%s_%s_%s.json" % (OLD, f, *k)))) - C.last(json.load(open("%s/c2/%s_%s_alone.json" % (OLD, f, k[0])))) for k in V}; V80 = dict(V); fr, st = [], True
        for (g_, o), d in V80.items(): z, a = one(f, g_, o), one(f, g_, "alone"); e = z["out"][-1]; l, la = like(z), like(a); r3 = lambda w, j: last(z, w, j) - last(a, w, j); j30, j100 = (1 + int(np.abs(EDGES - q).argmin()) for q in (30., 100.)); al = ("stars", "calm", "free"); P("  %-9s %s %-9s %+.4f (%+.4f) | stars %+.3f, charge %+.3f | like for like %+.3f, light %.2f, size %.2f | near 30 and 100 kpc %+.3f %+.3f | broken %.2f, broken share of the charge in the half-light radius %.2f" % (f, g_, o, d, old[g_, o], r3(("stars",), 0), r3(("calm", "free"), 0), l[0] - la[0], l[1] / la[1], l[2] / la[2], r3(al, j30), r3(al, j100), 1 - e["left"], e["free"][0] / max(e["free"][0] + e["calm"][0], 1)))
        for o in BIGO:
            q = [dd(f, "1e11", o, N) for N in (40000, 80000, 160000)]; far = 2 * q[2] - q[1]; V["1e11", o] = q[2]; st &= abs(q[2] - q[1]) < .015; fr += ["%s, endless charges" % o] * (ins(far) != ins(q[2])); P("  %-9s 1e11 %-9s with 40, 80, 160 thousand charges %+.4f %+.4f %+.4f; endless %+.4f" % (f, o, *q, far))
        fr += ["%s %s near a line" % k for k, d in V.items() if abs(abs(d - MID) - LINE) < .01]; w = W(V)
        for tg, nm in ([("_nolimit", "no speed limit")] if f == "alt" else []) + [("_third", "line of rest a third")]: D = {o: dd(f, "1e11", o, 80000, tg) for o in BIGO}; w2, w1 = W({**V80, **{("1e11", o): d for o, d in D.items()}}), W(V80); fr += [nm] * (w2 != w1); P("  row %s: round %+.4f, deepest %+.4f: %s, the same runs of the vote %s" % (nm, D["round500"], D["o1000_150"], w2, w1))
        word = w if st else "NOT SETTLED"; J[f] = dict(word=word, line=w, fragile=fr, d={"%s %s" % k: d for k, d in V.items()}); P("  the six: %s\n  WORD %s: %s%s\n" % ("  ".join("%s %s %+.3f" % (*k, d) for k, d in V.items()), f, word, ", FRAGILE (%s)" % "; ".join(fr) if fr else ""))
    P(END); open(HERE + "/gic1.out", "w").write("\n".join(LG) + "\n"); json.dump(J, open(HERE + "/gic1.json", "w"), indent=1)
