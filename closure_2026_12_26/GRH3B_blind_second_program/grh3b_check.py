"""GRH3B known answers.  nice -n 10 python3 -W ignore -B grh3b_check.py N -> grh3b_check.out
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import json, time
from concurrent.futures import ProcessPoolExecutor
from grh3b_lib import *
import gwp6_check as C6
LG = []; bad = 0
OLDG = ROOT + "/_external_data/gwp14/"
def ok(c, s):
    global bad; bad += not c; s = ("PASS " if c else "FAIL ") + s; print(s, flush=True); LG.append(s)
def push_energy(r, q, a0, D0, e): return C6.field(r, q, a0, D0, e) if math.sqrt(Q.G * q[-1] / (a0 * D0)) > r[0] else 0.
def wall_energy(r, k, a0, D0, b):
    """- a0^2 / G int b S(D_k) r^2 dr, settled charge k[j] inside from node r[j] on; worked out here with a fine sum of its own"""
    if k[-1] <= 0: return 0.
    end = math.sqrt(Q.G * k[-1] / (a0 * D0 / 2)); e = np.unique(np.concatenate([r[r < end], [end]])); tot = 0.
    for u, v, q in zip(e[:-1], e[1:], k[:len(e) - 1]):
        x = u + (v - u) * (np.arange(40) + .5) / 40; t = np.clip(2 * Q.G * q / (a0 * x * x) / D0 - 1, 0, 1); tot += (t * t * (3 - 2 * t) * x * x).sum() * (v - u) / 40
    return -a0 * a0 / Q.G * b * tot
def setup(foot, M, R, m, L2, nodes, cdt=.1, stp=6., **o):
    HB = math.log(1 + nodes / 100); n = len(R); s = Q.Run(foot, M, R, m, lambda t: 1., lambda t: 1., y0=.08, v=np.zeros(n), streams=True, j=.35, tab=(0., 20. / Q.TU), cdt=cdt * fine(nodes)); s.p.Ec, s.p.sc, s.p.form = 1e30, 1e7, 1
    use(NEW); S.rule(); x = NEW[1]; grh(x, **{k: o.pop(k) for k in KG if k in o}); W.law(x, {**LAW, **o}); s.L2 = L2; s.met, s.gone = np.zeros(n), np.zeros(1); put(x, QZ=0., BAND=1., STP=stp / fine(nodes), HN=HB); W5.start(x, 1e6, 7, 1.)
    go = lambda ta, tb: x.slow(C.byref(s.p), ta / Q.TU, tb / Q.TU, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, 1e7 / Q.TU, .05, s.met, s.gone); return s, x, go, HB
def ball(foot, T_=5., n=3000, Mc=1e11, M=1e10, R0=150., L_=.02, nodes=5., dt=.1, **o):
    m = np.full(n, Mc / n); q = np.cumsum(m); R = R0 * ((q - .5 * m) / Mc) ** (1 / 3); s, x, go, HB = setup(foot, M, R, m, L_ * Q.G * (q + M) * R, nodes, **o); a = []; b = num(x, "BW")
    for t in np.arange(0, T_ + 1e-9, dt):
        go(t, t + 1e-7); N = x.node_count(); rn = .01 * np.exp(HB * np.arange(N)); Z, Y = np.cumsum(arr(x, "node_calm", N)), np.cumsum(arr(x, "node_k", N)); k = np.argsort(s.R, kind="stable"); r, v, l, q = s.R[k], s.v[k], s.L2[k], np.cumsum(s.m[k])
        K_ = .5 * (s.m[k] * (v * v + l / (r * r))).sum(); U = -(Q.G * s.m[k] * ((q - .5 * s.m[k]) / r + M / (r + s.p.ah))).sum()
        a.append([K_, U, push_energy(rn, np.maximum(Z, 1e-300), s.p.a0, s.D0, s.p.eps), wall_energy(rn, Y, s.p.a0, s.D0, b), num(x, "HEAT"), Z[-1] / Mc, Y[-1] / Mc, num(x, "GAIN")])
        if t < T_ - 1e-9: go(t + 1e-7, t + dt)
    a = np.array(a); H = a[:, :5].sum(1); top = a[:, 2].max()
    return dict(stray=float(np.abs(H - H[0]).max() / (top + a[-1, 4] + max(a[-1, 7], 0))), stray2=float(np.abs(H - H[0]).max() / top), calm=float(a[-1, 5]), settled=float(a[-1, 6]), wall=float(-a[-1, 3] / top), warm=float(a[-1, 4] / top), setw=num(x, "SHEAT") / top, half=float(np.interp(.5, a[:, 6], np.arange(0, T_ + 1e-9, dt))), **note(x), nbrk=num(x, "NBRK") / Mc, freed=float(a[-1, 7] / top))
def halo(foot, M, n=4000, T_=5., **o):
    Re = Q.edge(M, foot, .08); g = np.geomspace(.02, Re, 4000); qc = np.maximum.accumulate(Q.law_charge(M, foot, g)); Mc = qc[-1]; m = np.full(n, Mc / n); R = np.interp((np.arange(n) + .5) / n * Mc, qc, g); s, x, go, HB = setup(foot, M, R, m, np.full(n, 1e-9), 5., stborn=1., **o)
    rr = np.append(np.geomspace(2., Re / 2, 30), Re); law = Q.A0[foot] * Q.law(Q.gb(M, rr) / Q.A0[foot]); D = []
    for t in np.arange(0, T_, .1): go(t, t + .1); D.append(np.log10(s.sample(rr, t)[3] / law))
    D = np.array(D); i = np.unravel_index(np.abs(D).argmax(), D.shape); return dict(worst=float(D[i]), at=float(rr[i[1]]), when=.1 * (i[0] + 1), R=Re, last=float(np.abs(D[-10:].mean(0)).max()), settled=float((arr(x, "st_now", n)).mean()))
BALL = dict(soft={}, half=dict(nodes=2.5), brk=dict(Mc=5e11, M=5e11, R0=100., L_=.1, T_=2., wb=400.), brk0=dict(Mc=5e11, M=5e11, R0=100., L_=.1, T_=2., wb=400., rest=0.))
def same(new, old): return max(abs(p - q) for p, q in zip(new["d"], old["d"]))
def one(k):
    t = time.time(); a = k.split("|")
    if a[0] == "old": o = dict(off=same(gal(a[1], float(a[2]), int(a[3]), b=0., rest=0.), json.load(open(OLDG + "gal/%s_%s_%s_main.json" % (a[1], a[2], a[3])))))
    if a[0] == "oldcl": z = clu("xcop", a[1], .4, b=0., rest=0.); y = json.load(open(OLDG + "cl/%s_xcop_0.4_main.json" % a[1])); o = dict(off=float(np.abs(np.log10(np.array(z["q"]) / np.array(y["q"]))).max()))
    if a[0] == "ball": o = ball(a[1], **BALL[a[2]])
    if a[0] == "halo": o = halo(a[1], float(a[2]))
    if a[0] == "sab": z = gal(a[1], 6.6e10, 3, settle=0.); o = dict(share=z["share"], on=z["on"], worst=z["worst"])
    return o, time.time() - t
FTS = ("canonical", "alt")
if __name__ == "__main__":
    J = ["old|canonical|1e+10|3", "old|alt|3e+11|0", "oldcl|canonical"] + ["ball|%s|%s" % (f, b) for f in FTS for b in BALL] + ["halo|%s|%s" % (f, M) for f in FTS for M in ("1e10", "1e11")] + ["sab|canonical", "sab|alt"]
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: R = dict(zip(J, ex.map(one, J)))
    for k in J[:3]: o = R[k][0]; ok(o["off"] < (1e-9 if k[:4] == "old|" else .02), "(a) b = 0, clause of rest off, GWP14's stored run %s: largest difference over all radii %.1e dex" % (k.replace("|", " "), o["off"]))
    for k in J[3:11]: o = R[k][0]; ok(o["stray"] < .01, "(b) lone ball, %s: energy strays by %.5f of push + warmth + freed (%.5f of the push's energy alone); settled %.3f, half settled at %.1f Gyr, calm %.3f, broken touches a charge %.2f; wall %.3f of the push, warmth %.2f, of it from settling %.3f; stayed because at rest %.2e, paid %.2e, could not pay %.2e" % (k[5:].replace("|", " "), o["stray"], o["stray2"], o["settled"], o["half"], o["calm"], o["nbrk"], o["wall"], o["warm"], o["setw"], o["nstay"], o["npaid"], o["npoor"]))
    for k in J[11:15]: o = R[k][0]; ok(abs(o["worst"]) < .05, "(c) settled halo on the law, %s Msun: worst miss in 5 Gyr %+.4f dex at %.1f of %.0f kpc after %.1f Gyr; mean of the last Gyr at most %.4f" % (k[5:].replace("|", " "), o["worst"], o["at"], o["R"], o["when"], o["last"]))
    for k in J[15:]: o = R[k][0]; ok(max(o["share"][:7]) > .10 and min(o["share"][:7]) == 1., "(d) SABOTAGE, nobody settles, %s 6.6e10 Msun history 3: share %s: refused" % (k[4:], " ".join("%.3f" % v for v in o["share"][:7])))
    LG.append("seconds: " + ", ".join("%s %.0f" % (k, R[k][1]) for k in J)); LG.append("ALL PASS" if not bad else "%d FAILED" % bad); print("\n".join(LG[-2:])); open(HERE + "/grh3b_check.out", "w").write("\n".join(LG + [END]) + "\n"); sys.exit(1 if bad else 0)
