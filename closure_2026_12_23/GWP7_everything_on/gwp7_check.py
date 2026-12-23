"""GWP7 known answers (section 4).  python3 -W ignore -B gwp7_check.py N -> gwp7_check.out   |   MUTATE -> gwp7_MUTATE.out, exit 1: thrown shells get twice what the pool pays
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import time; from concurrent.futures import ProcessPoolExecutor
from gwp7_lib import *; import gwp6_check as C6; LG = []; bad = 0
def ok(c, s):
    global bad; bad += not c; s = ("PASS " if c else "FAIL ") + s; print(s, flush=True); LG.append(s)
def ball(sc=100., pay=1., tau=2., T_=5., n=3000, Mc=1e11, M=1e10, h=5., seed=7, stp=6., cdt=.1):
    """GWP6's lone ball that crosses the band, now with the loss and the exchange on. Motion, gravity, field energy on the nodes and pools, every 0.1 Gyr"""
    HB = math.log(1 + h / 100); m = np.full(n, Mc / n); q = np.cumsum(m); R = 150. * ((q - .5 * m) / Mc) ** (1 / 3); s = Q.Run("canonical", M, R, m, lambda t: 1., lambda t: 1., y0=.08, v=np.zeros(n), streams=True, j=.35, tab=(0., 20. / Q.TU), cdt=cdt * fine(h)); s.p.Ec, s.p.sc, s.p.form = 1e30, sc, 1
    x = use(NEW)[1]; s.L2 = .02 * Q.G * (q + M) * s.R; s.met, s.gone = np.zeros(n), np.zeros(1); put(x, QZ=0., BAND=1., STP=stp / fine(h), HN=HB); start(x, 1., seed, pay); o = []
    for t in np.arange(0, T_ + 1e-9, .1):
        x.slow(C.byref(s.p), t / Q.TU, (t + 1e-7) / Q.TU, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, tau / Q.TU, .05, s.met, s.gone); N = x.node_count(); S = np.ctypeslib.as_array(x.node_calm(), (N,)).copy(); k = np.argsort(s.R, kind="stable"); r, v, l, q = s.R[k], s.v[k], s.L2[k], np.cumsum(s.m[k])
        K = .5 * (s.m[k] * (v * v + l / (r * r))).sum(); U = -(Q.G * s.m[k] * ((q - .5 * s.m[k]) / r + M / (r + s.p.ah))).sum(); W = C6.field(.01 * np.exp(HB * np.arange(N)), np.maximum(np.cumsum(S), 1e-300), s.p.a0, s.D0, s.p.eps); b = books(x); o.append([t, K, U, W, b["lost"], b["pool"], float(S.sum() / Mc)])
        if t < T_ - 1e-9: x.slow(C.byref(s.p), (t + 1e-7) / Q.TU, (t + .1) / Q.TU, s.R, s.v, s.m, s.reg, s.TD, s.Tw, s.E, s.L2, s.j, tau / Q.TU, .05, s.met, s.gone)
    o = np.array(o); H = o[:, 1:4].sum(1) + o[:, 5]; return dict(drift=float(np.abs(H - H[0]).max()), W=float(o[:, 3].max()), lost=float(o[-1, 4]), calm=float(o[:, 6].min()), th=int((np.ctypeslib.as_array(x.th_now(), (n,)) > 0).sum()), H=(H - H[0]).tolist())
OWN = 1 / math.sqrt(2)
def one(k):
    t = time.time()
    if k == "off": o = galaxy("canonical", 1e9, 3, OWN, vtf=1e6, sc=SC["OWN", "canonical"])["d"]
    if k == "six": W4.NEW = N6; L.CL, L.GA = N6; o = W6.galaxy("canonical", 1e9, 3)["d"]
    if k == "calm": o = galaxy("alt", 1e10, 5, OWN, vtf=300 / (math.sqrt(3) * 1e7), sc=1e7)["d"]
    if k == "five": W4.NEW = N5; L.CL, L.GA = N5; W4.SC["OWN", "alt"] = 1e7; o = W5.galaxy("alt", 1e10, 5, vtf=300 / (math.sqrt(3) * 1e7))["d"]
    if k in BALL: o = ball(**BALL[k])
    return o, time.time() - t
BALL = dict(band=dict(), calm2=dict(sc=200.), band3=dict(h=3.), twice=dict(pay=.5))
def books_(o, tx): ok(o["drift"] < .02 * (o["W"] + o["lost"]), "%s: motion, gravity, field energy and pools together stray by %.4f of the largest field energy plus what was handed over (0.02 allowed); %d of 3000 shells thrown, at the worst time %.0f per cent of the charge is calm" % (tx, o["drift"] / (o["W"] + o["lost"]), o["th"], 100 * o["calm"]))
if __name__ == "__main__":
    if sys.argv[1:] == ["MUTATE"]:
        books_(one("twice")[0], "SABOTAGE, thrown shells get twice what the pool pays"); s = "refused, exit 1" if bad else "NOT REFUSED"; print(s); open(HERE + "/gwp7_MUTATE.out", "w").write("\n".join(LG + [s, END]) + "\n"); sys.exit(1 if bad else 0)
    J = ["off", "six", "calm", "five", "band", "calm2", "band3"]
    with ProcessPoolExecutor(int(sys.argv[1]) if sys.argv[1:] else 7) as ex: R = dict(zip(J, ex.map(one, J)))
    d = np.abs(np.array(R["off"][0]) - np.array(R["six"][0])).max(); ok(d == 0, "(a) exchange off, galaxy, canonical, 1e9 Msun: against GWP6's program, largest difference %.1e dex (0 asked)" % d)
    d = np.abs(np.array(R["calm"][0]) - np.array(R["five"][0])).max(); ok(d < .02, "(a) switch at 1e7 km/s, exchange on (thrown at 300 km/s), galaxy, alt, 1e10 Msun: against GWP5's program, largest difference %.4f dex (0.02 allowed)" % d)
    books_(R["band"][0], "(b) a lone ball crosses the band, loss and exchange on"); books_(R["band3"][0], "    the same, nodes 3 per cent apart"); books_(R["calm2"][0], "    the same, switch twice as high")
    LG.append("seconds: " + ", ".join("%s %.0f" % (k, R[k][1]) for k in J)); LG.append("ALL PASS" if not bad else "%d FAILED" % bad); print("\n".join(LG[-2:])); open(HERE + "/gwp7_check.out", "w").write("\n".join(LG + [END]) + "\n"); sys.exit(1 if bad else 0)
