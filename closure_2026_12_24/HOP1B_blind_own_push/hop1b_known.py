"""HOP1B, part A: known answers of FROZEN_CRITERIA.md section 6 a, b, c, a gas at rest, and the sabotage. python3 -B hop1b_known.py [sabotage]. Information only; adopts nothing."""
import json, sys; from multiprocessing import Pool; from hop1b_lib import *
L, ok = [], [True]
def say(s, good=None):
    if good is not None: ok[0] &= bool(good); s = ("pass  " if good else "FAIL  ") + s
    L.append(s); print(s, flush=True)
def ball(s, foot="canonical", n=6000, sab=0., cdt=.2, half=0., seed=1, T=12.):
    rs = np.random.default_rng(seed); Mt = 1e12; m = np.full(n, Mt / n); R = 250 * ((np.arange(n) + .5) / n) ** (1 / 3); sg = np.sqrt(.12 * Q.G * Mt / 250); v = sg * rs.standard_normal(n); L2 = R ** 2 * sg ** 2 * (rs.standard_normal(n) ** 2 + rs.standard_normal(n) ** 2)
    mk = (rs.random(n) >= s).astype(np.int32); W = np.zeros(n); tr = np.ones(n, np.int32); p = par(foot, nopay=sab, cdt=cdt, half=half); X_.start(seed); E = []; o = np.zeros(4); f0 = (mk == 0).mean()
    for k in range(int(T * 4) + 1):
        if k: X_.run(C.byref(p), (k - 1) * .25 / TU, k * .25 / TU, n, R, v, m, mk, L2, W, tr)
        X_.books(C.byref(p), k * .25 / TU, n, R, v, m, mk, L2, W, o); E.append(o.copy())
    E = np.array(E); t = E.sum(1); return dict(s=s, stray=float(np.abs(t - t[0]).max() / max(E[:, 2].max(), E[:, 3].max())), field=float(E[-1, 2]), warmth=float(E[-1, 3]), paid=num("paid"), went=float(f0 - (mk == 0).mean()), strangers=float(f0), neg=float(-(m * np.minimum(W, 0)).sum() / max(num("paid"), 1e-9)), least=float(-num("minw") * m[0] / max(num("paid"), 1e-9)), touch=num("ntouch") * 2 / n, free=float((mk == 2).mean()))
def gas():
    n = 4000; rs = np.random.default_rng(3); r = 10.; R = np.full(n, r); m = np.full(n, 1e6); sg = 300.; v = sg * rs.standard_normal(n); L2 = r * r * sg ** 2 * (rs.standard_normal(n) ** 2 + rs.standard_normal(n) ** 2); mk = np.ones(n, np.int32); W = np.zeros(n); tr = np.ones(n, np.int32); p = par("canonical", q=1e-6, wb=900.); X_.start(3); c = np.zeros(3)
    H = .04879016416943201 / FINE; k = int(np.log(r / .015) / H); out = []  # the place holds two edges; both shifts are used in turn
    V = np.mean([4 * np.pi / 3 * .015 ** 3 * (np.exp(3 * H * (2 * b + 2 - o)) - np.exp(3 * H * (2 * b - o))) for o in (0, 1) for b in ((k + o) // 2,)]); h = 4e-6; st = 2000; X_.box(n, R, v, L2, m, mk, W, tr, C.byref(p), h, st, c); exp = n * 1e6 / V * p.KX * 200 * h * st; from math import erfc, exp as ex, sqrt, pi
    x = 900 / 2 / sg; Z = 1 - erfc(x) - 2 * x * ex(-x * x) / sqrt(pi); slow, brk = 2 * c[0] / n, c[1] / m[0] / n; B = exp * (1 - Z)  # calm charge breaks on all charge, so exp(-B) of it is still calm; touches need two calm ones
    sl = exp * Z * (1 - ex(-2 * B)) / (2 * B); say("gas at rest: touches per charge %.4f, textbook %.4f; broken share %.4f, textbook %.4f" % (slow, sl, brk, 1 - ex(-B)), abs(slow / sl - 1) < .03 and abs(brk / (1 - ex(-B)) - 1) < .1)
def ba(a): return (*a, ball(*a, cdt=.2 if a[0] < .8 else .05, T=12. if a[0] < .8 else 5.))  # nine tenths strangers fall into a small fast core: a finer step, and 5 Gyr
def ga(a): f, i = a; R = Q.edge(1e11, f, .08); xr = np.append(np.geomspace(2, R / 2, 10), R); return a, xr, galaxy(f, 1e11, 20., i, s=0., extra=xr)
if __name__ == "__main__":
    if sys.argv[1:] == ["sabotage"]:
        b = ball(.5, sab=1.); say("(b) sabotage, going over is not paid for: books stray by %.4f (0.01 allowed), %.2f of the ball went over" % (b["stray"], b["went"]), b["stray"] < .01); open(HERE + "/hop1b_known_SABOTAGE.out", "w").write("\n".join(L + ["NOT REFUSED" if ok[0] else "refused"]) + "\n"); print("NOT REFUSED" if ok[0] else "refused"); sys.exit(0 if ok[0] else 1)
    gas()
    with Pool(4) as p: Z = p.map(ba, [(s, f) for s in (.5, .9) for f in Q.A0])
    if 1:
        for s, f, b in Z: say("(b) lone ball, strangers %.1f, %s: books stray by %.4f of the largest field energy or warmth; paid for going over %.2f of the warmth left at the end; %.2f went over, %.2f broke; touches per charge %.0f" % (s, f, b["stray"], b["paid"] / b["warmth"], b["went"], b["free"], b["touch"]), b["stray"] < .01); say("(c) the same: purses below zero add up to %.1e of what was paid, the lowest one %.1e" % (b["neg"], b["least"]), b["neg"] < .01 and b["least"] < .01)
    B = {}
    for l in open(BIG + "/../gwp14b/gal_vote.txt"):
        t = l.strip().split("|"); d = dict(x.split("=", 1) for x in t[4].split()[1:]) if t[2] == "1e11" else 0
        if d: B[t[1], int(t[3])] = np.array([float(x) for x in d["lm"].split(",")])
    with Pool(4) as p:
        for (f, i), xr, r in p.map(ga, [(f, i) for f in Q.A0 for i in (0, 1)]):
            g = json.load(open(BIG + "/../gwp14/gal/%s_1e+11_%d_main.json" % (f, i))); g = np.interp(np.log(xr), np.log(g["rr"]), g["d"]); e = np.array(r["dx"]) - B[f, i]; j = int(np.argmax(abs(e))); lim = np.where(abs(g - B[f, i]) > .01, .02, .01)
            say("(a) no strangers, 1e11 Msun, X 20, %s, history %d: against GWP14B's stored galaxy at its 11 radii at most %+.4f dex, at %.0f kpc (GWP14's own stands %+.4f from GWP14B's there); inside 0.01 at %d of 11" % (f, i, e[j], xr[j], (g - B[f, i])[j], (abs(e) < .01).sum()), (abs(e) <= lim).all())
    say("ALL PASS" if ok[0] else "FAULT"); open(HERE + "/hop1b_known.out", "w").write("\n".join(L) + "\n"); sys.exit(0 if ok[0] else 1)
