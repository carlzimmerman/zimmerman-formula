"""KNP1 known answers (FROZEN_CRITERIA.md section 4).  python3 -W ignore -B knp1_check.py N -> knp1_check.out   |   MUTATE -> knp1_MUTATE.out, exit 1: threshold not a share of a0(t); rate rising with H; area law at a fixed rate
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import time, json; from concurrent.futures import ProcessPoolExecutor; from scipy.optimize import brentq
from knp1_lib import *; import gwp14_check as K14; HERE = os.path.dirname(os.path.abspath(__file__)); LG = []; bad = 0; S1 = 150.; MEAN = 4 * S1 / math.sqrt(math.pi)  # mean speed against each other of a gas with S1 in each direction
def ok(c, s):
    global bad; bad += not c; s = ("PASS " if c else "FAIL ") + s; print(s, flush=True); LG.append(s); return c
def push(D, e, d0=D0N, eps=.003):
    """the formula, solved apart: a flux D and a push in units of today's a0, a0(t) = e, threshold a share d0 of a0(t)"""
    d = D / e; f = lambda E: max(d0, E / (1 + E)) + eps * E - d; return 0. if d <= d0 else e * brentq(f, 0, 1e6, xtol=1e-14, rtol=1e-14)
def pushes(muta=0):
    use(True); law(NEWK[1], dict(LAWS["C"]("canonical"), muta=muta)); law(NEWK[0], dict(LAWS["C"]("canonical"), muta=muta)); g = np.random.default_rng(3); w = [0., 0.]; z = C.c_double()
    for _ in range(4000):
        e, D = 10 ** g.uniform(0, 1.6), 10 ** g.uniform(-2.5, 1.9); p = push(D, e); a = NEWK[1].push_of(D, D0N * e, .003, C.byref(z)), NEWK[0].epush_at(D, D0N * e, D0N, .003)
        for j in (0, 1): w[j] = max(w[j], abs(a[j] - p) / max(p, 1e-3))
    return w
def balance():
    use(True); law(NEWK[1], LAWS["C"]("canonical")); z = C.c_double(); w = 0.; n = 0
    for f in FT:
        for e in (1., 1.8, 3., 6.):
            for M in (1e9, 1e11):
                for r in np.geomspace(2, 300, 40):
                    g = Q.gb(M, r); a = e * Q.A0[f]; tot = a * Q.law(g / a); D = (tot - g) / Q.A0[f]
                    if tot / a > 1.5 or D / e < D0N * 1.05: continue
                    w = max(w, abs(Q.A0[f] * NEWK[1].push_of(D, D0N * e, .003, C.byref(z)) / tot - 1)); n += 1
    return w, n
def gas(which, e=1., seeds=200, **o):
    """GWP14's gas at rest in one place, with this lane's laws"""
    new = which != "A" or bool(o); N = use(new); f = "canonical"; k = AREA[f]; L_ = dict(LAWS[which](f)); L_.update(o); K14.NEW = N; K14.law = lambda x, _: (law(x, L_), put(x, EAH=e) if x in NEWK else None); q = L_["graze"]; z = [K14.gas(seed=i, k=k, q=q, s=S1) for i in range(seeds)]; m = {j: float(np.mean([y[j] for y in z])) for j in z[0]}
    return m["soft"] / (m["cc"] * MEAN / 200) if L_.get("pow", 1.) < .5 else m["soft"] / (m["cc"] * L_["k"] / k / q), abs(-m["dE"] / m["heat"] - 1)
def stored(k):
    if k == "gal": a, z = json.load(open(BIG14 + "/gal/canonical_1e+09_3_main.json")), galaxy("canonical", 1e9, 3, k=75., wb=900., graze=.15, newlib=1); return max(abs(p - q) for p, q in zip(a["d"], z["d"]))
    a, z = cluster("group1", "canonical", .4, k=75., wb=900., graze=.15, newlib=(strict14(), P4.NEW[1]) if k == "cl14" else 1), json.load(open(BIG14 + "/cl/canonical_group1_0.4_main.json")); return a["q"], z["q"]
def one(k): t = time.time(); return dict(gal=lambda: stored("gal"), cl=lambda: stored("cl"), cl14=lambda: stored("cl14"), push=pushes, bal=balance, dA=lambda: gas("A"), dC=lambda: gas("C"), e2=lambda: (gas("B")[0], gas("B", e=2.)[0]), e2C=lambda: (gas("C")[0], gas("C", e=2.)[0]))[k](), time.time() - t
if __name__ == "__main__":
    if sys.argv[1] == "MUTATE":
        w = pushes(1); ok(max(w) < 1e-9, "SABOTAGE, the threshold is not taken as a share of a0(t): push against its formula, worst %.1e and %.1e (1e-9 allowed)" % tuple(w))
        a, b = gas("B", bfol=-1.)[0], gas("B", e=2., bfol=-1.)[0]; ok(abs(b / a / .5 - 1) < .03, "SABOTAGE, the rate rises with H: at twice the expansion %.3f of the meetings (0.500 within 3 per cent)" % (b / a))
        use(False); L0 = LAWS["A"]; LAWS["A"] = lambda f: dict(L0(f), pow=1.); K0 = gas("A")[0] * AREA["canonical"] / AREA["canonical"]; r = K0 * 200 / MEAN; ok(abs(r - 1) < .03, "SABOTAGE, the area law run at a fixed rate: meetings over density x area x mean speed %.3f (within 3 per cent)" % r)
        s = "all three refused, exit 1" if bad == 3 else "NOT REFUSED"; print(s); open(HERE + "/knp1_MUTATE.out", "w").write("\n".join(LG + [s, END]) + "\n"); sys.exit(1 if bad == 3 else 0)
    J = ["cl", "cl14", "gal", "push", "bal", "dA", "dC", "e2", "e2C"]
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: R = dict(zip(J, ex.map(one, J)))
    g = lambda k: R[k][0]
    ok(g("gal") < 1e-9, "(a) switches off, GWP14's stored galaxy of 1e9 Msun comes back: worst %.1e dex (1e-9 allowed)" % g("gal")); dif = lambda a, b: max(abs(p / q - 1) for p, q in zip(a, b)); ok(dif(g("cl")[0], g("cl14")[0]) < 1e-9, "(a) switches off, a group (gas alone, history 0.4) against GWP14's own cluster program word for word, both in strict arithmetic: worst %.1e (1e-9 allowed)" % dif(g("cl")[0], g("cl14")[0])); LG.append("     GWP14's stored run of this group, in fast arithmetic, against its own program in strict arithmetic: off by up to %.1e, by rounding alone (departure D1)" % dif(g("cl14")[1], g("cl14")[0])); print(LG[-1])
    ok(max(g("push")) < 1e-9, "(b) push with a0(t), 4000 random fluxes and epochs, against the formula solved apart: galaxy program %.1e, cluster program %.1e (1e-9 allowed)" % tuple(g("push")))
    ok(g("bal")[0] < .02, "(c) calm charge laid out by the law of a0(t), a0 up to 6 times today's: push over pull off by %.4f at most, %d places (0.02 allowed)" % g("bal"))
    for k, t in (("dA", "A, GWP14's own program"), ("dC", "C, this lane's program")): ok(abs(g(k)[0] - 1) < .03, "(d) gas at rest, %s: meetings over density x area x mean speed against each other: %.4f (within 3 per cent)" % (t, g(k)[0])); ok(g(k)[1] < 1e-6, "(f) full stops, %s: motion lost over warmth gained off by %.1e (1e-6 allowed)" % (t, g(k)[1]))
    for k, t in (("e2", "B"), ("e2C", "C")): a, b = g(k); ok(abs(b / a / .5 - 1) < .03, "(e) %s at twice the expansion: %.4f of the meetings (0.5 within 3 per cent); at today's %.4f of the textbook number" % (t, b / a, a))
    LG.append("seconds: " + ", ".join("%s %.0f" % (k, R[k][1]) for k in J)); LG.append("ALL PASS" if not bad else "%d FAILED" % bad); print("\n".join(LG[-2:])); open(HERE + "/knp1_check.out", "w").write("\n".join(LG + [END]) + "\n"); sys.exit(1 if bad else 0)
