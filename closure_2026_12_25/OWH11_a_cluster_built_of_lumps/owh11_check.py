"""OWH11 known answers (FROZEN_CRITERIA.md, section 4).  python3 -W ignore -B owh11_check.py N -> owh11_check.out   |   MUTATE -> owh11_MUTATE.out, exit 1: the price is asked and not taken from the motion
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; alpha by hand; footings never pooled."""
import json
import math
from concurrent.futures import ProcessPoolExecutor
from owh11_lib import *
LG, bad = [], 0
END = "OWH11; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"
LAW = dict(k=75., wb=900., graze=.15)
Y, S0, WB = 2e4, 150., 300.
PR = 450. ** 2 / 4 + 2 * Y  # against a loose bit from 450 km/s on
W2 = 2 * math.sqrt(2 * PR - 2 * Y)
fast = lambda w, s=S0: math.erfc(w / 2 / s) + 2 * (w / 2 / s) * math.exp(-(w / 2 / s) ** 2) / math.sqrt(math.pi)


def ok(c, s):
    global bad
    bad += not c
    LG.append(("PASS " if c else "FAIL ") + s)
    print(LG[-1], flush=True)


def gas(seed, take=1., q=.15, odds=.006, n=4000):
    """SZE1's gas at rest in one place, nobody belongs, every other bit with the price PR"""
    x = NEW[1]
    g = np.random.default_rng(seed)
    b = int(math.log(100 / .02) / math.log(1.1))
    lo, hi = .02 * 1.1 ** b, .02 * 1.1 ** (b + 1)
    r, m, vol = g.uniform(lo ** 3, hi ** 3, n) ** (1 / 3), np.full(n, 1e7), 4 / 3 * math.pi * (hi ** 3 - lo ** 3)
    v, l2, cf = g.normal(0, S0, n), r * r * S0 * S0 * -2 * np.log(1 - g.random(n)), np.ones(n)
    law(x, dict(k=75., wb=WB, graze=q, alpha=3., nfix=1e12, take=take))
    x.state_reset()
    put(x, GA0=GA["canonical"], BOXB=0.)
    give(x, np.arange(n) % 2 * PR)
    x.books_reset(C.c_ulonglong(seed))
    ptr = lambda a: a.ctypes.data_as(C.POINTER(C.c_double))
    h = odds / (75. * CM2G * 200. * m.sum() / vol)
    E_ = lambda: .5 * (m * (v * v + l2 / r ** 2)).sum()
    e0, p0 = E_(), (m * v).sum()
    x.box.argtypes = [C.c_int] + [C.POINTER(C.c_double)] * 6 + [C.c_double, C.c_long]
    x.box.restype = None
    x.box(n, ptr(r), ptr(v), ptr(l2), ptr(m), ptr(cf), ptr(np.full(n, Y)), h, 1)
    k = lambda a: num(x, a)
    return dict(soft=k("NSOFT"), brk=k("NBRK"), heat=k("HEAT"), gain=k("GAIN"), cost=k("COST"), paid=k("PAIDM"), dE=e0 - E_(), dp=abs((m * v).sum() - p0) / (m.sum() * S0))


def job(k):
    if k == "zero":
        return lumpy("xcop", "canonical", .25, **LAW)
    if k == "zero2":
        return lumpy("group1", "alt", .4, **LAW)
    if k == "inf":
        return lumpy("xcop", "canonical", .25, p=np.full(NSHELL, 1e12), **LAW, alpha=1e6)
    z = [gas(i, take=0. if k == "mutate" else 1.) for i in range(2000)]
    o = {q: float(np.mean([a[q] for a in z])) for q in z[0]}
    o["dp"] = max(a["dp"] for a in z)
    return o


if __name__ == "__main__":
    if sys.argv[1] == "MUTATE":
        a = job("mutate")
        f = (a["dE"] + a["gain"]) / (a["heat"] + a["cost"])
        ok(abs(f - 1) < 1e-6, "SABOTAGE, the price is asked and not taken: (motion lost + energy of the push) over (warmth + price of leaving) %.6f (within 1e-6)" % f)
        LG += ["refused, exit 1" if bad == 1 else "NOT REFUSED", END]
        print(LG[-2])
        open(MY + "/owh11_MUTATE.out", "w").write("\n".join(LG) + "\n")
        sys.exit(1 if bad == 1 else 0)
    J = ["zero", "zero2", "inf", "gas"]
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        R = dict(zip(J, ex.map(job, J)))
    same = lambda a, d: all(a[k] == d[k] for k in ("q", "free", "K"))
    OLD = T.ROOT + "/_external_data/"
    ok(same(R["zero"], json.load(open(OLD + "sze1/cl/canonical_xcop_0.25_main.json"))) and same(R["zero2"], json.load(open(OLD + "sze1/cl/alt_group1_0.4_main.json"))), "1. nobody in a galaxy's halo: SZE1's voting runs come back in every stored digit (X-COP-like, canonical, 0.25; first group, alt, 0.4)")
    ok(same(R["inf"], json.load(open(BIG14 + "/cl/canonical_xcop_0.25_nobreak.json"))), "2. all in halos with a price no bit can pay: GWP14's run without breaking comes back in every stored digit")
    a = R["gas"]
    sh, tx = a["brk"] / (a["brk"] + a["soft"]), .25 * fast(WB) + .5 * fast(450.) + .25 * fast(W2)
    f = (a["dE"] + a["gain"]) / (a["heat"] + a["cost"])
    ok(abs(sh / tx - 1) < .03, "3. a gas in which every other bit has a price (breaks from 300, 450 and %.0f km/s on for the three kinds of pairs): share that breaks %.4f, textbook %.4f (within 0.03)" % (W2, sh, tx))
    ok(abs(f - 1) < 1e-6 and a["dp"] < 1e-12, "   (motion lost + energy of the push) over (warmth + price of leaving) %.7f (within 1e-6); momentum changed by %.0e; price taken from the motion %.3e of the motion lost" % (f, a["dp"], a["paid"] / a["dE"]))
    for f_ in PA.FT:
        for k, z in (("xcop", 1.), ("group1", 0.)):
            s = share(k, z)
            p = prices(f_, s, z)
            u = (np.arange(2000) + .5) / 2000
            w = sum(W * np.mean(3 - np.interp(u, *PA.halo(M, PA.A[f_], z)[2:])) * np.sqrt(GA[f_] * PA.halo(M, PA.A[f_], z)[0]) for M, W in zip(MASS, WEIGHT))
            ok(abs((p > 0).mean() / s - 1) < .01 and abs(p[p > 0].mean() / w - 1) < .01, "4. the draw, %s, %s, halos of redshift %g: share %.4f (paper %.4f), mean price %.4e (km/s)^2 (paper %.4e), least speed against free charge %.0f km/s at the mean" % (f_, k, z, (p > 0).mean(), s, p[p > 0].mean(), w, 2 * math.sqrt(w)))
    LG.append("ALL PASS" if not bad else "%d FAILED" % bad)
    print(LG[-1])
    open(MY + "/owh11_check.out", "w").write("\n".join(LG + [END]) + "\n")
    sys.exit(1 if bad else 0)
