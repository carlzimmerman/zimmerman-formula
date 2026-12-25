"""SZE1 known answers (FROZEN_CRITERIA.md section 4).  python3 -W ignore -B sze1_check.py N -> sze1_check.out   |   MUTATE -> sze1_MUTATE.out, exit 1: the price is asked and not taken from the motion
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math; from concurrent.futures import ProcessPoolExecutor
from sze1_lib import *; HERE = os.path.dirname(os.path.abspath(__file__)); LG = []; bad = 0; GA = Q.G * 9.3603e-11 * 3.0857e19 / 1e6
def ok(c, s):
    global bad; bad += not c; s = ("PASS " if c else "FAIL ") + s; print(s, flush=True); LG.append(s)
def gas(seed, bel=1., need=450., wb=300., y=2e4, s=150., q=.15, odds=.006, n=4000, take=1.):
    """a gas at rest in one place, random speed s in one direction; N is held where two that belong can pay from `need` km/s on"""
    x = NEW[1]; g = np.random.default_rng(seed); b = int(math.log(100 / .02) / math.log(1.1)); lo, hi = .02 * 1.1 ** b, .02 * 1.1 ** (b + 1); r = g.uniform(lo ** 3, hi ** 3, n) ** (1 / 3); m = np.full(n, 1e7); vol = 4 / 3 * math.pi * (hi ** 3 - lo ** 3); v = g.normal(0, s, n); l2 = r * r * s * s * -2 * np.log(1 - g.random(n)); cf = np.ones(n)
    c = need ** 2 / 8 + y; law(x, dict(k=75., wb=wb, graze=q, alpha=3., nfix=(c / 3) ** 2 / GA, take=take)); x.state_reset(); put(x, GA0=GA, BOXB=bel); x.books_reset(C.c_ulonglong(seed)); ptr = lambda a: a.ctypes.data_as(C.POINTER(C.c_double)); h = odds / (75. * CM2G * 200. * m.sum() / vol); E = lambda: .5 * (m * (v * v + l2 / r ** 2)).sum(); e0, p0 = E(), (m * v).sum()
    x.box.argtypes = [C.c_int] + [C.POINTER(C.c_double)] * 6 + [C.c_double, C.c_long]; x.box.restype = None; x.box(n, ptr(r), ptr(v), ptr(l2), ptr(m), ptr(cf), ptr(np.full(n, y)), h, 1); k = lambda a: num(x, a)
    return dict(soft=k("NSOFT"), brk=k("NBRK"), heat=k("HEAT"), gain=k("GAIN"), cost=k("COST"), paid=k("PAIDM"), dE=e0 - E(), dp=abs((m * v).sum() - p0) / (m.sum() * s), broke=(m * (1 - cf)).sum())
def one(k):
    if k == "a0": return cluster("xcop", "canonical", .25, **LAW, alpha=0.)
    if k == "inf": return cluster("xcop", "canonical", .25, **LAW, alpha=1e6, reading=0.)
    z = [gas(i, **dict(all={}, none=dict(bel=0.), mutate=dict(take=0.))[k]) for i in range(2000)]; o = {q: float(np.mean([a[q] for a in z])) for q in z[0]}; o["dp"] = max(a["dp"] for a in z); return o
LAW = dict(k=75., wb=900., graze=.15); fast = lambda w, s=150.: math.erfc(w / 2 / s) + 2 * (w / 2 / s) * math.exp(-(w / 2 / s) ** 2) / math.sqrt(math.pi)
if __name__ == "__main__":
    if sys.argv[1] == "MUTATE":
        a = one("mutate"); f = (a["dE"] + a["gain"]) / (a["heat"] + a["cost"]); ok(abs(f - 1) < 1e-6, "SABOTAGE, the price is asked and not taken: (motion lost + energy of the push) over (warmth + price of leaving) %.6f (within 1e-6)" % f); s = "refused, exit 1" if bad == 1 else "NOT REFUSED"; print(s); open(HERE + "/sze1_MUTATE.out", "w").write("\n".join(LG + [s, END]) + "\n"); sys.exit(1 if bad == 1 else 0)
    J = ["a0", "inf", "all", "none"]
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: R = dict(zip(J, ex.map(one, J)))
    d = json.load(open(BIG14 + "/cl/canonical_xcop_0.25_main.json")); a = R["a0"]; ok(a["q"] == d["q"] and a["free"] == d["free"] and a["K"] == d["K"], "1. alpha 0: GWP14's voting run comes back in every stored digit (X-COP-like, canonical, history 0.25)")
    d = json.load(open(BIG14 + "/cl/canonical_xcop_0.25_nobreak.json")); a = R["inf"]; w = [math.log10(a["q"][j] / d["q"][j]) for j in (1, 4)]; ok(max(map(abs, w)) < .02, "2. alpha 1e6, reading A: GWP14's run with no breaking: %+.4f, %+.4f dex at 100 and 300 kpc (within 0.02); free inside 700 kpc %.4f" % (*w, a["free"][-1]))
    for k, w, tx in (("all", 450., "3. a gas in which all belong, N held: two can pay from 450 km/s on, w_b 300"), ("none", 300., "4. the same gas, nobody belongs, w_b 300")):
        a = R[k]; sh = a["brk"] / (a["brk"] + a["soft"]); ok(abs(sh / fast(w) - 1) < .03, "%s: share that breaks %.4f, textbook %.4f (within 0.03)" % (tx, sh, fast(w))); f = (a["dE"] + a["gain"]) / (a["heat"] + a["cost"]); ok(abs(f - 1) < 1e-6 and a["dp"] < 1e-12, "   (motion lost + energy of the push) over (warmth + price of leaving) %.7f (within 1e-6); momentum changed by %.0e; price taken from the motion %.3e of the motion lost" % (f, a["dp"], a["paid"] / a["dE"]))
    LG.append("ALL PASS" if not bad else "%d FAILED" % bad); print(LG[-1]); open(HERE + "/sze1_check.out", "w").write("\n".join(LG + [END]) + "\n"); sys.exit(1 if bad else 0)
