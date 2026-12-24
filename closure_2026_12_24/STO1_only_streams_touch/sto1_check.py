"""STO1 known answers (FROZEN_CRITERIA.md section 3).  python3 -W ignore -B sto1_check.py N -> sto1_check.out
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import json, time; from concurrent.futures import ProcessPoolExecutor
from sto1_lib import *; HERE = os.path.dirname(os.path.abspath(__file__)); LG = []; bad = 0
def ok(c, s):
    global bad; bad += not c; s = ("PASS " if c else "FAIL ") + s; print(s, flush=True); LG.append(s)
def box(a):
    """a gas in one place, K q = 100 at 200 km/s, q 0.2. Each charge has a random speed s in one direction, or (share rest) none at all, or (stream) this one speed, all alike. line: slower than this is at rest, km/s. Gives touches and breakings, in charge"""
    n, s, rest, stream, line, wb, odds, seed = a; x = NEW[1]; g = np.random.default_rng(seed); b = int(math.log(100 / .02) / math.log(1.1)); lo, hi = .02 * 1.1 ** b, .02 * 1.1 ** (b + 1); r = g.uniform(lo ** 3, hi ** 3, n) ** (1 / 3); m = np.full(n, 1e7); vol = 4 / 3 * math.pi * (hi ** 3 - lo ** 3); q = np.arange(n) < rest * n
    v, l2 = (np.full(n, float(stream)), np.zeros(n)) if stream else (g.normal(0, s, n), r * r * s * s * -2 * np.log(1 - g.random(n))); v[q] = 0; l2[q] = 0; cf, Y = np.ones(n), np.zeros(n); law(x, dict(k=100., wb=wb, graze=.2, still=1.)); put(x, VF2=line ** 2); x.books_reset(C.c_ulonglong(seed)); p = lambda z: z.ctypes.data_as(C.POINTER(C.c_double))
    x.box.argtypes = [C.c_int] + [C.POINTER(C.c_double)] * 6 + [C.c_double, C.c_long]; x.box.restype = None; x.box(n, p(r), p(v), p(l2), p(m), p(cf), p(Y), odds / (100. * CM2G * 200 * m.sum() / vol), 1); return num(x, "NSOFT") / m.sum(), num(x, "NBRK") / m.sum(), float((m * (1 - cf))[q].sum() / m.sum())
def one(k):
    t = time.time()
    if k[0] == "gal": z = galaxy("canonical", 1e9, 3, still=0.); d = json.load(open(BIG14 + "/gal/canonical_1e+09_3_main.json")); o = max(abs(p - q) for p, q in zip(z["d"], d["d"]))
    elif k[0] == "grp": z = cluster("group1", "canonical", .4, still=0.); d = json.load(open(BIG14 + "/cl/canonical_group1_0.4_main.json")); o = max(abs(p / q - 1) for p, q in zip(z["q"], d["q"]))
    else: o = tuple(np.mean([box((*k[1:], i)) for i in range(400)], axis=0))
    return o, time.time() - t
if __name__ == "__main__":
    J = dict(gal=("gal",), grp=("grp",), slow=("box", 4000, 150., 0., 0., 1e5, 1e9, .03), free=("box", 4000, 150., 0., 0., 0., 1e9, .03), half=("box", 4000, 150., .5, 0., 1., 1e9, .03), old=("box", 4000, 0., .5, 1000., 0., 450., .006), new=("box", 4000, 0., .5, 1000., 30., 450., .006))
    with ProcessPoolExecutor(int(sys.argv[1])) as ex: R = dict(zip(J, ex.map(one, J.values())))
    g = lambda k: R[k][0]
    ok(g("gal") == 0, "(1) clause off, a stored run of GWP14 comes back: galaxy of 1e9 Msun, history 3, canonical: largest difference %.1e dex (0 needed)" % g("gal")); ok(g("grp") < 1e-9, "    group 1, history 0.4, canonical: largest difference %.1e of the pull (1e-9 allowed)" % g("grp"))
    ok(g("slow")[0] == 0 and g("slow")[1] == 0, "(2) a gas in which all is slower than the line: touches %.4f (0 needed)" % g("slow")[0]); a = g("free")[0] / (.5 * .03 / .2); ok(abs(a - 1) < .03, "    the same gas, no line: touches over the textbook number %.4f (within 0.03)" % a)
    a = g("half")[0] / (.5 * .03 / .2 / 4); ok(abs(a - 1) < .03, "    half of it at rest: touches over the number for the moving half alone %.4f (within 0.03)" % a)
    a, b = g("new")[1] / (.25 * .006 / .2), g("old")[1] / (.25 * .006 / .2); ok(abs(a - 1) < .03 and abs(b - 1) < .03, "(3) half at rest, struck by the other half at 1000 km/s, w_b 450: breakings over the textbook number %.4f with the clause, %.4f without (within 0.03); charge at rest that broke %.5f and %.5f of all" % (a, b, g("new")[2], g("old")[2])); ok(abs(g("new")[2] / g("old")[2] - 1) < .03, "    charge at rest breaks at the old rate: ratio %.4f (within 0.03)" % (g("new")[2] / g("old")[2]))
    LG.append("seconds: " + ", ".join("%s %.0f" % (k, R[k][1]) for k in J)); LG.append("ALL PASS" if not bad else "%d FAILED" % bad); print("\n".join(LG[-2:])); open(HERE + "/sto1_check.out", "w").write("\n".join(LG + [END]) + "\n"); sys.exit(1 if bad else 0)
