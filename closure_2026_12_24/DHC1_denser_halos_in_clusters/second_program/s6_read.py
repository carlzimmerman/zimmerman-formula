"""Step 6: the reading. Opens the dynamical masses and random speeds of the galaxies inside clusters."""
from forecast import *
import time

t0 = time.time()
KN = open(os.path.join(HERE, "s5_known.out")).read()
print("known answers:", [q for q in KN.splitlines() if "PASS" in q or "FAILED" in q][-1])
g = load(open_inside=True)
FC = Forecast()
lone, ins = np.where(g["lone"])[0], np.where(g["in"])[0]
sigs = g["S"]["sig"]
NB = 1000
base = Measure(g, lone, ins)
Y0 = base.expected()                                       # the lone fit's mass: used for the forecast everywhere


def fc(idx, sysidx, foot, kind, n=4, col=0, zone=None):
    L, R, z, _ = at_distance(g, idx, sysidx)
    y = design(L, R, g["col"][idx], g["n"][idx], g["q"][idx], z) @ base.b
    return FC.of(kind, foot, y, 10 ** R, sigs[sysidx], n, zone)[:, col]


main_word = {}


def report(name, d, e, n, sel, col=0, nn=4):
    out = []
    for f in A0:
        fm, fk = fc(ins[sel], g["sys"][ins[sel]], f, "main", nn, col).mean(), fc(ins[sel], g["sys"][ins[sel]], f, "kind", nn, col).mean()
        w, a, b, c = word(d, e, fm, fk)
        votes = np.hypot(e, SYS) < fm / 3
        if name == "main":
            main_word[f] = w
        flag = "" if name == "main" else (" votes" if votes else " no vote") + ("" if w == main_word[f] else "  OTHER WORD")
        out.append("%s: F %.3f / %.3f, below main %.1f, below kind %.1f, above zero %.1f errors -> %s%s" % (f, fm, fk, a, b, c, w, flag))
    print("%-34s Delta %+.4f +- %.4f (with stars %.4f)  n %d\n      %s\n      %s" % (name, d, e, np.hypot(e, SYS), n, out[0], out[1]), flush=True)


al = np.arange(len(ins))
v, n = base.value()
R, SG = g["R"][ins], sigs[g["sys"][ins]]
L = at_distance(g, ins, g["sys"][ins])[0]
half = L < np.median(L)
sels = [al, np.where(R < 0.3)[0], np.where(SG >= 700)[0], np.where(half)[0], np.where(~half)[0]]
E = base.error(NB, sel=sels)
print("lone %d, inside %d in %d clusters, spread of the lone fit %.4f" % (len(lone), len(ins), len(np.unique(base.cl)), base.s))
report("main", v, E[0], n, al)
r = base.yi - Y0
print("  middle value of the residuals %+.4f; plain mean %+.4f; left out %d; spread inside %.4f"
      % (np.nanmedian(r), np.nanmean(r), len(r) - n, np.nanstd(r[np.abs(r - v) < 3 * base.s])))


def refit(name, lk, ik, key="mfl", colour=True, own=False, col=0):
    lk = lk & np.isfinite(g[key][lone])
    ik = ik & np.isfinite(g[key][ins])
    m = Measure(g, lone[lk], ins[ik], key, colour, own)
    v, n = m.value()
    report(name, v, m.error(NB), n, np.where(ik)[0], col)
    return m


T, I = np.ones(len(lone), bool), np.ones(len(ins), bool)
refit("(a) quality 2 or better", g["Q"][lone] >= 2, g["Q"][ins] >= 2)
for k, nme in ((1, "(b) within 0.3 r200"), (2, "(c) sigma 700 or more")):
    v1, n1 = base.value(sels[k])
    report(nme, v1, E[k], n1, sels[k])
refit("(d) no colour in the fit", T, I, colour=False)

# (e) twenty nearest lone galaxies
F3 = lambda idx, s: np.c_[at_distance(g, idx, s)[0], at_distance(g, idx, s)[1], g["col"][idx]]
Al, Ai = F3(lone, None), F3(ins, g["sys"][ins])
nn = cKDTree(Al / Al.std(0)).query(Ai / Al.std(0), k=20)[1]


def near20(w=None, c=None):
    y = g["mfl"][lone][nn]
    ww = np.ones(y.shape) if w is None else w[nn]
    med = np.median(y, 1)[:, None]
    ww = ww * (np.abs(y - med) < 3 * base.s * 1.3)
    s = ww.sum(1)
    d = base.yi - (y * ww).sum(1) / np.where(s > 0, s, np.nan)
    return mean_clipped(d, base.s, c)


v1, n1 = near20()
rng = np.random.default_rng(8)
u, inv = np.unique(base.cl, return_inverse=True)
bt = [near20(np.bincount(rng.integers(0, len(lone), len(lone)), minlength=len(lone)).astype(float),
             np.bincount(rng.integers(0, len(u), len(u)), minlength=len(u)).astype(float)[inv])[0] for _ in range(NB)]
report("(e) 20 nearest lone galaxies", v1, np.nanstd(bt), n1, al)
refit("(f) JAM: stars and NFW halo", T, I, key="nfw")
refit("(f) JAM: free inner slope", T, I, key="free")
red = lambda idx: g["col"][idx] > 0.68 + 0.03 * (g["logL"][idx] - 10)
refit("(g) red galaxies only", red(lone), red(ins))
for k, nme in ((3, "(h) lighter half"), (4, "(h) heavier half")):
    v1, n1 = base.value(sels[k])
    report(nme, v1, E[k], n1, sels[k])
refit("(i) z above 0.03", g["z"][lone] > 0.03, g["S"]["z"][g["sys"][ins]] > 0.03)
refit("(j) own redshift as distance", T, I, own=True)
refit("(k) squared random speed", T, I, key="s2", col=1)
report("(l) stars of index 1.5", v, E[0], n, al, nn=1.5)

print("\nbeside, no vote")
ok = g["good"] & (g["sys"] >= 0) & ~g["bcg"] & np.isfinite(g["mfl"])
for a, b, z in ((0, .1, 0), (.1, .2, 1), (.2, .3, 2), (.3, .5, 3), (.5, .75, 4), (.75, 1, 5), (1, 1.5, None), (1.5, 2, None), (2, 3, None)):
    k = np.where(ok & (g["R"] >= a) & (g["R"] < b))[0]
    m = Measure(g, lone, k)
    v1, n1 = m.value()
    e = m.error(300)
    f = "" if z is None else "  forecast main with that ring's own rate: canonical %.3f alt %.3f" % tuple(fc(k, g["sys"][k], q, "main", zone=z).mean() for q in A0)
    print("clusters, %.2f to %.2f r200: Delta %+.4f +- %.4f  n %d%s" % (a, b, v1, e, n1, f))
ok = g["good"] & (g["asys"] >= 0) & ~g["abcg"] & np.isfinite(g["mfl"]) & (g["aR"] < 0.5)
for a, b in ((200, 300), (300, 400), (400, 500), (500, 700), (700, 2000)):
    s = np.where(g["asys"] >= 0, sigs[g["asys"]], 0)
    k = np.where(ok & (s >= a) & (s < b))[0]
    m = Measure(g, lone, k, sysidx=g["asys"][k])
    v1, n1 = m.value()
    e = m.error(300)
    f = [fc(k, g["asys"][k], q, "main").mean() for q in A0]
    print("systems of %4d to %4d km/s, inside 0.5 r200: Delta %+.4f +- %.4f  n %d  forecast main canonical %.3f alt %.3f" % (a, b, v1, e, n1, *f))
print("%.0f s" % (time.time() - t0))
