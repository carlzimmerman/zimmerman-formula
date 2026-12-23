"""Step 22 (final look): what carries the word? Every cut is made on B, C, D and E alike (real speeds), the four lines are fitted again and judged by the same rule.
Errors: the main row's errors times the root of (all hosts / hosts kept), simulated lines unchanged. One word per cut; both footings.
usage: s22_attack.py sky | hosts | shreds | floor | program"""
import sys
WHAT = sys.argv[1:]
sys.argv = ["s22"]
import s21_final as F
from s21_final import *
from real import *
from s9_real import sample_row
from scipy.spatial import cKDTree
P = Log("s22_" + "_".join(WHAT))
F.P = W.P = lambda *a: None
L = F.lines()
M = F.load("main")
W.MAIN = M
F.P = W.P = P
NB = os.environ.get("LDR3_NB", "BCDE")
S0 = {}
XY = {}


def get(nm, ft, o={}):
    k = (nm, ft, str(o))
    if k not in S0:
        s, x = sample_row(nm, ft, o)
        h = raw("sdss" if nm == "C" else "desi")[0]
        s["hra"], s["hde"] = h["ra"][s["h"]], h["de"][s["h"]]
        S0[k] = (s, x)
    return S0[k]


def cutfit(nm, ft, keep, start=(-.3, 0.), u=None, full=False):
    """keep: yes/no for each pair, or a function of the sample"""
    s, x = get(nm, ft)
    k = keep(s, x) if callable(keep) else keep
    hid = tie(s["hid"][k])
    r = fit(x[k], s["m"][k], s["H"][k], hid, s["TT"][k], s["c"][k], s["e2"], start=start, u=None if u is None else u(s, x)[k], full=full)
    return r, hid.max() + 1, k.sum()


def judge_cut(name, keep, names=NB, u=None, show=True, long=False):
    out = {}
    for ft in FEET:
        y, n1, n0, C_ = [], [], [], []
        for nm in names:
            s, x = get(nm, ft)
            r, a, b = cutfit(nm, ft, keep, M["%s_%s_p" % (nm, ft)], u=u)
            y.append(r)
            n1.append(a)
            f = (s["hid"].max() + 1)/a
            C_.append(W.cov(M, nm, ft, "main")*f)
        S = np.zeros((2*len(names),)*2)
        for i in range(len(names)):
            S[2*i:2*i + 2, 2*i:2*i + 2] = C_[i]
        v = verdict(np.concatenate(y), S, L, ft, names)
        out[ft] = v
        if show:
            P("   %-26s %-9s hosts %s; " % (name, ft, "/".join(map(str, n1))) + " ".join("%s %.2f %+.2f" % (n, np.exp(q[0]), q[1]) for n, q in zip(names, y)))
            say(name[:28], ft, names, v)
    return out


def sky():
    P("== leave out one piece of sky (all four samples), then one piece alone; right ascension")
    for a, b in ((0, 60), (60, 140), (140, 165), (165, 185), (185, 205), (205, 225), (225, 250), (250, 360)):
        judge_cut("without RA %d-%d" % (a, b), lambda s, x: ~((s["hra"] >= a) & (s["hra"] < b)))
    P("== halves of the sky")
    for t, f in (("north of the plane", lambda s, x: (s["hra"] > 80) & (s["hra"] < 300)), ("south of the plane", lambda s, x: ~((s["hra"] > 80) & (s["hra"] < 300))), ("RA 80-190", lambda s, x: (s["hra"] > 80) & (s["hra"] < 190)), ("RA 190-300", lambda s, x: (s["hra"] >= 190) & (s["hra"] < 300)), ("Dec below 20", lambda s, x: s["hde"] < 20), ("Dec above 20", lambda s, x: s["hde"] >= 20)):
        judge_cut(t, f, names="BCE" if ("south" in t or "above" in t) else NB)
    P("== redshift")
    for a, b in ((0, .05), (.05, .075), (.075, .1), (.1, .125), (.125, .2)):
        judge_cut("without z %.3f-%.3f" % (a, b), lambda s, x: ~((s["z"] >= a) & (s["z"] < b)))
    P("== star mass")
    for a, b in ((10.3, 10.6), (10.6, 10.9), (10.9, 11.1), (11.1, 11.3), (11.3, 11.5), (11.5, 11.8)):
        judge_cut("without mass %.1f-%.1f" % (a, b), lambda s, x: ~((s["m"] >= a) & (s["m"] < b)))
    P("== number of companions of a host")
    for a in (1, 2, 4):
        judge_cut("hosts with at most %d" % a, lambda s, x: np.bincount(s["hid"])[s["hid"]] <= a)


def hosts():
    """the hosts that carry the word, for and against: each host's pull on the lead against the nearest relation, one host left out at a time by one step of the score"""
    for ft in FEET:
        names = NB
        nn = 2*len(names)
        base = verdict(np.concatenate([M["%s_%s_p" % (n, ft)] for n in names]), F.big(M, ft, "main", names), L, ft, names)
        k0 = min(base["lead"], key=base["lead"].get)
        P("%s: smallest lead %+.1f against %s" % (ft, base["lead"][k0], k0))
        inf = []
        for i, nm in enumerate(names):
            s, x = get(nm, ft)
            p0 = M["%s_%s_p" % (nm, ft)]
            n = s["hid"].max() + 1
            # score of each host in (a, b) at fixed floor, by small steps
            r = fit(x, s["m"], s["H"], s["hid"], s["TT"], s["c"], s["e2"], start=p0, full=True)
            w = 1./np.bincount(s["hid"])[s["hid"]]
            mm = (s["m"] - 11)

            def nl(p):
                y = np.clip((s["m"] + np.log10(s["H"]) + (p[0] + p[1]*mm)/np.log(10) - LM[0])/.05, 0, len(LM) - 1.001)
                j = y.astype(int)
                f_ = y - j
                q = np.arange(len(x))
                s2 = np.exp(2*((1 - f_)*s["TT"][q, j] + f_*s["TT"][q, j + 1])) + s["e2"]
                g = np.exp(-x*x/2/s2)/(np.sqrt(2*np.pi*s2)*erf(V/np.sqrt(2*s2)))
                f = r["f"][s["c"]]
                return np.bincount(s["hid"], w*np.log((1 - f)*g + f/(2*V)), n)
            h = .02
            p = r["p"]
            e = np.eye(2)*h
            sc = np.stack([(nl(p + e[j]) - nl(p - e[j]))/2/h for j in (0, 1)], 1)
            H = np.zeros((2, 2))
            l0 = nl(p).sum()
            for a in (0, 1):
                for b in (0, 1):
                    H[a, b] = (nl(p + e[a] + e[b]).sum() - nl(p + e[a] - e[b]).sum() - nl(p - e[a] + e[b]).sum() + nl(p - e[a] - e[b]).sum())/4/h/h
            dp = sc @ np.linalg.inv(H)          # change of (a, b) when the host is left out: +H^-1 score
            for hh in range(n):
                inf.append((i, hh, dp[hh, 0], dp[hh, 1]))
        inf = np.array(inf)
        y0 = np.concatenate([M["%s_%s_p" % (n, ft)] for n in names])
        S = F.big(M, ft, "main", names)

        def mn(y):
            return min(verdict(y, S, L, ft, names)["lead"].values())
        g = np.zeros(nn)
        for j in range(nn):
            d = np.zeros(nn)
            d[j] = .02
            g[j] = (mn(y0 + d) - mn(y0 - d))/.04
        dl = np.array([g[2*int(i)]*a + g[2*int(i) + 1]*b for i, _, a, b in inf])
        o = np.argsort(dl)
        for t, q in (("whose loss lowers the lead most (they carry it)", o), ("whose loss raises the lead most (they fight it)", o[::-1])):
            for N in (5, 10, 20, 40):
                drop = {nm: inf[q[:N]][inf[q[:N], 0] == i, 1].astype(int) for i, nm in enumerate(names)}
                y = [cutfit(nm, ft, lambda s, x, nm=nm: ~np.isin(s["hid"], drop[nm]), M["%s_%s_p" % (nm, ft)])[0] for nm in names]
                v = verdict(np.concatenate(y), S, L, ft, names)
                say("without %d %s" % (N, "carriers" if q is o else "fighters"), ft, names, v)
            P("      %s, first ten: " % t + "; ".join("%s z %.3f mass %.2f lead %+.2f" % (names[int(inf[j, 0])], *[get(names[int(inf[j, 0])], ft)[0][z_][get(names[int(inf[j, 0])], ft)[0]["hid"] == int(inf[j, 1])][0] for z_ in ("z", "m")], dl[j]) for j in q[:10]))
        # chance: the same number of hosts dropped at random never matters this much


def shreds():
    """a new redshift may be a piece of a bright galaxy the catalogue already has (then its speed repeats), or two fibres on one small galaxy"""
    D = np.load(os.path.join(CACHE, "desi.npz"))
    m = np.flatnonzero(D["meas"])
    T = cKDTree(unit(D["ra"][m], D["de"][m]))
    q = np.load(os.path.join(REPO, "_external_data", "ldr3", "strip_zpix.npz"))
    flag = {}
    for nm in [n for n in "DE" if n in NB]:
        s, x = get(nm, "canonical")
        n = np.load(os.path.join(CACHE, "nb_%s.npz" % ("strip" if nm == "D" else nm)))
        ra, de = (q["ra"][n["J"][s["k"]]], q["de"][n["J"][s["k"]]]) if nm == "D" else (n["ra"][s["k"]], n["de"][s["k"]])
        u = unit(ra, de)
        zj = s["z"] + x/C*(1 + s["z"])
        L_ = T.query_ball_point(u, chord(40.))
        a = np.full(len(x), 99.)
        rk = np.full(len(x), 999.)
        for i, l in enumerate(L_):
            for t in l:
                if abs(D["z"][m[t]] - zj[i]) < .001:
                    b = np.degrees(2*np.arcsin(np.linalg.norm(u[i] - unit(D["ra"][m[t]], D["de"][m[t]])[0])/2))*3600
                    if b < a[i]:
                        a[i], rk[i] = b, b/206265*dang(zj[i])*1e3
        ho = s["R"] < rk*1.0001 + 1e-6                      # the nearest catalogue galaxy at that redshift is the host itself
        c = cKDTree(u)
        two = np.zeros(len(x), bool)
        for i, j in c.query_pairs(chord(20.)):
            if abs(zj[i] - zj[j]) < .001:
                two[max(i, j)] = True
        flag[nm] = (a, rk, ho, two)
        P("%s: %d pairs; a catalogue galaxy at the same redshift (300 km/s) within 10, 20, 40 arcsec: %d, %d, %d (of these the host itself %d); within 20 kpc %d; second new redshift within 20 arcsec at the same redshift %d" % (nm, len(x), *[(a < t).sum() for t in (10, 20, 40)], (ho & (a < 40)).sum(), ((rk < 20) & ~ho).sum(), two.sum()))
        P("      share inside 100 km/s by ring 30 50 75 130 200 300:", " ".join("%.2f (%d)" % (np.mean(np.abs(x[k]) < 100), k.sum()) for k in [(s["R"] >= lo) & (s["R"] < hi) for lo, hi in ((30, 50), (50, 75), (75, 130), (130, 200), (200, 300))]))
    s, x = get("B", "canonical")
    P("      the same in B:", " ".join("%.2f (%d)" % (np.mean(np.abs(x[k]) < 100), k.sum()) for k in [(s["R"] >= lo) & (s["R"] < hi) for lo, hi in ((30, 50), (50, 75), (75, 130), (130, 200), (200, 300))]))
    f = lambda k: (lambda s, x: k[s["name"]] if s["name"] in k else np.ones(len(x), bool))
    judge_cut("no piece within 20 arcsec", f({n: ~((v[0] < 20) | v[3]) for n, v in flag.items()}))
    judge_cut("no piece within 40 arcsec", f({n: ~((v[0] < 40) | v[3]) for n, v in flag.items()}))
    judge_cut("D and E beyond 50 kpc", lambda s, x: (s["R"] > 50) if s["name"] in "DE" else np.ones(len(x), bool))
    judge_cut("all beyond 50 kpc", lambda s, x: s["R"] > 50)
    judge_cut("D, E: not inside 30 km/s", lambda s, x: ~((np.abs(x) < 30) & (s["R"] < 60)) if s["name"] in "DE" else np.ones(len(x), bool))


def floor():
    """chance neighbours not spread evenly in speed: tilted up to one side, or fuller or emptier in the middle"""
    for nm in NB:
        s = ready(nm, "canonical", window=False)
        v = speeds(s)
        fw = np.ones(len(v))*s.get("fw", 1.)
        up, dn = ((v > 3000) & (v < 8000)).sum(), ((v < -3000) & (v > -8000)).sum()
        i, o = ((np.abs(v) > 3000) & (np.abs(v) < 5500)).sum(), ((np.abs(v) >= 5500) & (np.abs(v) < 8000)).sum()
        P("%s: chance pairs at 3000 to 8000 km/s: farther %d, nearer %d; 3000-5500 %d, 5500-8000 %d" % (nm, up, dn, i, o))
    for t, u in (("floor tilted +50 per cent", lambda s, x: 1 + .5*x/V), ("floor tilted -50 per cent", lambda s, x: 1 - .5*x/V), ("floor fuller in the middle", lambda s, x: (1.5 - np.abs(x)/V)), ("floor emptier in the middle", lambda s, x: (.5 + np.abs(x)/V)), ("floor 2x fuller, 800 km/s", lambda s, x: (1 + np.exp(-x*x/2/800**2))/1.4951)):
        judge_cut(t, lambda s, x: np.ones(len(x), bool), u=u)


def program():
    n = np.load(os.path.join(CACHE, "nb_E.npz"))
    s, x = get("E", "canonical")
    pg = n["pg"][s["k"]]
    for i, t in enumerate(("bright", "dark", "backup", "other")):
        k = pg == i
        if k.sum() > 40:
            for ft in FEET:
                r, a, b = cutfit("E", ft, k, full=True)
                P("E, %s program only, %-9s: level %.2f, slope %+.2f; %d hosts, %d pairs; companions' speed %.0f km/s, companions' share %.2f" % (t, ft, np.exp(r["p"][0]), r["p"][1], a, b, r["sig"], np.average(r["comp"], weights=r["w"])))
    judge_cut("E: bright program only", lambda s, x: pg == 0 if s["name"] == "E" else np.ones(len(x), bool))


dict(sky=sky, hosts=hosts, shreds=shreds, floor=floor, program=program)[WHAT[0]]()
