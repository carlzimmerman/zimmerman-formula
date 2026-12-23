"""Step 10: the words of the criteria page from the saved lines. usage: s10_words.py [rows ...]
Chi-square of (a, b) of B and C together: errors of invented skies or redrawn hosts, the larger; 0.20 common to both slopes; law: b 0, one level 0.65 to 1.05 times what is held; halos: their line, level known to 15 per cent (common)."""
from lib import *
from scipy.stats import chi2
from scipy.optimize import minimize_scalar
P = Log("s10_words" if len(sys.argv) < 2 else "s10_" + sys.argv[1])


def load(row):
    q = {}
    for n in ("BCA", "BC", "B", "C", "D", "BCD"):
        f = os.path.join(CACHE, "row_%s_%s.npz" % (row, n))
        if os.path.exists(f):
            q.update(dict(np.load(f)))
    return q


MAIN = load("main")


def mockerr(nm, ft):
    f = os.path.join(CACHE, "mock_%s_%s_0.76_0.0.npz" % (nm, ft))
    return np.load(f)["o"]


MAIN_ = MAIN


def cov(q, nm, ft, row):
    m = mockerr(nm, ft)
    em, r = m.std(0), np.corrcoef(m.T)[0, 1]
    eb = q["%s_%s_bt" % (nm, ft)].std(0)
    if row != "main":                             # skies were made for the main row only: scale their errors by the row's redrawn hosts over the main row's
        em = em*np.maximum(eb/MAIN["%s_%s_bt" % (nm, ft)].std(0), .7)
    rb = np.corrcoef(q["%s_%s_bt" % (nm, ft)].T)[0, 1]
    e = np.maximum(em, eb)
    r = (r + rb)/2
    return np.array([[e[0]**2, r*e[0]*e[1]], [r*e[0]*e[1], e[1]**2]])


def simmean(nm, ft, var, q):
    """main row: mean of the simulated line over the draws at hand"""
    return q["%s_%s_%s" % (nm, ft, var)]


def judge(q, ft, row, names="BC", lines=None, rng=(.65, 1.05), slope=.20, lev=.15, show=True):
    y = np.concatenate([q["%s_%s_p" % (n, ft)] for n in names])
    S = np.zeros((len(y), len(y)))
    for i, n in enumerate(names):
        S[2*i:2*i + 2, 2*i:2*i + 2] = cov(q, n, ft, row)
    A = np.tile([1., 0.], len(names))
    B = np.tile([0., 1.], len(names))
    S = S + slope**2*np.outer(B, B)
    I = np.linalg.inv(S)
    a = (A @ I @ y)/(A @ I @ A)
    a = np.clip(a, np.log(rng[0]), np.log(rng[1]))
    d = y - a*A
    cl = d @ I @ d
    pl = chi2.sf(cl, len(y) - 1)
    I2 = np.linalg.inv(S + lev**2*np.outer(A, A))
    ch = {}
    for v in ("n0", "n1", "n2"):
        k = ["%s_%s_%s" % (n, ft, v) for n in names]
        if lines is not None and any((n, ft, v) not in lines for n in names):
            continue
        elif lines is not None:
            t = np.concatenate([lines[(n, ft, v)] for n in names])
        elif all(x in q for x in k):
            t = np.concatenate([q[x] for x in k])
        else:
            continue
        ch[v] = float((y - t) @ I2 @ (y - t))
    best = min(ch[v] for v in ("n0", "n1") if v in ch and np.isfinite(ch[v]))
    ph = chi2.sf(best, len(y))
    D = best - cl
    w = "ONE CURVE OF THE LAW" if D >= 9 and pl > .01 else "ORDINARY HALOS' LINE" if D <= -9 and ph > .01 else "NEITHER" if pl < .01 and ph < .01 else "CANNOT TELL"
    if show:
        P("%-10s %s %-9s: law level %.2f, chi2 %.1f (p %.3f); halos chi2 %s (best of the first two: p %.2g); D %+.1f: %s" % (row, names, ft, np.exp(a), cl, pl, " ".join("%s %.1f" % (k, v) for k, v in ch.items()), ph, D, w))
    return w, D, cl, pl, ch, ph


def seeds():
    """simulated lines averaged over draws of the noise"""
    out = {}
    for v, L in (("n0", ("n0", "s0a", "s0b", "s0c")), ("n1", ("n1", "s1a", "s1b", "s1c")), ("n2", ("n2", "s2a", "s2b"))):
        for n in "BC":
            for ft in FEET:
                x = []
                for l in L:
                    f = os.path.join(CACHE, "simline_%s.npz" % l)
                    if os.path.exists(f):
                        x.append(np.load(f)["%s_%s" % (n, ft)][:2])
                x = np.array(x)
                out[(n, ft, v)] = x.mean(0)
                P("simulated line %s %s %-9s: level %.2f, slope %+.2f (spread of the slope over %d draws %.2f)" % (v, n, ft, np.exp(x[:, 0].mean()), x[:, 1].mean(), len(x), x[:, 1].std()))
    return out


if __name__ == "__main__":
    L = seeds()
    for ft in FEET:
        for n in "BCA":
            m, b = mockerr(n, ft).std(0), MAIN["%s_%s_bt" % (n, ft)].std(0)
            p = MAIN["%s_%s_p" % (n, ft)]
            P("%s %-9s: level %.2f, a %+.3f +- %.3f (skies %.3f, redrawn %.3f), b %+.2f +- %.2f (skies %.2f, redrawn %.2f)" % (n, ft, np.exp(p[0]), p[0], max(m[0], b[0]), m[0], b[0], p[1], max(m[1], b[1]), m[1], b[1]))
    for ft in FEET:
        judge(MAIN, ft, "main", lines=L)
        for n in "BC":
            judge(MAIN, ft, "main", n, lines=L)
        judge(MAIN, ft, "main", lines=L, slope=.35, lev=.25)
    for row in sys.argv[1:]:
        q = load(row)
        for ft in FEET:
            w = np.mean([1.86, 1.79][ft == "alt"])
            rg = ((w + .05)/(w + .05), 1.05*(w + .95)/(w + .05)) if row == "gas0" else (.65, 1.05)
            if all("%s_%s_p" % (n, ft) in q for n in "BC"):
                P("   %-10s %-9s B: level %.2f, b %+.2f +- %.2f | C: level %.2f, b %+.2f +- %.2f | simulated b n0 %.2f %.2f n1 %.2f %.2f" % ((row, ft) + tuple(z for n in "BC" for z in (np.exp(q["%s_%s_p" % (n, ft)][0]), q["%s_%s_p" % (n, ft)][1], q["%s_%s_bt" % (n, ft)].std(0)[1])) + tuple(q["%s_%s_%s" % (n, ft, v)][1] for v in ("n0", "n1") for n in "BC")))
                judge(q, ft, row, rng=rg)
