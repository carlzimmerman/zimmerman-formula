"""Step 21 (final look): the words. Rule of ADDENDUM_A2 and A3: B, C, D and E together against thirteen halo relations.
Lines ln(need/held) = a + b (m-11). Errors of (a, b): invented skies or redrawn hosts, the larger. 0.20 common to all slopes, for the law and the halos.
Law: b 0, one level from 0.65 to 1.05. Halos: my simulated line (UniverseMachine, mean of the draws) moved by the relation's slope difference and level ratio (halo_line_check/REPORT.md); level known to 0.40 in ln, common to the samples; better of 0 and 0.1 dex.
usage: s21_final.py            words, rows
       s21_final.py forecast   how often each word if the law or a relation is true, with my own errors: no real line is used"""
import sys
ARG = sys.argv[1:]
sys.argv = ["s21"]
import s10_words as W
import s9_real as R
from lib import *
from scipy.stats import chi2
P = W.P = Log(("s21_final" if __name__ == "__main__" else "s21_imported") + "".join("_" + x for x in ARG))
# relation: slope of both together at 0 and at 0.1 dex, level of B (halo_line_check, table of section 2 and 3)
REL = dict(UniverseMachine=(1.88, 1.61, .82), Simba=(2.22, 1.85, .71), Wang2021=(2.19, 1.85, .78), ZuMandelbaum2016=(1.97, 1.61, .75), Mandelbaum2006=(1.85, 1.25, .51), RodriguezPuebla2015=(1.78, 1.37, .59), More2011=(1.45, 1.23, .90),
           Velander2014=(1.44, 1.03, .67), Mandelbaum2016=(1.40, 1.17, .63), Dutton2010=(1.32, 1.04, .75), Bilicki2021=(1.18, .94, .80), WojtakMamon2013=(1.18, 1.07, 1.11), Zhang2022=(.85, .54, .52))
SH = {k: {"n0": np.array([np.log(v[2]/.82), v[0] - 1.88]), "n1": np.array([np.log(v[2]/.82), v[1] - 1.61])} for k, v in REL.items()}


def lines():
    W.P = lambda *a: None
    L = W.seeds()
    W.P = P
    for nm in "DE":
        for v, S in (("n0", ("n0", "s0a", "s0b")), ("n1", ("n1", "s1a", "s1b"))):
            for ft in FEET:
                x = np.array([R.sim(nm, ft, {}, k) for k in S])
                x = x[np.isfinite(x[:, 0])]
                L[(nm, ft, v)] = x.mean(0)
    for v in ("n0", "n1"):
        for ft in FEET:
            P("my simulated line, %s dex, %-9s: " % ("0" if v == "n0" else "0.1", ft) + "; ".join("%s level %.2f, slope %+.2f" % (n, np.exp(L[(n, ft, v)][0]), L[(n, ft, v)][1]) for n in "BCDE"))
    return L


def big(q, ft, row, names):
    S = np.zeros((2*len(names),)*2)
    for i, n in enumerate(names):
        S[2*i:2*i + 2, 2*i:2*i + 2] = W.cov(q, n, ft, row)
    return S


def verdict(y, S, L, ft, names, rng=(.65, 1.05), lev=.40, slope=.20, shift=None, dl=None):
    """y: the lines one after the other. dl: a row's own change of the simulated lines"""
    A, B = np.tile([1., 0.], len(names)), np.tile([0., 1.], len(names))
    S = S + slope**2*np.outer(B, B)
    I = np.linalg.inv(S)
    a = np.clip((A @ I @ y)/(A @ I @ A), np.log(rng[0]), np.log(rng[1]))
    d = y - a*A
    cl = d @ I @ d
    pl = chi2.sf(cl, len(y) - 1)
    I2 = np.linalg.inv(S + lev**2*np.outer(A, A))
    r = {}
    for k in REL:
        r[k] = min(float((y - t) @ I2 @ (y - t)) for t in (np.concatenate([L[(n, ft, v)] + SH[k][v] + (0 if dl is None else dl[(n, v)]) for n in names]) for v in ("n0", "n1")))
    lead = {k: x - cl for k, x in r.items()}
    ph = {k: chi2.sf(x, len(y)) for k, x in r.items()}
    if min(lead.values()) >= 9 and pl > .01:
        w = "ONE CURVE OF THE LAW"
    elif any(lead[k] <= -9 and ph[k] > .01 for k in REL):
        w = "ORDINARY HALOS' LINE"
    elif pl < .01 and max(ph.values()) < .01:
        w = "NEITHER"
    else:
        w = "CANNOT TELL"
    return dict(w=w, a=a, cl=cl, pl=pl, r=r, lead=lead, ph=ph)


def say(name, ft, names, v, long=False):
    k = min(v["lead"], key=v["lead"].get)
    b = max(v["ph"], key=v["ph"].get)
    P("%-28s %-4s %-9s: law level %.2f, chi2 %.1f (p %.3g); smallest lead %+.1f against %s; ahead by 9 of %d of 13; best halos p %.3g (%s): %s" % (name, names, ft, np.exp(v["a"]), v["cl"], v["pl"], v["lead"][k], k, sum(x >= 9 for x in v["lead"].values()), v["ph"][b], b, v["w"]))
    if long:
        P("      leads:", "; ".join("%s %+.1f (p %.2g)" % (k, v["lead"][k], v["ph"][k]) for k in REL))


def row(q, base, L, ft, name, names="BCDE", rng=(.65, 1.05), simrow=True, long=False):
    y = np.concatenate([q["%s_%s_p" % (n, ft)] for n in names])
    dl = None
    if simrow:
        dl = {}
        for n in names:
            for v in ("n0", "n1"):
                a, b = q.get("%s_%s_%s" % (n, ft, v)), base.get("%s_%s_%s" % (n, ft, v))
                dl[(n, v)] = np.zeros(2) if a is None or b is None or not np.isfinite(a).all() else a - b
    v = verdict(y, big(q, ft, "main" if name == "main" else name, names), L, ft, names, rng=rng, dl=dl)
    say(name, ft, names, v, long)
    return v


def load(r):
    q = {}
    for n in ("BCA", "BC", "B", "C", "D", "E", "DE", "BCD", "BCDE"):
        f = os.path.join(CACHE, "row_%s_%s.npz" % (r, n))
        if os.path.exists(f):
            q.update(dict(np.load(f)))
    return q


def gasrange(g, ft):
    w = (1.86, 1.79)[ft == "alt"]                      # mean W; the range keeps the same masses: from the stars alone to 1.05 of all with gas 0.9
    return (.65*(w + .95)/(w + .05 + g), 1.05*(w + .95)/(w + .05 + g))


if __name__ == "__main__" and ARG[:1] != ["forecast"]:
    names = "BCDE"
    L = lines()
    M = load("main")
    W.MAIN = M
    for ft in FEET:
        for n in "BCDEA":
            m, b, p = W.mockerr(n, ft).std(0), M["%s_%s_bt" % (n, ft)].std(0), M["%s_%s_p" % (n, ft)]
            P("%s %-9s: level %.2f, a %+.3f +- %.3f (skies %.3f, redrawn %.3f), b %+.2f +- %.2f (skies %.2f, redrawn %.2f)" % (n, ft, np.exp(p[0]), p[0], max(m[0], b[0]), m[0], b[0], p[1], max(m[1], b[1]), m[1], b[1]))
        S = [np.linalg.inv(W.cov(M, n, ft, "main")) for n in names]
        y = [M["%s_%s_p" % (n, ft)] for n in names]
        T_ = sum(S)
        m = np.linalg.solve(T_, sum(a @ b for a, b in zip(S, y)))
        V_ = np.linalg.inv(T_)
        c = sum((b - m) @ a @ (b - m) for a, b in zip(S, y))
        P("one free line through B, C, D, E %-9s: level %.2f (a +- %.2f), slope %+.2f +- %.2f; chi2 %.1f for 6 (p %.2g)" % (ft, np.exp(m[0]), V_[0, 0]**.5, m[1], V_[1, 1]**.5, c, chi2.sf(c, 6)))
    P("\nTHE WORDS (rule of A2 with A3's level error)")
    for ft in FEET:
        row(M, M, L, ft, "main", long=True)
        row(M, M, L, ft, "main", "E")
        row(M, M, L, ft, "main", "BCD")
    P("\nA1's old rule beside it (UniverseMachine only, level 15 per cent)")
    for ft in FEET:
        W.judge(M, ft, "main", "BCDE", lines=L)
    P("\nROWS")
    for r in ("no103", "paironce", "r30_200", "r75_300", "gas0", "gas45", "zlow", "zhigh"):
        q = load(r)
        for ft in FEET:
            if all("%s_%s_p" % (n, ft) in q for n in names):
                g = dict(gas0=0., gas45=.45).get(r)
                P("   " + " | ".join("%s: %.2f, %+.2f +- %.2f" % (n, np.exp(q["%s_%s_p" % (n, ft)][0]), q["%s_%s_p" % (n, ft)][1], q["%s_%s_bt" % (n, ft)].std(0)[1]) for n in names))
                row(q, M, L, ft, r, rng=(.65, 1.05) if g is None else gasrange(g, ft))
                if g is not None:
                    row(q, M, L, ft, r + ", range as written")
    for r in ("err10", "err35", "hostsA", "hostsB"):
        q = dict(M)
        q.update({k: v for k, v in load(r).items() if k[0] in "DE"})
        for ft in FEET:
            P("   " + " | ".join("%s: %.2f, %+.2f +- %.2f" % (n, np.exp(q["%s_%s_p" % (n, ft)][0]), q["%s_%s_p" % (n, ft)][1], q["%s_%s_bt" % (n, ft)].std(0)[1]) for n in "DE"))
            row(q, M, L, ft, r, simrow=False)
    for r, t in (("drift1", "drift, DESI masses"), ("drift2", "drift, C's too"), ("drift1w", "drift, DESI, W again"), ("drift2w", "drift, C's too, W again")):
        q = load(r.replace("2", "1"))          # B, D and E are the same in both
        q.update(load(r))
        for ft in FEET:
            if all("%s_%s_p" % (n, ft) in q for n in names):
                P("   " + " | ".join("%s: %.2f, %+.2f +- %.2f" % (n, np.exp(q["%s_%s_p" % (n, ft)][0]), q["%s_%s_p" % (n, ft)][1], q["%s_%s_bt" % (n, ft)].std(0)[1]) for n in names))
                row(q, M, L, ft, t, simrow=False)

if __name__ == "__main__" and ARG[:1] == ["forecast"]:
    L = lines()
    M = load("main")
    W.MAIN = M
    rng = np.random.default_rng(8)
    ft = "canonical"
    ge = 1. if len(ARG) < 2 else float(ARG[1])          # before E's speeds: E's errors from its skies only
    S = np.zeros((8, 8))
    for i, n in enumerate("BCDE"):
        c = np.cov(W.mockerr(n, ft).T)*ge if n == "E" else W.cov(M, n, ft, "main")
        S[2*i:2*i + 2, 2*i:2*i + 2] = c
    A, B = np.tile([1., 0.], 4), np.tile([0., 1.], 4)
    C_ = np.linalg.cholesky(S)
    for world in ["the law, 0.76"] + list(REL):
        for v in (("n0", "n1") if world in REL else ("n0",)):
            w = {}
            for _ in range(1000):
                t = np.log(.76)*A if world not in REL else np.concatenate([L[(n, ft, v)] + SH[world][v] for n in "BCDE"]) + rng.normal()*.40*A
                k = verdict(t + C_ @ rng.normal(size=8) + rng.normal()*.20*B, S, L, ft, "BCDE")["w"]
                w[k] = w.get(k, 0) + .1
            P("world: %-20s %s:" % (world, "" if world not in REL else "0 dex" if v == "n0" else "0.1 dex"), ", ".join("%s %.0f" % (k, x) for k, x in sorted(w.items(), key=lambda t: -t[1])), "per cent")
