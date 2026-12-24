"""WOG1: checks on made-up skies, the word, the rows. python3 -W ignore -B wog1_run.py checks | word | rows 0-7 | rows 7-13
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import wog1 as W; from wog1 import *; from scipy.stats import chi2, norm; MC = .5 * (EDGE[1:] + EDGE[:-1]) - 10.2
sig = lambda c, n: float(norm.isf(max(chi2.sf(c, n), 1e-300) / 2)); grade = lambda z: "FITS" if z <= 2 else "STRAINED" if z <= 3 else "BREAKS"
def at(cv, w):
    """beta left in each step at weight w (one per step); below 0 a straight line on"""
    return np.array([np.interp(a, WG, c) if a >= 0 else c[0] + a * (c[1] - c[0]) / WG[1] for a, c in zip(w, cv)])
A0G, A1G = np.arange(-1, 3.01, .04), np.arange(-2.5, 2.51, .025)
def runs(cv, Cv, m):
    I = np.linalg.inv(Cv); q = lambda w: float(at(cv, w) @ I @ at(cv, w)); one = q(np.ones(len(m))); con = np.array([q(np.full(len(m), a)) for a in A0G]); T = np.array([[q(a + b * m) for b in A1G] for a in A0G]); i, j = np.unravel_index(T.argmin(), T.shape); pr = T.min(0); k = A1G[pr < pr.min() + 1]; k4 = A1G[pr < pr.min() + 4]; kc = A0G[con < con.min() + 1]
    return dict(one=one, const=float(con.min()), w0=float(A0G[con.argmin()]), w0lo=float(kc[0]), w0hi=float(kc[-1]), run=float(T.min()), a=float(A0G[i]), w1=float(A1G[j]), lo=float(k[0]), hi=float(k[-1]), lo2=float(k4[0]), hi2=float(k4[-1]), n=len(m))
def word(r, w, e):
    n = r["n"]; gain = r["const"] - r["run"]
    if sig(r["one"], n) <= 2: return "GAS COUNTS FULLY"
    if sig(r["const"], n - 1) <= 2 and gain < 4: return "ONE WEIGHT FITS ALL (w = %.2f)" % r["w0"]
    if gain >= 4 and r["w1"] < 0 and abs(w[0] - 1) <= 2 * e[0] and w[-1] < 1 - 2 * e[-1]: return "GAS COUNTS IN SMALL DISCS BUT NOT IN BIG ONES"
    if gain >= 4 and r["w1"] > 0: return "w RUNS THE OTHER WAY"
    return "CANNOT TELL"
def read(t, ft, v, cut=0, seed=5, n=150, ee=None):
    K = steps(t)[cut:]; a0 = P.A0[ft]; b, ch, V, Cv = errs(t, ft, v, n, seed); cv = curve(t, a0, steps(t), v)[cut:]; m = MC[cut:] if t["kind"] == "w" else np.array([-1.6, -.4, .6]); Cv = Cv[cut:, cut:]; wt = weight(cv); e = np.sqrt(np.diag(Cv)) / np.maximum(np.abs(wt[:, 1]), 1e-3); r = runs(cv, Cv, m); return dict(b=b[cut:], ch=ch[cut:], V=V[:, cut:], C=Cv, w=wt[:, 0], ew=e, r=r, word=word(r, wt[:, 0], e), cv=cv)
def tell(o, lab):
    r = o["r"]; n = r["n"]; say("  %s: beta " % lab + " ".join("%+.3f(%.3f/%.3f)" % q for q in zip(o["b"], o["ch"], np.sqrt(np.diag(o["C"])))) + " | w " + " ".join("%+.2f(%.2f)" % q for q in zip(o["w"], o["ew"]))); say("     w = 1 everywhere chi2 %.1f (%.1f errors); constant w %.2f [%.2f, %.2f] chi2 %.1f (%.1f); running %.1f, w1 %+.2f [%+.2f, %+.2f] (two errors [%+.2f, %+.2f]), w at 10^10.2 %.2f -> %s" % (r["one"], sig(r["one"], n), r["w0"], r["w0lo"], r["w0hi"], r["const"], sig(r["const"], n - 1), r["run"], r["w1"], r["lo"], r["hi"], r["lo2"], r["hi2"], r["a"], o["word"]))
def rivals(o, O, sd=.003):
    """chi-square of each rival's run of beta; (a) and (b) with their free number"""
    C = o["C"] + np.eye(len(o["b"])) * sd ** 2; I = np.linalg.inv(C); q = lambda f: float((o["b"] - f) @ I @ (o["b"] - f)); R = {}; n = len(o["b"]); B = {k: np.array(v["beta"])[-n:] for k, v in O.items()}
    for k, f in B.items():
        if k[:2] not in ("a ", "b "): R[k] = (q(f), 0, "")
    ka = np.array([0, .25, .5, .75, 1.]); Fa = np.array([B["e law, gas counts fully"]] + [B[k] for k in B if k[:2] == "a "]); g = np.linspace(0, 1, 101); c = [q(np.array([np.interp(a, ka, Fa[:, j]) for j in range(n)])) for a in g]; R["a star masses wrong"] = (min(c), 1, "k %.2f" % g[int(np.argmin(c))])
    kb = np.array([0, .2, .4, .7, 1.]); Fb = np.array([B[k] for k in B if k[:2] == "b "] + [B["e law, gas counts fully"]]); c = [q(np.array([np.interp(a, kb, Fb[:, j]) for j in range(n)])) for a in g]; R["b one weight"] = (min(c), 1, "w %.2f" % g[int(np.argmin(c))]); return {k: dict(chi2=c, free=f, z=sig(c, n - f), grade=grade(sig(c, n - f)), priced=c + 2 * f, best=s) for k, (c, f, s) in R.items()}
def showr(R):
    for k, r in sorted(R.items(), key=lambda a: a[1]["priced"]): say("       %-34s chi2 %6.1f, priced %6.1f, %4.1f errors %s %s" % (k, r["chi2"], r["priced"], r["z"], r["grade"], r["best"]))
def end(n, R): say(END); open(os.path.join(HERE, n + ".out"), "w").write("\n".join(LG) + "\n"); json.dump(R, open(os.path.join(HERE, n + ".json"), "w"), indent=1, default=lambda v: v.tolist() if hasattr(v, "tolist") else str(v))
if __name__ == "__main__":
    c = sys.argv[1]; F = json.load(open(os.path.join(HERE, "wog1_forecast.json"))); X = {}
    if c == "checks":
        t = widths(); O = F["FASHI|canonical"]; _, ch, V, Cv = errs(t, "canonical", speeds(t, "law", "canonical", np.random.default_rng(9)), 60); allok = True
        for name, own, m, kw in (("e law", "e law, gas counts fully", "law", {}), ("b w = 0.4", "b one weight", "law", dict(w=.4)), ("c lensing", "c halos by star mass, lensing", "lensing", {}), ("a k = 0.5", "a star masses wrong", "law", dict(k=.5))):
            fit, runn, best, words, w1 = 0, 0, {}, {}, []
            for s in range(10):
                rg = np.random.default_rng(500 + s); v = speeds(t, m, "canonical", rg, **kw); sh = V.T @ rg.normal(size=len(V)); cv = curve(t, P.A0["canonical"], steps(t), v) + sh[:, None]; b = cv[:, list(WG).index(1.)]; r = runs(cv, Cv, MC); wt = weight(cv); o = dict(b=b, C=Cv); R = rivals(o, O); fit += R[own]["grade"] == "FITS"; runn += r["const"] - r["run"] >= 4; k = min(R, key=lambda a: R[a]["priced"]); best[k] = best.get(k, 0) + 1; e = np.sqrt(np.diag(Cv)) / np.maximum(np.abs(wt[:, 1]), 1e-3); q = word(r, wt[:, 0], e)[:22]; words[q] = words.get(q, 0) + 1; w1.append(r["w1"])
            good = fit >= 9 and (name != "e law" or runn <= 1); allok &= good; say("planted %-10s own rival FITS %d of 10, called running %d, best rival %s, words %s, w1 %+.2f +- %.2f: %s" % (name, fit, runn, best, words, np.mean(w1), np.std(w1), good))
        say("ALL PASSED" if allok else "A CHECK FAILED"); end("wog1_checks", dict(ok=allok))
    if c == "word":
        assert ok()
        for lab, t in (("FASHI", widths()), ("ALFALFA", widths(True)), ("SPARC", curves())):
            say("%s: %d discs" % (lab, len(t["ms"])))
            for ft in P.A0:
                o = read(t, ft, t["v"]); tell(o, ft); y = t["v"] - fore(t, P.A0[ft]); lv = [float(np.median(y[k])) for k in steps(t)]; fl = [[float(np.median((t["v"] - f)[k])) for f in W._c[(id(t), P.A0[ft])]] for k in steps(t)]; wl = [float(np.interp(0, l[::-1], WG[::-1])) for l in fl]; say("     level of the miss " + " ".join("%+.3f" % q for q in lv) + " | weight that would mend the level alone " + " ".join("%.2f" % q for q in wl)); R = rivals(o, F.get(lab + "|" + ft, F[lab + "|canonical"])); showr(R); X[lab + "|" + ft] = dict(b=o["b"], ch=o["ch"], C=o["C"], w=o["w"], ew=o["ew"], run=o["r"], word=o["word"], level=lv, wlevel=wl, rivals=R)
        end("wog1_word", X)
    if c == "rows":
        assert ok(); base = json.load(open(os.path.join(HERE, "wog1_word.json"))); d0 = fore.__defaults__
        S = dict(mmin=8.0, dmin=15); RW = [("width lean 0", dict(lean=False), {}), ("width lean -0.008", dict(lean=False), dict(add=-.008)), ("neighbours kept", dict(near=True), {}), ("tilt 60 to 80", dict(lo=60), {}), ("star masses from z light", dict(zlight=True), {}), ("ring times 0.7", {}, dict(r=.7)), ("ring times 1.4", {}, dict(r=1.4)), ("signal to noise 30", dict(snr=30), {}), ("beyond 60 Mpc", dict(dmin=60), dict(cut=2)), ("star error 0.20", {}, dict(e=.2)), ("g - r below 0.65", dict(blue=True), {}), ("ALFALFA", dict(alfalfa=True), {}), ("lightest step out", {}, dict(cut=1))]; O = F["FASHI|canonical"]
        A, B = (int(a) for a in sys.argv[2].split("-"))
        for lab, kw, q in RW[A:B]:
            t = Q.sample(**{**S, **kw}); t["kind"] = "w"; t["sl"] = Q.slopes(t["ms"], t["mg"]); t["v"] = t["v"] + q.get("add", 0) * t["x"]; t["r"] = t["r"] * q.get("r", 1.); fore.__defaults__ = (d0[0], q.get("e", d0[1])) + d0[2:]; W._c.clear(); o = read(t, "canonical", t["v"], q.get("cut", 0), n=60); fore.__defaults__ = d0; r = o["r"]; R = rivals(o, F["ALFALFA|canonical"] if lab == "ALFALFA" else O)
            say("%-26s %5d: beta %s | w=1 %.0f, const %.2f chi2 %.1f, run %.1f, w1 %+.2f -> %s | " % (lab, len(t["ms"]), " ".join("%+.3f" % a for a in o["b"]), r["one"], r["w0"], r["const"], r["run"], r["w1"], o["word"]) + "; ".join("%s %.0f%s" % (k[:26], a["priced"], (" (" + a["best"] + ")") if a["best"] else "") for k, a in sorted(R.items(), key=lambda a: a[1]["priced"])[:4])); X[lab] = dict(b=o["b"], run=r, word=o["word"], rivals=R)
        end("wog1_rows_" + sys.argv[2], X)
