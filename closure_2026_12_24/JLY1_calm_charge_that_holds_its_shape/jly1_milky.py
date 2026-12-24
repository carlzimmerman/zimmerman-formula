"""JLY1, question 1 (FROZEN_CRITERIA.md): the Milky Way with free ordinary matter, by MWF1's own program (its tables of the ordinary pull, data, priors, words, rows), with the jelly's cold part.
  python3 -W ignore -B jly1_milky.py [workers]  -> jly1_milky.out / .json;    ... clock F_canonical F_alt  -> question 4's fit, jly1_milky_clock.out"""
import os, sys, json, time; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from jly1_lib import *; import jly1_lib as JL
D1 = os.path.join(HERE, "..", "MWF1_milky_way_with_free_ordinary_matter"); _f, ARG = __file__, sys.argv[1:]; __file__ = os.path.join(D1, "mwf1.py"); sys.argv = [__file__]; src = open(__file__).read(); HEAD, TAIL = src.split('if __name__ == "__main__":'); law_ = JL.law; exec(HEAD); __file__ = _f; HERE = os.path.dirname(os.path.abspath(_f)); LOG, OK = [], []
def P(s=""): print(s, flush=True); LOG.append(s)
def check(n, ok, t=""): OK.append(bool(ok)); P("  %s  %s%s" % ("PASS" if ok else "FAIL", n, ": " + t if t else ""))
from scipy.interpolate import CubicSpline as CS; from concurrent.futures import ProcessPoolExecutor
LMAX, RR = 44, shells(); RDN = np.linspace(1.6, 3.6, 17); CMP = {}
def comps(r=None, lmax=LMAX):
    r = RR if r is None else r; k = (len(r), lmax)
    if k not in CMP: CMP[k] = CS(RDN, np.array([orders(SH.make_comp("E", 1.0, 0.0, x), r, lmax) for x in RDN])), orders(lambda R, z: 1e10 * SH.M.bulge_unit(R, z), r, lmax) / 1e10, orders(FB.rho_gas, r, lmax)
    return CMP[k]
def jelly(p, foot, eps=.003, r=None, lmax=LMAX): d, b, g = comps(r, lmax); return Jelly(RR if r is None else r, p[1] * d(p[0]) + p[2] * b + p[3] * g, A0[foot], eps)
def cold_at(J): a, _ = J.cold(RIN, 0. * RIN); b, c = J.cold(ROFF, ZK + 0. * ROFF); return np.r_[a, b, c]
_old = pred
def pred(kind, foot, p, q=None, eps=.003):
    """kind: MWF1's own, or ("jelly", stiffness, share given way)"""
    if not isinstance(kind, tuple): return _old(kind, foot, p, q, eps)
    return newton(p) + cold_at(jelly(p, foot, eps).solve(kind[1], kind[2]))
def job(a): k, f, kw, tag = a; w = kw.pop("shared", None); return tag, k, f, (fit(k, f, **kw) if w is None else min((dict(fit(k, f, dK=(K * (1 + w * x), EK * (1 + w * x)), **kw), a=x) for x in (0., .5, 1., 1.5, 2.)), key=lambda o: o["chi2"] + o["a"] ** 2))
mk = lambda i, c, e: tuple(np.where(np.arange(4) == i, x, y) for x, y in zip((c, e), PRI))
if __name__ == "__main__":
    NW = int(ARG[0]) if ARG and ARG[0].isdigit() else 10; t0 = time.time(); short = lambda w: w.replace("ONE MILKY WAY DOES IT", "DOES IT")
    if ARG and ARG[0] == "clock":
        J_ = [(("jelly", a, float(x)), f, {}, "clock") for f, x in zip(FT, ARG[1:3]) for a in (1., STIFF)] + [(("jelly", 1., x), f, {}, "given way") for x in (.1, .2, .3, .5) for f in FT]
        with ProcessPoolExecutor(NW) as ex: R = list(ex.map(job, J_))
        for tag, k, f, o in R: P("%-10s given way %.2f, stiffness %-5s %-9s %s" % (tag, k[2], "none" if k[1] > 1e6 else "%g" % k[1], f, line(o)))
        open(os.path.join(HERE, "jly1_milky_clock.out"), "w").write("\n".join(LOG) + "\n"); json.dump([[t, list(k), f, o["word"], float(o["chi2"])] for t, k, f, o in R], open(os.path.join(HERE, "jly1_milky_clock.json"), "w")); sys.exit()
    comps(); P("== Known answers =="); cen = PRI[0]
    w = []
    for f in FT: a, b = plain(newton(cen), A0[f]) if False else exact(cen, f), pred(("jelly", FLUID, 0.), f, cen); va, vb = np.sqrt(a[:3] * RIN), np.sqrt(b[:3] * RIN); ka, kb = [CS(ROFF, v[14:] * KU)(R0) for v in (a, b)]; w += [float(np.abs(vb / va - 1).max()), float(abs(kb - ka))]; P("    no stiffness, %-9s speeds %s against the exact fluid's %s; pull at the Sun %.1f against %.1f" % (f, np.round(vb, 1), np.round(va, 1), kb, ka))
    check("1 without stiffness the calm fluid's exact field comes back (1 per cent, 4 units)", max(w[0::2]) < .01 and max(w[1::2]) < 4, "largest %.2f per cent, %.1f units" % (100 * max(w[0::2]), max(w[1::2])))
    w = []; rf = shells(1400)
    for f in FT:
        a = pred(("jelly", 1., 0.), f, cen); d = lambda x: orders(x, rf, 88); jf = Jelly(rf, cen[1] * d(SH.make_comp("E", 1.0, 0.0, cen[0])) + cen[2] * d(lambda R, z: 1e10 * SH.M.bulge_unit(R, z)) / 1e10 + cen[3] * d(FB.rho_gas), A0[f]).solve(1.); b = newton(cen) + cold_at(jf); w += [float(np.abs(np.sqrt(a[:3] * RIN) - np.sqrt(b[:3] * RIN)).max()), float(np.abs(a[14:] - b[14:]).max() * KU)]
    check("3 twice the orders and twice the shells (0.3 km/s, 0.3 units)", max(w) < .3, "largest %.2f km/s, %.2f units" % (max(w[0::2]), max(w[1::2])))
    rows = {"disc 2.64 +- 0.13": dict(pri=mk(0, 2.64, .13)), "column +- 2.1": dict(pri=mk(1, 33.1, 2.1)), "bulge 1.56 +- 0.3": dict(pri=mk(2, 1.56e10, .3e10)), "bulge 0.70 +- 0.1": dict(pri=mk(2, .70e10, .1e10)), "5 per cent added to each pull's error": dict(dK=(K, np.hypot(EK, .05 * K))), "Monari alone at the Sun": dict(dV=(np.r_[230.8, V3[1:]], np.r_[3.2, E3[1:]])), "eps 0": dict(eps=0.)}
    J_ = [(("jelly", 1., 0.), f, {}, "main") for f in FT] + [(("jelly", a, 0.), f, {}, "stiffness %s" % n) for a, n in ((.3, "0.3"), (3., "3"), (STIFF, "without limit"), (FLUID, "none (sabotage)")) for f in FT] + [(("jelly", 1., 0.), f, dict(kw), n) for n, kw in rows.items() for f in FT] + [(("jelly", 1., 0.), f, dict(shared=.05), "beside: 5 per cent shared by all pulls") for f in FT] + [("exact", f, {}, "the calm fluid, MWF1's own") for f in FT]
    with ProcessPoolExecutor(NW) as ex: R = list(ex.map(job, J_))
    get = {(t, f): o for t, k, f, o in R}; P("\n== Question 1: one Milky Way? (MWF1's 46 numbers, priors and words; ordinary halo there 39.4) ==")
    for t, k, f, o in R: P("  %-40s %-9s %s" % (t, f, line(o)))
    stiff = dict(canonical=44.9, alt=41.5); check("2 the stiff limit gives mwf1_stiff.py's chi-square (0.5)", all(abs(get["stiffness without limit", f]["chi2"] - stiff[f]) < .5 for f in FT), ", ".join("%.1f against %.1f" % (get["stiffness without limit", f]["chi2"], stiff[f]) for f in FT)); check("6 sabotage: without stiffness MWF1's FAILS comes back", all(get["stiffness none (sabotage)", f]["word"] == "FAILS" for f in FT)); bare = {f: _bare for f, _bare in ((f, None) for f in FT)}
    OUT = {}
    for f in FT:
        w0 = get["main", f]["word"]; turn = [t for t in ["stiffness 0.3", "stiffness 3", "stiffness without limit", *rows] if get[t, f]["word"] != w0]; OUT[f] = dict(word=w0, chi2=float(get["main", f]["chi2"]), par=[float(x) for x in get["main", f]["par"]], fragile={t: get[t, f]["word"] for t in turn}); P("  WORD Q1 %-9s %s%s" % (f, w0, ", FRAGILE (%s)" % "; ".join("%s: %s" % (t, short(get[t, f]["word"])) for t in turn) if turn else ""))
    P("\nchecks: %d of %d pass; %.0f s" % (sum(OK), len(OK), time.time() - t0)); P("JLY1; information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(os.path.join(HERE, "jly1_milky.out"), "w").write("\n".join(LOG) + "\n"); json.dump(OUT, open(os.path.join(HERE, "jly1_milky.json"), "w"), indent=1)
