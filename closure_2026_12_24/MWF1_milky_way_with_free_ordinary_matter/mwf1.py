#!/usr/bin/env python3
"""MWF1: speeds and vertical pulls of the Milky Way fitted together, ordinary matter free inside the star counters' errors (FROZEN_CRITERIA.md). Reads the table of mwf1_field.py.
  python3 -B mwf1.py known        known answers and planted skies only
  python3 -B mwf1.py              everything -> mwf1.out, mwf1.json
Information only; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import csv, json, math, os, sys
exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "mwf1_field.py")).read().split("if __name__")[0])
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
from scipy.stats import chi2 as CHI2
LOG, OK, J = [], [], {}
def P(s=""): print(s, flush=True); LOG.append(s)
def check(n, ok, t=""): OK.append(bool(ok)); P("  %s  %s%s" % ("PASS" if ok else "FAIL", n, ": " + t if t else ""))
Z = np.load(os.path.join(OUT, "newton.npz")); NS = CubicSpline(Z["Rd"], Z["N"]); KU = FB.ACC / FB.KZ_UNIT; HH = .674
def newton(p): n = NS(p[0]); return p[1] * n[0] + p[2] * n[1] + p[3] * n[2]
def plain(n, a0, eps=.003): a = law(n[:3], a0, eps); t = np.hypot(n[3:14], n[14:]); f = law(t, a0, eps) / t; return np.r_[a, n[3:14] * f, n[14:] * f]
RAT = {}
for f in FT:
    d = np.load(os.path.join(OUT, "tab_%s.npz" % f)); RAT[f] = (d["T"] / np.array([plain(newton(p), A0[f]) for p in d["P"]])).reshape([len(x) for x in AX.values()] + [25])
def poly(x, k): x0 = np.array(AX[k]); return np.array([np.prod([(x - b) / (a - b) for b in x0 if b != a]) for a in x0])
def exact(p, f, eps=.003): r = np.einsum("i,j,k,l,ijklm->m", poly(p[0], "Rd"), poly(p[1], "S"), poly(p[2], "Mb"), poly(p[3], "g"), RAT[f]); return plain(newton(p), A0[f], eps) * r
def ball(n, m3, moff): r = np.hypot(ROFF, ZK); g = G * moff / r ** 3; return np.r_[n[:3] + G * m3 / RIN ** 2, n[3:14] + g * ROFF, n[14:] + g * ZK]
def nfw(q):
    M, c = 10 ** q[0], 10 ** (.905 - .101 * math.log10(10 ** q[0] * HH / 1e12) + q[1]); rv = (3 * M / (4 * math.pi * 200 * 2.7754e2 * HH ** 2)) ** (1 / 3); return lambda r: M * (np.log(1 + c * r / rv) - c * r / rv / (1 + c * r / rv)) / (math.log(1 + c) - c / (1 + c))
def pred(kind, foot, p, q=None, eps=.003):
    if kind == "exact": return exact(p, foot, eps)
    n = newton(p)
    if kind == "bare": return n
    if isinstance(kind, float): return kind * exact(p, foot, eps) + (1 - kind) * pred("round", foot, p, None, eps)      # after the fact: a share of the disc-hugging field
    if kind == "both": m = nfw(q); h = ball(n, m(RIN), m(np.hypot(ROFF, ZK))); return plain(h, A0[foot], eps) * exact(p, foot, eps) / plain(n, A0[foot], eps)      # after the fact: calm charge at rest and a free halo together
    if kind == "halo": m = nfw(q); return ball(n, m(RIN), m(np.hypot(ROFF, ZK)))
    r = np.linspace(3., 60., 400); x = CubicSpline(np.r_[ROFF, RIN[1:]], np.r_[np.hypot(n[3:14], n[14:]), n[1:3]] * np.r_[ROFF ** 2 + ZK ** 2, RIN[1:] ** 2]); gp = lambda r: np.interp(r, RIN, n[:3]) if False else x(r) / r ** 2      # round reading: a ball that makes the law in the plane
    m = lambda r: (law(gp(r), A0[foot], eps) - gp(r)) * r ** 2 / G; return ball(n, m(RIN), m(np.hypot(ROFF, ZK)))
def show_(v): return np.sqrt(v[:3] * RIN), CubicSpline(ROFF, v[14:] * KU)
a = np.loadtxt(os.path.join(REPO, "real_research/data/mw_kz11_bovyrix2013_table3.tsv"), comments="#", dtype=str); a = a[a[:, 0] != "FeH"].astype(float); RK, K, EK = R0 - a[:, 5], a[:, 6], a[:, 7]; V3, E3 = np.array([234.6, 211.3, 182.8]), np.array([1.7, 3.9, 13.7]); PRI = (np.array([2.6, 33.1, 1.3e10, 1.]), np.array([.5, 3., .4e10, .15])); LO, HI = np.array([1.65, 20., .1e10, .4]), np.array([3.55, 45., 2.6e10, 1.6])
def fit(kind, foot=None, pri=PRI, dV=(V3, E3), dK=(K, EK), eps=.003):
    h = kind in ("halo", "both"); c, s = pri
    def res(t):
        p = c + s * t[:4]; v, k = show_(pred(kind, foot, p, (12 + t[4], .11 * t[5]) if h else None, eps)); return np.r_[(v - dV[0]) / dV[1], (k(RK) - dK[0]) / dK[1], t[:4], t[5:] if h else []]
    best = min((least_squares(res, np.r_[x, y] if h else x, bounds=(np.r_[(LO - c) / s, [-1.5 if kind == "halo" else -3., -4]] if h else (LO - c) / s, np.r_[(HI - c) / s, [1.2, 4]] if h else (HI - c) / s), diff_step=1e-4) for x in (np.zeros(4), np.array([-.8, -.5, .5, 0.])) for y in (([-.1, 0.], [-.5, 1.]) if h else ([],))), key=lambda o: o.cost)
    r, t = best.fun, best.x; n = len(r) - len(t); v, k = show_(pred(kind, foot, c + s * t[:4], (12 + t[4], .11 * t[5]) if h else None, eps)); x = float(r @ r); pv = float(CHI2.sf(x, n)); mx, mt = float(abs(r[:3]).max()), float(abs(r[46:]).max())
    return dict(chi2=x, dof=n, p=pv, speeds=float(r[:3] @ r[:3]), pulls=float(r[3:46] @ r[3:46]), priors=float(r[46:] @ r[46:]), V=v.tolist(), dV=r[:3].tolist(), t=t.tolist(), par=(c + s * t[:4]).tolist(), extra=[12 + t[4], .11 * t[5]] if h else None, K0=float(k(R0)), word="ONE MILKY WAY DOES IT" if pv >= .01 and mx <= 2 and mt <= 2 else "STRAINED" if pv >= .0027 and mx <= 3 and mt <= 3 else "FAILS")
def line(o): p = o["par"]; return "%s: chi-square %.1f for %d (speeds %.1f, pulls %.1f, priors %.1f), p %.2g; %.1f, %.1f, %.1f km/s (%+.1f, %+.1f, %+.1f errors); disc %.2f kpc, column %.1f, bulge %.2fe10, gas x%.2f; stars in all %.2fe10; pull at the Sun %.1f" % (o["word"], o["chi2"], o["dof"], o["speeds"], o["pulls"], o["priors"], o["p"], *o["V"], *o["dV"], p[0], p[1], p[2] / 1e10, p[3], (SH.disc_mass("E", p[1], Rd=p[0]) + p[2]) / 1e10, o["K0"])
def direct(job):
    """the field itself: foot, components or McMillan's, eps"""
    foot, p, eps = job; M = grid().cell_mass(lambda R, z: FB.rho_stars_mcm(R, z) + FB.rho_gas(R, z)) if p == "mcm" else mix(p); return field(M, A0[foot] if foot else None, eps)
if __name__ == "__main__":
    from multiprocessing import Pool
    P("== Known answers =="); cen = PRI[0]; B0 = {f: fit("exact", f) for f in FT}; H0 = fit("halo"); BE = {"V": 1.562104495191019e10, "Li": 6.980807453416149e9}; RK5 = (("canonical", "V", 2.64, 72.9), ("canonical", "Li", 2.4, 70.1), ("alt", "V", 2.64, 92.4), ("alt", "Li", 2.64, 91.6))
    with Pool(9) as q: S = q.map(direct, [(f, "mcm", .003) for f in FT] + [(f, (rd, 33.062855 * 1.0046, 1.0046 * BE[b], 1.), 0.) for f, b, rd, _ in RK5] + [(f, tuple(B0[f]["par"]), .003) for f in FT] + [(None, tuple(H0["par"]), 0.)], chunksize=1)
    C = json.load(open(os.path.join(HERE, "..", "CRD1_card_of_the_calm_charge_form", "crd1_milky.json"))); v = [np.sqrt(-at(S[i], RIN, 0.)[0] * RIN) for i in (0, 1)]; CR = load("crd1f", os.path.join(HERE, "..", "CRD1_card_of_the_calm_charge_form", "crd1_field.py")) if False else None
    w = [np.sqrt(-np.interp(RIN, d["R"], d["gR"][:, 0]) * RIN) for d in (np.load(os.path.join(REPO, "_external_data/crd1/field_%s_s1_0.003.npz" % f)) for f in FT)]; e = max(float(np.max(abs(x / y - 1))) for x, y in zip(v, w)); check("1 McMillan's baryons give CRD1's speeds (0.3 per cent)", e < .003, "largest difference %.2f per cent" % (100 * e))
    c5 = [float((((-at(F, RK, ZK)[1] * KU - K) / EK) ** 2).sum()) for F in S[2:6]]; check("2 RKZ5's chi-squares of the 43 rows (1.0)", all(abs(x - y[3]) < 1. for x, y in zip(c5, RK5)), ", ".join("%.1f (%.1f)" % (x, y[3]) for x, y in zip(c5, RK5)))
    e = [(np.max(abs(np.sqrt(-at(F, RIN, 0.)[0] * RIN) / np.array(B0[f]["V"]) - 1)), np.max(abs(-at(F, ROFF, ZK)[1] / exact(B0[f]["par"], f)[14:] - 1))) for f, F in zip(FT, S[6:8])]; check("3 the field computed directly at each best fit agrees with the table (0.3 per cent in speed, 1 in pull)", all(a < .003 and b < .01 for a, b in e), ", ".join("%.2f and %.2f per cent" % (100 * a, 100 * b) for a, b in e))
    rng = np.random.default_rng(20261224); own, bad = {}, {}
    def sky(k, f):
        """a planted sky: ordinary matter drawn from its priors (DEPARTURES.md, D1)"""
        p = np.clip(cen + PRI[1] * rng.normal(size=4), LO, HI); v, kz = show_(pred(k, f, p, H0["extra"] if k == "halo" else None)); return dict(dV=(v + E3 * rng.normal(size=3), E3), dK=(kz(RK) + EK * rng.normal(size=43), EK))
    for nm, k, f in (("calm canonical", "exact", "canonical"), ("calm alt", "exact", "alt"), ("halo", "halo", None)): S1 = [sky(k, f) for _ in range(100)]; R1 = {x: [fit("exact", x, **d) for d in S1] for x in ([f] if f else FT)}; own[nm] = {x: sum(o["word"] == "ONE MILKY WAY DOES IT" for o in v) for x, v in R1.items()}; bad[nm] = {x: (sum(o["word"] == "FAILS" for o in v), max(o["chi2"] for o in v)) for x, v in R1.items()}
    check("4 planted: Milky Ways made by the calm-charge form are taken for one (90 of 100)", own["calm canonical"]["canonical"] >= 90 and own["calm alt"]["alt"] >= 90, "canonical %d, alt %d; made by the best halo they are taken for a calm-charge one in %d (canonical) and %d (alt) of 100" % (own["calm canonical"]["canonical"], own["calm alt"]["alt"], own["halo"]["canonical"], own["halo"]["alt"]))
    P("        a true calm-charge sky is wrongly called FAILS in %d (canonical) and %d (alt) of 100; largest chi-square %.0f and %.0f. A sky made by the halo is called FAILS in %d and %d" % (bad["calm canonical"]["canonical"][0], bad["calm alt"]["alt"][0], bad["calm canonical"]["canonical"][1], bad["calm alt"]["alt"][1], bad["halo"]["canonical"][0], bad["halo"]["alt"][0]))
    bare = fit("bare"); check("5 sabotage: ordinary matter alone fails", bare["word"] == "FAILS", "chi-square %.0f" % bare["chi2"])
    if len(sys.argv) > 1: sys.exit(0 if all(OK) else 1)
    P("\n== The fits =="); P("  ordinary halo      " + line(H0) + "; halo 10^%.2f Msun, concentration %+.2f dex" % tuple(H0["extra"])); J["halo"] = H0; J["bare"] = bare
    for f in FT:
        o = B0[f]; d = o["chi2"] - H0["chi2"] - 2 * math.log(46) / 2 * 2; J[f] = o; o["against_halo"] = d; o["beside"] = "HALO FAR AHEAD" if d >= 12 else "HALO AHEAD" if d >= 6 else "CALM CHARGE FAR AHEAD" if d <= -12 else "CALM CHARGE AHEAD" if d <= -6 else "LEVEL"; P("  calm, %-12s %s" % (f, line(o))); P("                     against the halo %+.1f in chi-square, %+.1f after its two extra numbers -> %s" % (o["chi2"] - H0["chi2"], d, o["beside"]))
    for f in FT: J["round|" + f] = o = fit("round", f); P("  round, %-11s %s" % (f, line(o)))
    P("\n== Rows that may turn a word =="); mk = lambda i, c, e: tuple(np.where(np.arange(4) == i, x, y) for x, y in zip((c, e), PRI)); ROW = {"disc 2.64 +- 0.13": dict(pri=mk(0, 2.64, .13)), "column +- 2.1": dict(pri=mk(1, 33.1, 2.1)), "bulge 1.56 +- 0.3": dict(pri=mk(2, 1.56e10, .3e10)), "bulge 0.70 +- 0.1": dict(pri=mk(2, .7e10, .1e10)), "5 per cent on each pull": dict(dK=(K, np.hypot(EK, .05 * K))), "Monari's speed alone": dict(dV=(np.array([230.8, 211.3, 182.8]), np.array([3.2, 3.9, 13.7]))), "eps 0": dict(eps=0.)}
    for n, k in ROW.items():
        h = fit("halo", **{x: y for x, y in k.items() if x != "eps"}); J["row|" + n] = r = {f: fit("exact", f, **k) for f in FT}; r["halo"] = h; P("  %-26s halo %s %.1f | " % (n, h["word"], h["chi2"]) + " | ".join("%s %s %.1f (V %.0f, disc %.2f, column %.1f, bulge %.2f)" % (f, r[f]["word"], r[f]["chi2"], r[f]["V"][0], *r[f]["par"][:2], r[f]["par"][2] / 1e10) for f in FT))
    for f in FT: turn = [n for n in ROW if J["row|" + n][f]["word"] != J[f]["word"]]; J[f]["fragile"] = turn; P("  %s: %s%s" % (f, J[f]["word"], ", FRAGILE: " + "; ".join(turn) if turn else ", no row turns it"))
    P("\n== After the fact, no vote: how much of the disc-hugging shape the Milky Way allows (0 = round, 1 = the calm-charge form) ==")
    for f in FT:
        W = np.linspace(0, 1, 11); X = [fit(float(w), f)["chi2"] for w in W]; J["share|" + f] = dict(w=W.tolist(), chi2=X); P("  %-9s chi-square at shares 0, 0.1, ... 1: %s; within 4 of the best up to %.2f" % (f, ", ".join("%.1f" % x for x in X), max(w for w in np.linspace(0, 1, 101) if CubicSpline(W, X)(w) <= min(X) + 4)))
        o = fit("both", f); J["both|" + f] = o; m = nfw(o["extra"]); P("            calm charge at rest and a free halo together: %s; free cold mass inside 8 kpc %.1e, inside 50 kpc %.1e Msun" % (line(o), m(R0), m(50.)))
    P("\n== No vote: pulsars at the best fits, factor A on the predicted pulls along the line of sight (1 = right), and local density =="); PSR = os.path.join(REPO, "closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations"); ps = {(r["compilation"], r["name"]): r for r in csv.DictReader(open(os.path.join(PSR, "psr1_positions.csv"))) if r["kept"] == "1"}; ms = {(r["compilation"], r["name"]): float(r["a_m_s2"]) for r in csv.DictReader(open(os.path.join(PSR, "psr1_measured.csv")))}
    m = nfw(H0["extra"])
    def los(F, hal=False):
        def g(x): R = np.hypot(x[:, 0], x[:, 1]); a, b = at(F, R, x[:, 2]); r = np.sqrt(R * R + x[:, 2] ** 2); h = -G * m(r) / r ** 3 if hal else 0 * r; return np.stack([(a / R + h) * x[:, 0], (a / R + h) * x[:, 1], np.where(x[:, 2] == 0, 0., b + h * x[:, 2])], 1) * FB.ACC
        o = {}
        for c in ("Moran2024", "Donlon2024"):
            k = [x for x in ps if x[0] == c and x in ms]; l, b, d, s = (np.array([float(ps[x][y]) for x in k]) for y in ("l_deg", "b_deg", "d_kpc", "sigma_m_s2")); l, b = np.radians(l), np.radians(b); n = np.stack([-np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)], 1); s0 = np.array([[R0, 0., 0.]]); p = ((g(s0 + d[:, None] * n) - g(s0)) * n).sum(1); y = np.array([ms[x] for x in k]); w = 1 / s ** 2; A = (w * p * y).sum() / (w * p * p).sum(); x2 = (w * (y - A * p) ** 2).sum(); q = max(1., math.sqrt(x2 / (len(k) - 1))); o[c] = [float(A), float(q / math.sqrt((w * p * p).sum())), len(k), float(q)]
        return o
    for nm, F, h in (("canonical", S[6], 0), ("alt", S[7], 0), ("halo", S[8], 1)): J["pulsars|" + nm] = o = los(F, h); P("  %-10s %s" % (nm, "; ".join("%s A %.2f +- %.2f, %+.1f errors from 1 (%d pulsars, errors enlarged %.1f times)" % (c, a, e, (a - 1) / e, n, q) for c, (a, e, n, q) in o.items())))
    P("\nchecks: %d of %d pass" % (sum(OK), len(OK))); json.dump(J, open(os.path.join(HERE, "mwf1.json"), "w"), indent=1); open(os.path.join(HERE, "mwf1.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(0 if all(OK) else 1)
