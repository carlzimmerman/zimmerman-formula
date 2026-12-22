"""RLH1, readings after amendment A1. Usage: python3 -I rlh1_a1.py law|halo"""
import sys, os, math, json
L = os.path.dirname(os.path.abspath(__file__)); PART = sys.argv[1]; src = open(os.path.join(L, "rlh1.py")).read().split("# ---- K1, K2")[0].replace("os.path.dirname(os.path.abspath(__file__))", "L"); sys.argv = ["x"]; exec(src)
from scipy.optimize import brentq
ns = {"__name__": "m", "__file__": "x"}; exec(open(os.path.join(L, "rlh1_temperature.py")).read(), ns); T_TAB, LTT = TT.copy(), LN / math.log(10)
def curve(kind):                                                                                      # sets the temperature curve used by everything
    global TT, GAM
    if kind == "table": f = np.ones_like(LTT)
    elif kind == "1.2": f = np.full_like(LTT, 1.2)
    else: a = np.arange(-4, .31, .1); q = [brentq(lambda z: ns["net"](z, 10 ** x, ns["BG"][kind])[0], 3e3, 2e5) for x in a]; f = np.interp(LTT, a, np.array(q) / np.interp(a, LTT, T_TAB))
    TT = T_TAB * f; lt = np.log(TT); k = np.ones(161) / 161; GAM = 1 + np.gradient(lt, LN); GAM[80:-80] = np.convolve(GAM, k, "valid")
FIT = "A"; n0 = np.geomspace(5e-4, .3, 44); ln0 = np.log(n0); R = {}
def run(a0, uvb="HM01", dt="first", cut=0., tb=None):
    r, Y, M = solve(n0, a0, cut=cut); e = share(uvb, FIT)[0]; ks = [k for k in range(len(n0)) if n0[k] > 1.05 * cut]; cl = [Cloud(r, Y[:, k], e) for k in ks]; tb = table(cl); return r, Y, M, cl, tb, ln0[ks]
def tell(tag, z, extra="", dof=3): c2, p0, D, v, t = z; p = float(chi2.sf(c2, dof)); print(f"  {tag:34s} n0 {math.exp(p0):.3g}, D {D:.2f}: VLA {v[0]:.3g}, FAST {v[1]:.3g}, flux {v[2]:.3f}, width {v[3]:.1f}; chi2 {c2:.2f} (terms {t}), p {p:.3g} -> {word(p)}{extra}"); return dict(chi2=c2, n0=math.exp(p0), D=D, seen=v, p=p, word=word(p))
def last(a0, nb, cut=0.):                                                                             # growth time, with and without the heating time
    r, Y, M = solve([nb], a0, N=3000, cut=cut); k = Y[:, 0] > math.log(NBAR) + 1e-9; q, y, m = r[k], Y[k, 0], M[k, 0]; ii = np.unique(np.linspace(0, len(q) - 1, 520).astype(int)); q, y, m = q[ii], y[ii], m[ii]; n = np.exp(y); T = T_(y); rho = RHO * n; P = rho * CS2 * T; gr = pull(m, q, a0); kap = 2 * slope(G * m / q ** 2, a0)
    et, al = share("HM01", FIT); et, al = np.interp(y, LN, et), np.interp(y, LN, al); ne = n * (1 - et); th = 1.5 * (ne + 1.0825 * n) * 8.617e-5 * T / (al * ne * ne * 5.) / 3.15576e16 / GYR; line = g_(y); s0 = grow(q, rho, P, gr, kap, line)
    if s0 <= 0: return math.inf, math.inf, q, m, n
    lo, hi = 0., math.sqrt(s0)
    for _ in range(28): s = (lo + hi) / 2; v2 = grow(q, rho, P, gr, kap, (line + 5 / 3 * s * th) / (1 + s * th)); lo, hi = (s, hi) if v2 > s * s else (lo, s)
    return GYR / max((lo + hi) / 2, 1e-9), GYR / math.sqrt(s0), q, m, n
if PART == "law":
    for ft, a0 in A0.items():
        curve("table"); o = R[ft] = {}; print(f"\n=== {ft}, shielding fit A, the law on all the gas, no halo"); r, Y, M, cl, tb, l0 = run(a0); o["main"] = tell("main", best(tb, l0)); o["second"] = tell("second measurement", best(tb, l0, "second"))
        for u in ("HM12", "FG09"): e = share(u, FIT)[0]; o[u] = tell(f"background {u}", best(table([Cloud(r, Y[:, k], e) for k in range(len(n0))]), l0))
        lb = math.log(o["main"]["n0"]); ip = lambda q: float(np.exp(np.interp(lb, l0, np.log(q)))); edge = np.array([r[np.argmax(Y[:, k] <= math.log(NBAR) + 1e-6)] for k in range(len(n0))]); o["cloud"] = dict(gas=ip(M[-1]), edge=ip(edge), HI=ip([c.M for c in cl]), N0=ip([c.N0 for c in cl]), fw=ip([c.fw for c in cl]), T=ip([c.T for c in cl]))
        t1, t2, q, m, n = last(a0, o["main"]["n0"]); o["tau"] = (t1, t2); inside = {R_: float(np.interp(R_, q, m)) for R_ in (2, 5, 10, 20)}; vc = {R_: math.sqrt(float(pull(np.array(inside[R_]), R_, a0)) * R_) for R_ in inside}; o["inside"], o["vc"] = inside, vc
        print("  the cloud: all gas {gas:.3g} Msun, edge {edge:.0f} kpc, hydrogen seen {HI:.3g}, centre column {N0:.3g}, patch {fw:.2f} kpc, T {T:.3g} K".format(**o["cloud"]), "| gas inside 2, 5, 10, 20 kpc", ["%.2g" % x for x in inside.values()], "| flat speed km/s", ["%.0f" % x for x in vc.values()]); print(f"  growth time {t1:.3g} Gyr with the heating time, {t2:.3g} if always on the curve")
        o["line"] = [(float(n0[k]), float(M[-1, k]), c.M, c.N0, c.fw, c.W) for k, c in enumerate(cl)]; o["cuts"] = []
        for ct in (5.4e-5, 2e-4, 4e-4, 6.6e-4, 1e-3, 2e-3, 3e-3): r_, Y_, M_, c_, t_, l_ = run(a0, cut=ct); z = best(t_, l_); g = float(np.exp(np.interp(z[1], ln0, np.log(np.maximum(M_[-1], 1e-9))))); o["cuts"].append((ct, z[0], math.exp(z[1]), g))
        print("  thin gas does not feed below n1: " + ", ".join(f"{a:.2g}: chi2 {b:.1f} (feeding gas {g:.1g})" for a, b, _, g in o["cuts"]))
        for kind, u in (("HM01", "HM01"), ("HM12", "HM12"), ("1.2", "HM01")): curve(kind); r_, Y_, M_, c_, t_, l_ = run(a0, u); o["T " + kind] = tell(f"own curve {kind}" if kind != "1.2" else "table 1.2 times hotter", best(t_, l_))
        rd = {o[k]["word"] for k in ("main", "second", "HM12", "FG09", "T HM01", "T HM12", "T 1.2")}; o["reading"] = ("FRAGILE " if len(rd) > 1 else "") + o["main"]["word"]; print(f"  reading: {o['reading']} (no word: K1 failed as written)")
    curve("table"); print("\n=== how sharply does this cloud test the law? canonical a0 times a factor"); R["scan"] = []
    for f in (.03, .1, .25, .5, 1, 2, 4, 10, 30): z = best(*run(A0["canonical"] * f)[4:6]); R["scan"].append((f, z[0], math.exp(z[1]), z[2])); print(f"  a0 x {f:5}: chi2 {z[0]:6.2f}, n0 {math.exp(z[1]):.3g}, D {z[2]:.2f}")
else:
    curve("table"); eta = share("HM01", FIT)[0]; lc = np.log(np.geomspace(1.2, 30, 18))
    def halo(f, lm, D_="first", eta=eta):                                                              # best chi^2 for each concentration
        global CS2; keep = CS2; out = []; CS2 = keep / f
        for cc in lc: out.append(best(table([Cloud(*nfw(10 ** a, math.exp(cc))[:2], eta) for a in lm]), lm, D_))
        CS2 = keep; return out
    for tag, f, lm in (("as printed (factor 1)", 1., np.linspace(9.2, 10.4, 25)), ("authors' normalisation (factor 0.72)", .72, np.linspace(9.4, 10.6, 25))):
        z = halo(f, lm); k = int(np.argmin([q[0] for q in z])); pr = np.array([q[0] for q in z]) + ((lc - math.log(13)) / math.log(10) / .16) ** 2; j = int(np.argmin(pr)); i13 = int(np.argmin(abs(lc - math.log(13)))); R[tag] = dict(free=(z[k][0], 10 ** z[k][1], math.exp(lc[k])), cosmic=(float(pr[j]), 10 ** z[j][1], math.exp(lc[j])), median=(z[i13][0], 10 ** z[i13][1], math.exp(lc[i13])), all=[(math.exp(a), q[0], 10 ** q[1]) for a, q in zip(lc, z)])
        print(f"\nHalo, {tag}: free: {10 ** z[k][1]:.3g} Msun, c {math.exp(lc[k]):.1f}, chi2 {z[k][0]:.2f}, p(2) {chi2.sf(z[k][0], 2):.3g}, terms {z[k][4]}\n   concentration drawn to the cosmic relation: {10 ** z[j][1]:.3g} Msun, c {math.exp(lc[j]):.1f}, chi2 with the pull {pr[j]:.2f}, p(3) {chi2.sf(pr[j], 3):.3g}\n   at c = {math.exp(lc[i13]):.0f}: chi2 {z[i13][0]:.2f}\n   chi2 by concentration: " + ", ".join(f"{math.exp(a):.1f}: {q[0]:.1f}" for a, q in zip(lc, z)))
    # ---- other clouds beside the line
    C9 = dict(D=4.66, V=(1.63e19, .18e19), F=(3.35e18, .22e18), S=(.24, .04)); W9F = ring(.05, 2.9); c9 = lambda c: ((c.seen(W9, 4.66) - 1.63e19) / .18e19) ** 2 + ((c.seen(W9F, 4.66) - 3.35e18) / .22e18) ** 2 + ((c.M / (2.36e5 * 4.66 ** 2) - .24) / .04) ** 2
    for ft, a0 in A0.items():
        r, Y, M = solve(n0, a0); cl = [Cloud(r, Y[:, k], eta) for k in range(len(n0))]; q = np.array([c9(c) for c in cl]); k = int(np.argmin(q)); c = cl[k]; hm = np.array([c.M for c in cl]); print(f"\n{ft}: Cloud-9 (look): best chi2 {q[k]:.1f} for 2 at n0 {n0[k]:.3g}: VLA centre {c.seen(W9, 4.66):.3g} (1.63e19), FAST centre {c.seen(W9F, 4.66):.3g} (3.35e18), flux {c.M / (2.36e5 * 4.66 ** 2):.3f} (0.24), width {c.W:.1f} (12 to 20)")
        for nm, mm, w in (("M51 cloud S", 3.98e6, 21.63), ("M51 cloud N", 3.39e6, 29.33), ("J1351", 4.89e5, 30.7), ("Cloud-9", 1.23e6, 17.3)): i = np.argsort(hm); f = lambda v: float(np.exp(np.interp(math.log(mm), np.log(hm[i]), np.log(np.array(v)[i])))); print(f"   {nm:12s} hydrogen {mm:.3g}: the line says centre column {f([c.N0 for c in cl]):.3g}, patch {f([c.fw for c in cl]):.2f} kpc, width {f([c.W for c in cl]):.1f} (measured {w}), all gas {f(M[-1]):.3g}")
    h = [(10 ** a, cc) for a in np.linspace(9.2, 10.2, 41) for cc in (1.5, 2.5, 4, 6, 9, 13)]; q = [c9(Cloud(*nfw(a, cc)[:2], eta)) for a, cc in h]; k = int(np.argmin(q)); k13 = min((i for i in range(len(h)) if h[i][1] == 13), key=lambda i: q[i]); print(f"   Cloud-9 with a halo: best chi2 {q[k]:.1f} at {h[k][0]:.3g} Msun, c {h[k][1]}; at c 13 {q[k13]:.1f} ({h[k13][0]:.3g} Msun)")
json.dump(R, open(os.path.join(L, f"rlh1_a1_{PART}.json"), "w"), indent=1, default=float)
