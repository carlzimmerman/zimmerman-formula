"""Rotation curves, own code: SPARC's last points against the halos of KWH1's tables. python3 rotation_own.py [mu ...]
From the tables only the shape numbers are taken (depth W0, end R, core edge, shell start, X); the mass inside a radius is integrated anew here (scipy, own equations from the frozen page).
review; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import sys, os, json, math, numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
H = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(os.path.dirname(H)); RP = os.path.dirname(UP); D = RP + "/real_research/data"
G = 4.300917e-6; A0 = dict(canonical=2888.307771, alt=3490.54384); MB = np.array([10.5, 10.85, 11.1, 11.35]); law = lambda r: .5 + math.sqrt(.25 + r * r)
_g = np.geomspace(1e-9, 1e7, 60001); _k = _g / (1 + _g); _F = np.where(_g < 1e-3, _g ** 3 * 2 / 3, _g - np.log1p(_g) - _k ** 2 / 2); lF, lg = np.log(_F), np.log(_g)
def coef(u, S, th):
    """H_u and eta_S of the term"""
    u1 = math.exp(np.interp(math.log(max(S * S / 2 / th, 1e-30)), lF, lg)); uc = u1 * u1 / (1 + u1); j = u * u / (1 + u)
    if u >= u1: return j, 0.
    if u <= uc: return j + th * u / (1 + u), S
    return (1 - th) * j + th * uc, S * (u1 - u) / (u1 - uc)
def solve(fn, lo=1e-12, hi=1e9):
    a, b = math.log(lo), math.log(hi)
    for _ in range(60):
        c = (a + b) / 2
        if fn(math.exp(c)) < 0: a = c
        else: b = c
    return math.exp((a + b) / 2)
def mass(o, m, th, x):
    """enclosed mass at x (r_M) of the halo in table row o = X, R, core, shell start, W0, dip, X found"""
    X, R, rc, rs, W0 = o[:5]
    if x <= rc * (1 + 1e-9): return law(x), None
    def restu(r, q, W): return solve(lambda u: coef(u, m * W, th)[0] - q / r / r)
    def fr(l, y): r = math.exp(l); u = restu(r, *y); return [r ** 3 * m * coef(u, m * y[1], th)[1], -r * u]
    a = solve_ivp(fr, (math.log(.03), math.log(rc)), [1., W0], rtol=1e-7, atol=1e-10, max_step=.05); q, W = a.y[:, -1]; u = restu(rc, q, W); M = u * rc * rc
    if rs < 0: return M, M - 1           # no shell: everything ends at the core
    def gapu(r, Z, W): return solve(lambda u: u - coef(u, m * W, th)[0] - Z / r / r)
    end = min(x, rs)
    def fg(l, y): r = math.exp(l); u = gapu(r, *y); return [-r ** 3 * m * coef(u, m * y[1], th)[1], -r * u]
    if x <= rs: return M, None
    Z = rc * rc * (u - coef(u, m * W, th)[0]); a = solve_ivp(fg, (math.log(rc), math.log(rs)), [Z, W], rtol=1e-7, atol=1e-10, max_step=.05); Z, W = a.y[:, -1]; q = M - Z      # r^2 H = r^2 u - Z, with r^2 u = M where the shell starts
    e = min(x, R); a = solve_ivp(fr, (math.log(rs), math.log(e)), [q, W], rtol=1e-7, atol=1e-10, max_step=.05); q, W = a.y[:, -1]; M = restu(e, q, W) * e * e; return M, (M - 1 if x >= R else None)
gal = []
for line in open(D + "/SPARC_Lelli2016c.mrt"):
    t = line.split()
    if len(t) != 19: continue
    try: v = [float(z) for z in t[1:18]]
    except ValueError: continue
    f = D + "/sparc_data/%s_rotmod.dat" % t[0]
    if v[16] > 2 or v[4] < 30 or not os.path.exists(f): continue
    a = np.loadtxt(f, ndmin=2); a = a[a[:, 1] > 0][-1]; gal.append(((.5 * v[6] + 1.33 * v[12]) * 1e9, a[0], a[1] ** 2 / a[0], max((a[3] * abs(a[3]) + .5 * a[4] ** 2 + .7 * a[5] ** 2) / a[0], 1e-3)))
M, R, go, gb = np.array(gal).T; MT = np.geomspace(.0035, 1.7, 100); NM = int((MT < 1).sum()); T = {}
def tab(th):
    if th not in T: T[th] = [np.load(RP + "/_external_data/%s/w_%g_%03d.npz" % ("kwh1" if th >= .5 else "clr1_between", th, i))["o"] for i in range(NM)]
    return T[th]
LT = json.load(open(UP + "/KWH1_whole_halo_of_the_soft_clock/kwh1_light_real.json"))["rows"]["main"]; SV = json.load(open(H + "/../addendum2_seven.json"))
REF = {**json.load(open(H + "/../addendum2_rotation.json")), **json.load(open(H + "/../addendum2_rotation_seven.json"))}; L = []
def P(s): print(s, flush=True); L.append(s)
def score(d, s):
    sd = d.std(); f = lambda y: ((y ** 2).sum() - y.sum() ** 2 / (len(y) + sd ** 2 / .06 ** 2)) / sd ** 2; return math.sqrt(max(f(d - np.log10(s)) - f(d), 0)), f(d - np.log10(s)) - f(d)
P(f"{len(gal)} galaxies; errors at the last points with the halo light asks for, with the kindest halo, | theirs"); wx = 0
for th, mu in [(.5, float(z)) for z in (sys.argv[1:] or (5, 7, 8, 10))] + ([] if sys.argv[1:] else [(.4, 5.), (.4, 8.)]):
    for f in A0:
        if mu == 7: v = SV["%s|%g|7" % (f, th)]["fit"]
        elif th < .5: v = json.load(open(RP + "/_external_data/clr1_between/light_%g.json" % th))["fits"]["%s|%g" % (f, mu)]
        else: v = LT[f]["W"]["%g|%g" % (mu, th)]
        gl = gb / 2 + np.sqrt(gb ** 2 / 4 + gb * A0[f]); d = np.log10(go / gl); rM = np.sqrt(G * M / A0[f]); X = np.exp(np.interp(np.log10(M), MB + np.log10(v["N"]), np.log(v["X"]))); s, b, bc = [], [], 0
        for r, x, rm in zip(R, X, rM):
            i = int(np.argmin(abs(np.log(MT[:NM] / np.clip(mu / 1e3 * rm, MT[0], MT[NM - 1]))))); o = tab(th)[i]; k = np.flatnonzero(np.isfinite(o[:, 1])); j = k[np.argmin(abs(np.log(o[k, 6] / x)))]; y = r / rm; bc += y > o[j, 2]
            m1, chk = mass(o[j], MT[i], th, y); s.append(m1 / law(y)); wx = max(wx, abs(chk / o[j, 6] - 1)) if chk else wx
            if (o[k, 2] >= y).any(): b.append(1.)
            else: b.append(min([s[-1]] + [mass(o[q], MT[i], th, y)[0] / law(y) for q in k[np.r_[True, np.diff(o[k, 6]) != 0]]], key=lambda z: abs(math.log(z))))
        a, a2 = score(d, np.array(s)); c, c2 = score(d, np.array(b)); q = REF["%s|%g|%g" % (f, th, mu)]; P(f"  {f} theta {th:g} mu {mu:g}: {a:.3f}, {c:.3f} (chi-square less the plain law's {a2:+.2f}, {c2:+.2f}; beyond core {100*bc/len(s):.1f}, lowest pull {min(s):.2f}) | {q['light']:.3f}, {q['kind']:.3f}, {100*q['beyond']:.1f}")
P(f"largest miss of X found against the table: {wx:.4f}"); P("review; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(H + "/rotation_own.out", "w").write("\n".join(L) + "\n")
