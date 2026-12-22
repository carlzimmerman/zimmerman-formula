"""RLH1: a starless hydrogen cloud held by the law on its own gas, no halo. Rules: CRITERIA.md. Usage: python3 -I rlh1.py [MUTATE]"""
import json, math, os, sys
import numpy as np
from scipy.interpolate import UnivariateSpline
from scipy.linalg import eigh
from scipy.stats import chi2, ncx2
H = os.path.dirname(os.path.abspath(__file__)); MUT = "MUTATE" in sys.argv; OUT = {}
G, KPC, NBAR, X, MU = 4.30091e-6, 3.0856775814913673e21, 10 ** -6.7, .752, .6                         # kpc, km/s, Msun; cm in a kpc
RHO = 1.6735e-24 / X * KPC ** 3 / 1.98892e33                                                          # Msun/kpc^3 for n_H = 1 per cm^3
CS2 = 1.380649e-23 / (MU * 1.67262e-27) / 1e6                                                         # (km/s)^2 per K
A0 = {k: v * KPC / 100 / 1e6 * (4 if MUT else 1) for k, v in (("canonical", 9.3603e-11), ("alt", 1.1312e-10))}   # (km/s)^2/kpc
UVB = {"HM01": (8.34e-14, 1.1e-3), "HM12": (2.27e-14, 5.1e-4), "FG09": (3.99e-14, 7.7e-4)}
tab = np.loadtxt(os.path.join(H, "gas_curve.tsv")); sp = UnivariateSpline(tab[:, 0], tab[:, 1], k=4, s=41 * .0035 ** 2)
LN = np.linspace(-7.6, .3, 4000) * math.log(10); lg = np.clip(LN / math.log(10), -8, 0); LT = sp(lg) + (LN / math.log(10) - lg) * -.05; GAM = 1 + np.where(LN > 0, -.05, sp.derivative()(lg))
TT = 10 ** LT; rms = float(np.sqrt(np.mean((sp(tab[:, 0]) - tab[:, 1]) ** 2)))
T_ = lambda ln: np.interp(ln, LN, TT)
g_ = lambda ln: np.interp(ln, LN, GAM)
def share(uvb, fit):                                                                                  # neutral share on the grid LN
    G0, ns = UVB[uvb]; n = np.exp(LN)
    f, m, b, a1, a2 = {"A": (.02, ns, 1.64, -2.28, -.84), "B": (.01, 10 ** -2.56, 2.83, -1.86, -.51), "C": (.01, 10 ** -2.94, 1.29, -3.98, -1.09)}[fit]
    ph = G0 * ((1 - f) * (1 + (n / m) ** b) ** a1 + f * (1 + n / m) ** a2); L = 315614 / TT
    al = 1.269e-13 * L ** 1.503 / (1 + (L / .522) ** .47) ** 1.923; co = 1.17e-10 * np.sqrt(TT) * np.exp(-157809 / TT) / (1 + np.sqrt(TT / 1e5))
    A, B = al + co, 2 * al + ph / n + co; return 2 * al / (B + np.sqrt(B * B - 4 * A * al)), al
def pull(M, r, a0): gN = G * M / r ** 2; return gN * (.5 + np.sqrt(.25 + a0 / np.maximum(gN, 1e-30)))
def solve(n0, a0, cut=0., feed=None, T0=None, nedge=NBAR, N=2600, r1=1200., steep=None):               # many clouds at once, outwards from the centre
    n0 = np.atleast_1d(n0).astype(float); cut = np.broadcast_to(cut, n0.shape); x = np.linspace(math.log(2e-3), math.log(r1), N); h = x[1] - x[0]; Y = np.empty((N, n0.size)); MM = np.empty_like(Y)
    le = math.log(nedge) if np.isscalar(nedge) else np.log(nedge); y = np.log(n0); r = math.exp(x[0]); w0 = 1. if feed is None else np.interp(y, LN, feed); M = 4 * math.pi / 3 * RHO * n0 * r ** 3 * w0 * (n0 > cut)
    def f(xx, y, M):
        r = math.exp(xx); cs = CS2 * (T_(y) * g_(y) if T0 is None else T0); w = 1. if feed is None else np.interp(y, LN, feed); n = np.exp(y); live = y > le
        return np.where(live, -r * pull(M, r, a0) / cs, 0), np.where(live & (n > cut), 4 * math.pi * r ** 3 * RHO * (n - (NBAR if T0 is None else 0)) * w, 0)
    for i in range(N):
        Y[i], MM[i] = y, M
        if i == N - 1: break
        a, A = f(x[i], y, M); b, B = f(x[i] + h / 2, y + h / 2 * a, M + h / 2 * A); c, C = f(x[i] + h / 2, y + h / 2 * b, M + h / 2 * B); d, D = f(x[i] + h, y + h * c, M + h * C)
        y = y + h / 6 * (a + 2 * b + 2 * c + d); M = M + h / 6 * (A + 2 * B + 2 * C + D)
    return np.exp(x), Y, MM
def nfw(M200, c, N=1500):                                                                             # gas at rest in a cold halo, weightless
    H0 = 67.77e-3; r2 = (2 * G * M200 / (200 * H0 ** 2)) ** (1 / 3); r = np.geomspace(2e-3, 600, N); m = lambda y: np.log1p(y) - y / (1 + y)
    pot = G * M200 / r2 * np.log1p(c * r / r2) / (r / r2) / m(c) / CS2; F = np.concatenate([[0], np.cumsum((TT[1:] * GAM[1:] + TT[:-1] * GAM[:-1]) / 2 * np.diff(LN))]); F -= np.interp(math.log(NBAR), LN, F)
    return r, np.interp(pot, F, LN), r2
TH = np.linspace(.004, 12, 1500)                                                                      # arcmin
ring = lambda a, fwhm: ncx2.cdf((a / (fwhm / 2.35482)) ** 2, 2, (TH / (fwhm / 2.35482)) ** 2) * 2 * TH / a ** 2
WV, WF, W9 = ring(26.3 / 60, 52.65 / 60), ring(1.0, 2.9), ring(.05, 59.2 / 60)
Z = np.concatenate([[0], np.geomspace(1e-3, 300, 420)]); RR = np.geomspace(4e-3, 60, 150); AM = lambda D: D * math.pi / 180 / 60 * 1e3   # kpc per arcmin
class Cloud:                                                                                          # what a telescope sees
    def __init__(s, r, lny, eta):
        s.r = r; nh = np.exp(lny) * np.interp(lny, LN, eta) * (lny > math.log(NBAR) + 1e-9); s.lr = np.log(r); q = np.sqrt(RR[:, None] ** 2 + Z[None] ** 2)
        s.N = 2 * KPC * np.trapezoid(np.interp(np.log(q), s.lr, nh, right=0), Z, axis=1) if hasattr(np, "trapezoid") else 2 * KPC * np.trapz(np.interp(np.log(q), s.lr, nh, right=0), Z, axis=1)
        dm = 4 * math.pi * r ** 3 * nh * X * RHO; s.cum = np.concatenate([[0], np.cumsum((dm[1:] + dm[:-1]) / 2 * np.diff(s.lr))]); s.M = s.cum[-1]
        T = T_(lny); s.T = float(np.sum((dm * T)[1:] * np.diff(s.lr)) / max(np.sum(dm[1:] * np.diff(s.lr)), 1e-30)); s.W = 2.35482 * math.sqrt(1.380649e-23 * s.T / 1.6735e-27) / 1e3
        s.N0 = s.N[0]; k = np.argmax(s.N < s.N0 / 2); s.fw = 2 * float(np.interp(-s.N0 / 2, -s.N[k - 1:k + 1], RR[k - 1:k + 1])) if k > 0 else 0.
    def seen(s, w, D): return float(np.sum(np.interp(TH * AM(D), RR, s.N, right=0) * w) * (TH[1] - TH[0]))
    def mass(s, R): return float(np.interp(math.log(R), s.lr, s.cum))
    def at(s, N): return float(np.interp(-math.log(N), -np.log(np.maximum(s.N, 1e8)), RR))
DATA = {"first": (1.72e19, .35e19, 3.52e18, .43e18, .160, .015, 30.7, 2.7), "second": (1.72e19, .35e19, 3.52e18, .43e18, .147, .010, 27.6, 2.0)}
DG = np.arange(1.6, 6.61, .1)
def table(clouds): return np.array([[(c.seen(WV, D), c.seen(WF, D), c.mass(5 * D / 3.6) / (2.36e5 * D * D), c.W) for D in DG] for c in clouds])     # clouds x distances x 4
def best(tb, par, data="first"):                                                                      # finest point on a grid refined 12 x 5
    d = DATA[data]; lt = np.log(np.maximum(tb, 1e-12)); pf = np.linspace(par[0], par[-1], 12 * (len(par) - 1) + 1); df = np.arange(DG[0], DG[-1], .02); from scipy.interpolate import RegularGridInterpolator as RGI
    v = np.exp(RGI((par, DG), lt)(np.stack(np.meshgrid(pf, df, indexing="ij"), -1))); terms = np.stack([((v[..., i] - d[2 * i]) / d[2 * i + 1]) ** 2 for i in range(4)] + [np.broadcast_to(((df - 3.6) / .7) ** 2, v.shape[:2])], -1)
    c = terms.sum(-1); i, j = np.unravel_index(np.argmin(c), c.shape); return float(c[i, j]), float(pf[i]), float(df[j]), [float(z) for z in v[i, j]], [round(float(z), 2) for z in terms[i, j]]
word = lambda p: "HOLDS" if p >= .05 else "FAILS" if p < .003 else "STRAINED"
def slope(gN, a0): y = a0 / gN; s = np.sqrt(.25 + y); return 1 - y / (2 * s * (.5 + s))                # dln g / dln g_N
def grow(r, rho, P, gr, kap, Gam):                                                                    # s^2 of the fastest radial mode; psi = r^2 * shift, no pressure change at the edge
    n = len(r); d = np.diff(r); mid = lambda q: (q[1:] + q[:-1]) / 2; k = mid(Gam * P / r ** 2) / d; K = np.zeros((n, n)); i = np.arange(n - 1); K[i, i] += k; K[i + 1, i + 1] += k; K[i, i + 1] -= k; K[i + 1, i] -= k
    w = np.zeros(n); w[:-1] += d / 2; w[1:] += d / 2; m = rho / r ** 2 * w; A = np.diag((2 + kap) * rho * gr / r ** 3 * w) - K; q = 1 / np.sqrt(m[1:]); return float(eigh(A[1:, 1:] * q[:, None] * q[None], eigvals_only=True, subset_by_index=[n - 2, n - 2])[0])
GYR = .977792
say = print; "rlh1" in sys.argv[0] and say("RLH1", "MUTATED (a0 times 4)" if MUT else "", f"| temperature curve smoothed, rms {rms:.4f} dex")
# ---- K1, K2: the authors' halo
say("\nK1 authors' halo (7.49e9 Msun, c 5.72, 3.6 Mpc); printed: mass 4.00e5 (3.38-5.07), N0 3.29e19 (1.98-5.50), VLA 1.48e19 (1.16-1.79), FAST 3.43e18 (2.97-3.79), width 27.3, 1e19 at 0.66, 1e18 at 1.5 kpc")
lim = [(4.00e5, 3.38e5, 5.07e5), (3.29e19, 1.98e19, 5.5e19), (1.48e19, 1.16e19, 1.79e19), (3.43e18, 2.97e18, 3.79e18), (27.3, 27.3, 27.3), (.66, .66, .66), (1.5, 1.5, 1.5)]; r, y, r2 = nfw(7.49e9, 5.72); K1 = {}
for fit in "ABC":
    c = Cloud(r, y, share("HM01", fit)[0]); v = [c.mass(5), c.N0, c.seen(WV, 3.6), c.seen(WF, 3.6), c.W, c.at(1e19), c.at(1e18)]; ok = [lo <= q <= hi or abs(q / p - 1) <= .25 for q, (p, lo, hi) in zip(v, lim)]; K1[fit] = (v, ok, sum(math.log(q / p) ** 2 for q, (p, _, _) in zip(v, lim)))
    say(f"  shielding fit {fit}: " + "  ".join(f"{q:.3g}{'' if o else ' (MISS)'}" for q, o in zip(v, ok)) + f"   n0 {math.exp(y[0]):.3g} per cm3, T {c.T:.3g} K")
FIT = min("ABC", key=lambda f: (-sum(K1[f][1]), K1[f][2])); say(f"  -> fit {FIT} used; K1 {'PASS' if all(K1[FIT][1]) else 'FAIL'}"); OUT["K1"] = {f: [K1[f][0], [bool(o) for o in K1[f][1]]] for f in K1}; OUT["fit"] = FIT
r, y, r2 = nfw(5e9, 11.4); c = Cloud(r, y, share("HM01", FIT)[0]); mg = float(np.sum((4 * math.pi * r ** 3 * RHO * np.exp(y))[1:] * np.diff(np.log(r)) * (r[1:] < r2))); k2 = [mg / 3e7, c.N0 / 1e20, c.at(1e18) / 1.25]
say(f"K2 5e9 Msun halo: gas inside r200 {mg:.3g} Msun, N0 {c.N0:.3g}, 1e18 at {c.at(1e18):.2f} kpc; ratios to the printed values {[round(q, 2) for q in k2]} -> {'PASS' if all(.5 <= q <= 2 for q in k2) else 'FAIL'}")
# ---- K3, K4: one temperature
r, Y, M = solve([1e-6], 2888.3 * 1e3, T0=1e4, nedge=1e-14, r1=3e5, N=5200); s4 = (CS2 * 1e4) ** 2; Mth = 81 * s4 / (4 * G * 2888.3e3); x0 = (3 * Mth / (4 * math.pi * RHO * 1e-6)) ** (1 / 3); th = -3 * np.log1p((r / x0) ** 1.5); sel = r < 8 * x0
say(f"K3 one temperature, weak pull: mass / theory {M[-1, 0] / Mth:.4f}, largest density error {float(np.max(np.abs(np.exp(Y[sel, 0] - math.log(1e-6) - th[sel]) - 1))):.4f}")
def iso(a0, con, T0=1e4, n0=1e-2, r1=400.):
    r, Y, M = solve([n0], a0, T0=T0, nedge=n0 / con, r1=r1, N=3000); k = Y[:, 0] > math.log(n0 / con) + 1e-9; r, y, M = r[k], Y[k, 0], M[k, 0]; ii = np.unique(np.linspace(0, len(r) - 1, 420).astype(int)); r, y, M = r[ii], y[ii], M[ii]
    rho = RHO * np.exp(y); gN = G * M / r ** 2; return grow(r, rho, rho * CS2 * T0, pull(M, r, a0), 2 * slope(gN, max(a0, 1e-12)), np.ones_like(r))
lo, hi = 8., 25.
for _ in range(16): md = (lo + hi) / 2; lo, hi = (md, hi) if iso(0., md) < 0 else (lo, md)
law = [iso(2888.3, q) for q in (10, 100, 1e3, 1e4)]; say(f"K4 Newton one-temperature sphere turns unstable at density contrast {(lo + hi) / 2:.2f} (known 14.04); law's sphere s^2 at contrasts 10 to 1e4: {['%.3g' % q for q in law]} -> {'PASS' if abs((lo + hi) / 28.08 - 1) < .01 and max(law) < 0 else 'FAIL'}")
# ---- the law
n0 = np.geomspace(2e-4, .6, 64); ln0 = np.log(n0); CUTS = np.array([0, 1e-6, 1e-5, 5.4e-5, 1e-4, 2e-4, 4e-4, 6.6e-4, 1e-3, 1.5e-3, 2e-3, 3e-3]); prof = {}
for ft, a0 in A0.items():
    r, Y, M = solve(np.tile(n0, len(CUTS)), a0, cut=np.repeat(CUTS, len(n0))); prof[ft] = (r, Y.reshape(len(r), len(CUTS), -1), M.reshape(len(r), len(CUTS), -1)); o = OUT[ft] = {}; Y0, M0 = prof[ft][1][:, 0], prof[ft][2][:, 0]
    cl = {u: [Cloud(r, Y0[:, k], share(u, FIT)[0]) for k in range(len(n0))] for u in UVB}; edge = np.array([r[np.argmax(Y0[:, k] <= math.log(NBAR) + 1e-6)] for k in range(len(n0))]); say(f"\n=== {ft}: the law on all the gas, no halo")
    say("  n0 per cm3   all gas Msun   edge kpc   hydrogen Msun   true centre column   patch width kpc   line width km/s")
    for k in range(4, 64, 5): c = cl["HM01"][k]; say(f"  {n0[k]:9.2e}   {M0[-1, k]:9.3g}   {edge[k]:7.1f}   {c.M:10.3g}   {c.N0:12.3g}   {c.fw:10.2f}   {c.W:10.1f}")
    o["line"] = [[float(n0[k]), float(M0[-1, k]), float(edge[k]), c.M, c.N0, c.fw, c.W] for k, c in enumerate(cl["HM01"])]; tb = {u: table(cl[u]) for u in UVB}
    for name, u, dt in (("main", "HM01", "first"), ("second data", "HM01", "second"), ("HM12", "HM12", "first"), ("FG09", "FG09", "first")):
        c2, p0, D, v, t = best(tb[u], ln0, dt); p = float(chi2.sf(c2, 3)); o[name] = dict(chi2=c2, n0=math.exp(p0), D=D, seen=v, terms=t, p=p, word=word(p))
        say(f"  {name:12s} best n0 {math.exp(p0):.3g}, distance {D:.2f} Mpc: VLA {v[0]:.3g}, FAST {v[1]:.3g}, flux {v[2]:.3f}, width {v[3]:.1f}; chi2 {c2:.2f} (terms {t}), p {p:.3g} -> {word(p)}")
    b = o["main"]; ip = lambda q: float(np.exp(np.interp(math.log(b["n0"]), ln0, np.log(q)))); cc = cl["HM01"]; o["cloud"] = dict(gas=ip(M0[-1]), edge=ip(edge), HI=ip(np.array([c.M for c in cc])), N0=ip(np.array([c.N0 for c in cc])), fw=ip(np.array([c.fw for c in cc])), T=ip(np.array([c.T for c in cc])))
    say(f"  best cloud: all gas {o['cloud']['gas']:.3g} Msun, edge {o['cloud']['edge']:.0f} kpc, hydrogen {o['cloud']['HI']:.3g}, true centre column {o['cloud']['N0']:.3g}, patch width {o['cloud']['fw']:.2f} kpc, T {o['cloud']['T']:.3g} K; word H {'FRAGILE ' if len({o[q]['word'] for q in ('main', 'second data', 'HM12', 'FG09')}) > 1 else ''}{b['word']}")
    # thin gas that does not feed; neutral gas alone
    o["cut"] = []; eta = share("HM01", FIT)[0]
    for j, ct in enumerate(CUTS):
        ks = [k for k in range(len(n0)) if n0[k] > 1.05 * ct]; tt = table([Cloud(r, prof[ft][1][:, j, k], eta) for k in ks]) if ct else tb["HM01"]; c2, p0, D, v, t = best(tt, ln0[ks] if ct else ln0); o["cut"].append((float(ct), c2, math.exp(p0), D))
    say("  gas thinner than n1 does not feed the law, n1: chi2 = " + ", ".join(f"{a:.2g}: {b_:.1f}" for a, b_, *_ in o["cut"]))
    r_, Yn, Mn = solve(n0, a0, feed=eta); c2, p0, D, v, t = best(table([Cloud(r_, Yn[:, k], eta) for k in range(len(n0))]), ln0); o["neutral only"] = (c2, math.exp(p0), D, v); say(f"  neutral gas alone feeds: chi2 {c2:.1f} at n0 {math.exp(p0):.3g}, D {D:.2f}: VLA {v[0]:.3g}, FAST {v[1]:.3g}, flux {v[2]:.3f}, width {v[3]:.1f}")
    # does it last?
    r_, Yb, Mb = solve([b["n0"]], a0, N=3000); k = Yb[:, 0] > math.log(NBAR) + 1e-9; q, y, m = r_[k], Yb[k, 0], Mb[k, 0]; ii = np.unique(np.linspace(0, len(q) - 1, 520).astype(int)); q, y, m = q[ii], y[ii], m[ii]
    n = np.exp(y); T = T_(y); rho = RHO * n; P = rho * CS2 * T; gr = pull(m, q, a0); kap = 2 * slope(G * m / q ** 2, a0); et = np.interp(y, LN, eta); al = np.interp(y, LN, share("HM01", FIT)[1]); ne = n * (1 - et)
    th = 1.5 * (ne + 1.0825 * n) * 8.617e-5 * T / (al * ne * ne * 5.) / 3.15576e16 / GYR; line = g_(y); s0 = grow(q, rho, P, gr, kap, line); say(f"  slowest squeeze exponent {line.min():.2f} to {line.max():.2f}; heating time {th[0] * GYR:.3g} Gyr at the centre, {float(np.interp(-1e-4, -n, th)) * GYR:.2g} at 1e-4 per cm3")
    if s0 <= 0: tau = tau0 = math.inf
    else:
        lo, hi = 0., math.sqrt(s0)
        for _ in range(30): s = (lo + hi) / 2; v2 = grow(q, rho, P, gr, kap, (line + 5 / 3 * s * th) / (1 + s * th)); lo, hi = (s, hi) if v2 > s * s else (lo, s)
        tau0 = GYR / math.sqrt(s0); tau = GYR / max((lo + hi) / 2, 1e-9)
    o["tau"] = (tau, tau0); sw = "LASTS" if tau > 13.8 else "SHORT-LIVED" if tau < 1.4 else "FADES"; o["S"] = sw; sl = float(np.interp(math.log(b["n0"]), (ln0[1:] + ln0[:-1]) / 2, np.diff(np.log(M0[-1])) / np.diff(ln0)))
    say(f"  growth time {tau:.3g} Gyr with the heating time, {tau0:.3g} Gyr if always on the curve -> S {sw}; total mass goes as centre density to the {sl:+.2f} (falling = no steady state)")
# ---- a cold halo on the same data
lm, lc = np.linspace(9.4, 10.3, 19), np.linspace(math.log(1.5), math.log(30), 17); eta = share("HM01", FIT)[0]; bestn = None
for cc in lc:
    cl = [];
    for a in lm: r, y, r2 = nfw(10 ** a, math.exp(cc)); cl.append(Cloud(r, y, eta))
    z = best(table(cl), lm); bestn = (z, math.exp(cc)) if bestn is None or z[0] < bestn[0][0] else bestn
(c2, a, D, v, t), cn = bestn; p = float(chi2.sf(c2, 2)); OUT["halo"] = dict(chi2=c2, p=p, M200=10 ** a, c=cn, D=D, seen=v, terms=t); say(f"\nCold halo, two free numbers: {10 ** a:.3g} Msun, concentration {cn:.1f}, {D:.2f} Mpc: VLA {v[0]:.3g}, FAST {v[1]:.3g}, flux {v[2]:.3f}, width {v[3]:.1f}; chi2 {c2:.2f} (terms {t}), p {p:.3g} -> {word(p)}")
json.dump(OUT, open(os.path.join(H, "rlh1_MUTATE.json" if MUT else "rlh1.json"), "w"), indent=1, default=float)
