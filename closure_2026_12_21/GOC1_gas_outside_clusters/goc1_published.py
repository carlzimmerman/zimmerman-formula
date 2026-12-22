#!/usr/bin/env python3
"""GOC1 part 3 and KA4: published measurements put through the same question. Numbers typed in from the papers' text and tables (sources in FROZEN_CRITERIA.md).
    python3 goc1_published.py -> goc1_published.out (10 s).   Printed, no word. kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import sys; sys.argv = ["x"]
from goc1 import *; from colossus.halo import mass_defs, profile_nfw, concentration; from scipy.optimize import least_squares, brentq
h = COS.h; rng = np.random.default_rng(4); MP = 1.6726219e-24; MS = 1.98841e33; MPC = 3.0856776e24
P("1. eROSITA stack of 680 clusters (2509.25317v2), median M500 2.6e14, z 0.15: density fit to gas mass")
def nH(x, n200m=None): f = lambda x: 10 ** -2.92 / ((x / 1.18) ** .389 * (1 + (x / 1.18) ** .739) ** ((5.69 - .389) / .739)); return f(x) * (1 if n200m is None else n200m / 2.3 / f(1.0))
def mgas(R, r200m, n200m=None, clump=None, r500=None):
    r = np.geomspace(1e-3, R, 1500); n = nH(r / r200m, n200m); n = n / np.where((r > r500) if clump == "outside" else (r > 0), 1.5, 1.0) if clump else n; return float(np.trapz(4 * np.pi * r ** 2 * n * MP / .71 * MPC ** 3 / MS, r))
Z = {}
for c200 in (3., 4., 5.):
    c5 = brentq(lambda c5: mass_defs.changeMassDefinition(2.6e14 * h, c5, .15, "500c", "200c")[2] - c200, 1., 6.); M2m, R2m, _ = mass_defs.changeMassDefinition(2.6e14 * h, c5, .15, "500c", "200m"); M2m /= h; R2m = R2m / h / 1e3; R5 = mass_defs.changeMassDefinition(2.6e14 * h, c5, .15, "500c", "500c")[1] / h / 1e3
    for lab, n in (("fit medians", None), ("n_tot(r200m) = 2.5e-5", 2.5e-5)):
        v = {k: (mgas(R5, R2m, n, k, R5) / (.158 * 2.6e14), mgas(R2m, R2m, n, k, R5) / (.158 * M2m)) for k in (None, "outside", "everywhere")}; sh = {k: (v[k][1] * M2m - v[k][0] * 2.6e14) / (M2m - 2.6e14) for k in v}; Z[c200, lab] = (v, sh, R5, R2m, M2m, c5)
        P(f"   c200 {c200:.0f}, {lab:22s}: r500 {R5:.2f}, r200m {R2m:.2f} Mpc, M200m/M500 {M2m / 2.6e14:.2f}. Share inside r500 / r200m: as measured {v[None][0]:.2f} / {v[None][1]:.2f}; density / 1.5 outside r500 {v['outside'][0]:.2f} / {v['outside'][1]:.2f}; / 1.5 everywhere {v['everywhere'][0]:.2f} / {v['everywhere'][1]:.2f}.  Shell r500 to r200m: {sh[None]:.2f} / {sh['outside']:.2f}")
for lab in ("fit medians", "n_tot(r200m) = 2.5e-5"):                                   # both normalisations printed: the paper's fit and its rounded density at r200m differ by 25 %
    v = Z[4., lab][0]["outside"]; g = abs(v[0] / .65 - 1) < .15 and abs(v[1] / .80 - 1) < .15; P(f"   Known answer ({lab}, density / 1.5 outside r500): their corrected 0.65 and 0.80, mine {v[0]:.2f} and {v[1]:.2f}: {'PASS' if g else 'FAIL'}")
P(f"   From their printed shares alone (0.65 inside r500, 0.80 inside r200m, M200m/M500 {Z[4., 'fit medians'][4] / 2.6e14:.2f}): shell share {(.80 * Z[4., 'fit medians'][4] - .65 * 2.6e14) / (Z[4., 'fit medians'][4] - 2.6e14):.2f}, that is {(.80 * Z[4., 'fit medians'][4] - .65 * 2.6e14) / (Z[4., 'fit medians'][4] - 2.6e14) / .65:.2f} times the share inside")
P("\nKA4. The same kind of cluster weighed by pressure (z 0.034-0.2, M500 1.3-11.6e14) against their X-ray density, shell 1 to 2 R500")
S = stack("real", "light", lohi=(1.3e14, 11.6e14), z=(.034, .2)); s = summary(fit(S)); st = summary(fit(S, turb=True)); P(line("pressure, thermal only", s)); P(line("pressure, turbulence bracket", st)); med = float(np.median(C["M5"][S.i])); P(f"      weighted mean M500 {s['M']:.2f}e14, median {med / 1e14:.2f}e14, z {s['z']:.3f}")
R5, R2m, c5 = Z[4., "fit medians"][2], Z[4., "fit medians"][3], Z[4., "fit medians"][5]; X = {}
for lab, n in (("fit medians", None), ("n_tot(r200m) = 2.5e-5", 2.5e-5)): X[lab] = (mgas(2 * R5, R2m, n) - mgas(R5, R2m, n)) / (CB * 2.6e14 * (nfwm(2., c5) - 1)); P(f"   X-ray density ({lab}), no clumping correction: shell share {X[lab]:.2f}; pressure over X-ray {s['s_out'] / X[lab]:.2f} +- {s['e_out'] / X[lab]:.2f} (with turbulence {st['s_out'] / X[lab]:.2f})")
for lab in X: r = s["s_out"] / X[lab]; P(f"   Known answer ({lab}): ratio {r:.2f}, wanted 0.67 to 1.15: {'PASS' if 1 / 1.5 <= r <= 1.15 else 'FAIL'}")
P("\n2. 25 groups (2608.17735), median M500 2.54e13, M200 3.69e13: gas 4.32 +- 0.42 % inside R500, 5.78 +- 0.69 % inside R200")
for rho in (0., .7):
    a, b = rng.multivariate_normal([4.32, 5.78], [[.42 ** 2, rho * .42 * .69], [rho * .42 * .69, .69 ** 2]], 200000).T; q = (b * 3.69 - a * 2.54) / (3.69 - 2.54); P(f"   errors {'independent' if rho == 0 else 'correlated 0.7'}: share inside {np.median(a) / 15.6:.2f}, shell R500 to R200 {np.median(q) / 15.6:.2f} +- {q.std() / 15.6:.2f} of the cosmic baryon share; shell above inside in {100 * (q > a).mean():.1f} % of draws")
P("\n3. kSZ over lensing around DESI galaxies (2609.22466v3; Zenodo 25099431): every free electron counted, no X-rays, no pressure")
TH = np.array([1, 1.625, 2.25, 2.875, 3.5, 4.125, 4.75, 5.375, 6.0]); e = [.74]
for t in TH: e.append(t * t / e[-1])
e = np.array(e); DAT = dict(BGS=dict(z=.26, k=.3164, f=[.1581, .1961, .2399, .3252, .3957, .5268, .6091, .6510, .6857], ef=[.0313, .0343, .0424, .0567, .0755, .1120, .1466, .1802, .2220], L=[7.596368, 4.784845, 3.555467, 2.889629, 2.502280, 1.982182, 1.699433, 1.539927, 1.374895], eL=[.233803, .207217, .190477, .156894, .140358, .140338, .113162, .106636, .105242]),
    LRG1=dict(z=.51, k=.5758, f=[.1549, .2914, .3818, .5233, .5063, .5834, .6203, .7625, .4957], ef=[.0375, .0438, .0539, .0788, .1010, .1615, .1891, .2911, .2691], L=[9.163853, 5.509163, 4.102210, 2.928131, 2.521716, 1.816081, 1.734317, 1.261873, 1.471143], eL=[.367504, .280675, .262272, .192945, .192183, .194376, .169409, .145051, .163686]))
RP = np.geomspace(1e-3, 9, 900); WF = np.gradient(RP)
def filt(S, a, b): w = np.where(RP < a, 2 * math.log(b / a), np.where(RP < b, 2 * np.log(b / RP) - 1, 0)) / (np.pi * (b * b - a * a)); return float(np.trapz(w * S * 2 * np.pi * RP, RP))
def nfw_shell(M, c5, R5c, a, b):
    """surface density [comoving M_sun/pc^2] on RP (comoving Mpc) of the part of an NFW halo between a and b R500; R5c = comoving R500"""
    l = np.r_[0, np.geomspace(1e-3, 12, 700)]; r = np.sqrt(RP[:, None] ** 2 + l[None, :] ** 2) / R5c; x = np.maximum(r, 1e-3); k = c5 * x; rho = 1 / (k * (1 + k) ** 2) * M * c5 ** 3 / (4 * np.pi * (math.log1p(c5) - c5 / (1 + c5)) * R5c ** 3); return 2 * np.trapz(rho * ((r >= a) & (r < b)), l, axis=1) / 1e12
rhom = COS.rho_m(0.0) * h ** 2 * 1e9
for lab, D in DAT.items():
    f, ef, L, eL = (np.array(D[k]) for k in ("f", "ef", "L", "eL")); E = e * D["k"]; w = 1 / ef ** 2; m0 = (w * f).sum() / w.sum(); x2 = ((f - m0) ** 2 * w).sum(); lr = np.log(TH); lb = (w * lr).sum() / w.sum(); sl = (w * (lr - lb) * f).sum() / (w * (lr - lb) ** 2).sum(); es = 1 / math.sqrt((w * (lr - lb) ** 2).sum()); from scipy.stats import chi2 as X2
    t2 = 2 * np.trapz(XI(np.sqrt(RP[:, None] ** 2 + np.r_[0, np.geomspace(.01, 100, 600)][None, :] ** 2)), np.r_[0, np.geomspace(.01, 100, 600)], axis=1) * rhom / 1e12 * COS.growthFactor(D["z"]) ** 2; T2 = np.array([filt(t2, a, b) for a, b in zip(E[:-1], E[1:])])
    def geo(lM): M = 10 ** lM; c5 = c500(M, D["z"]); R5c = mass_defs.changeMassDefinition(M * h, c5, D["z"], "500c", "500c")[1] / h / 1e3 * (1 + D["z"]); return M, c5, R5c
    def mod(q): M, c5, R5c = geo(q[0]); N = nfw_shell(M, c5, R5c, 0, 40); return np.array([filt(N, a, b) for a, b in zip(E[:-1], E[1:])]) + q[1] * T2 + 10 ** q[2] / 1e12 / (np.pi * E[:-1] * E[1:])
    o = least_squares(lambda q: (mod(q) - L) / eL, [13.0, 1.0, 10.8], bounds=([12, 0, 10.0], [14.5, 6, 11.6])); M, c5, R5c = geo(o.x[0]); y, ey = f * L, ef * L
    P(f"   {lab}: one share at all radii ({m0:.2f}) gives chi-square {x2:.1f} for 8, p {X2.sf(x2, 8):.1e}; the share rises by {sl:.2f} +- {es:.2f} per factor e in radius ({sl / es:.1f} sigma, diagonal errors)"); P(f"      lensing: M500 {M:.2e}, R500 {R5c:.2f} comoving Mpc, bias {o.x[1]:.1f}, chi-square {2 * o.cost:.1f}/6; apertures reach {E[1] / R5c:.1f} to {E[-1] / R5c:.1f} R500")
    for sh in ([0, 1, 2, 5], [0, 1.5, 5]):
        A = np.array([[filt(nfw_shell(M, c5, R5c, a, b), p, q) for p, q in zip(E[:-1], E[1:])] for a, b in zip(sh[:-1], sh[1:])]); d = y - o.x[1] * T2; F = (A / ey ** 2) @ A.T; V = np.linalg.inv(F); s_ = V @ (A @ (d / ey ** 2)); c2 = float((((d - s_ @ A) / ey) ** 2).sum()); dd = s_[1] - s_[0]; ed = math.sqrt(V[0, 0] + V[1, 1] - 2 * V[0, 1]); P(f"      gas shares in shells {sh} R500 (neighbours at the full share): " + ", ".join(f"{a:.2f} +- {math.sqrt(b):.2f}" for a, b in zip(s_, np.diag(V))) + f"; second minus first {dd:+.2f} +- {ed:.2f} ({dd / ed:.1f} sigma); chi-square {c2:.1f}/{9 - len(s_)}")
P("\n4. eRASS1 gas profiles split by cluster mass (2612.13134, 8 December 2026; found AFTER this lane's result). Their model evaluated from its printed equations and tables: rho_gas = phi(x) c rho_crit, c = [E(z)/E(z*)]^tau, tau broken linear in x")
from scipy.interpolate import CubicSpline
LX = np.log10([.02, .05, .1, .3, .7, 1, 2]); PH = CubicSpline(LX, [3.2, 2.9, 2.6, 2.2, 1.8, 1.5, .95], bc_type=((1, -.8), (1, -2.5))); phi = lambda x: 10 ** np.where(x < .02, 3.2 - .8 * (np.log10(x) - LX[0]), np.where(x > 2, .95 - 2.5 * (np.log10(x) - LX[-1]), PH(np.log10(np.clip(x, .02, 2)))))
EZ = lambda z: np.sqrt(.29 * (1 + z) ** 3 + .71); TR = {"lightest": (.12e15, .6, .5, -1.0, .7, 3.3), "second": (.38e15, .75, 1.35, -.3, .65, 1.85), "third": (1.2e15, .95, 3.0, -.1, .55, 1.1), "heaviest": (3.8e15, 1.35, 3.1, .15, .53, .4)}; tau = lambda x, t: np.where(x < t[4], t[2] * (x - t[4]) + t[5], t[3] * (x - t[4]) + t[5]); cf = lambda x, z, t: (EZ(z) / EZ(t[1])) ** tau(x, t)
P(f"   Their check values: tau at 2 R500 on the lightest track, 2 in the text, {float(tau(np.array(2.), TR['lightest'])):.2f} here"); x1, x2_ = np.geomspace(1e-3, 1, 3000), np.linspace(1, 2, 1000); fin = lambda z, t: 3 / 500 * np.trapz(phi(x1) * cf(x1, z, t) * x1 ** 2, x1); fsh = lambda z, t: 3 / 500 * np.trapz(phi(x2_) * cf(x2_, z, t) * x2_ ** 2, x2_)
P(f"   Gas fraction inside R500 at z 0: text 5 % (least massive) to 12 % (massive); here " + ", ".join(f"{k} {100 * fin(0.0, t):.1f} %" for k, t in TR.items())); ref = TR["third"]
for k, t in TR.items():
    M5 = mass_defs.changeMassDefinition(t[0] * h, concentration.concentration(t[0] * h, "vir", 0.0, model="diemer19"), 0.0, "vir", "500c")[0] / h
    for z in (.12,): c5 = c500(M5, z); a, b = fin(z, t) / .16, fsh(z, t) / (.16 * (float(nfwm(2., c5)) - 1)); P(f"   {k:9s} track (M500 about {M5:.1e}, z {z}): share inside R500 {a:.2f}, shell 1 to 2 R500 {b:.2f} ({b / 1.5:.2f} if the density there is 1.5 times too high from clumping), outside over inside {b / a:.2f}; gas density against the universal profile at 0.3, 0.7, 1, 1.5, 2 R500: " + " ".join(f"{float(cf(np.array(x), z, t)):.2f}" for x in (.3, .7, 1., 1.5, 2.)))
uni = 3 / 500 * np.trapz(phi(x1) * x1 ** 2, x1) / .16; P(f"   In their model every track starts on the universal profile (share inside R500 {uni:.2f}) and leaves it at z* = " + ", ".join(f"{t[1]} ({k})" for k, t in TR.items()) + ": light clusters had their gas until z 0.6 and lost it later, if that weakly supported track is right")
P("   Parameters set by hand by the authors, no errors given; the lightest track rests on two redshift bins and is called weakly supported; profiles usually end between 1 and 2 R500; clumping is not discussed. Same clusters as here, other method (X-ray emission instead of pressure).")
P("\n5. Two more counts of free electrons, read after this lane's result (numbers as printed there, nothing recomputed)")
P("   2507.14136 (DESI groups, mean virial mass about 2e13 M_sun; kSZ against CMB lensing): about 0.3 of the cosmic share inside R200m, no error printed; consistent with a full share beyond about 5 arcmin in the main sample, a modest shortfall in the extended one; the gas and mass profiles differ at small apertures by about 6.5 sigma")
P("   2510.12553v3 (Legacy Survey groups and clusters, kSZ): inside the virial radius 0.38 +- 0.11 below 1e14 M_sun/h, 0.8 +- 0.3 above; the arXiv listing still prints version 1's 0.21 +- 0.06. That the rest lies further out is argued there, not measured")
open(os.path.join(HERE, "goc1_published.out"), "w").write("\n".join(OUT) + "\n")
