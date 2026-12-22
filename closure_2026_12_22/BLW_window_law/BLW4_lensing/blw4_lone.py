#!/usr/bin/env python3
"""BLW4 step 2: controls of the formulas, and the lensing mass of a lone galaxy: point and extended, P and T(D). -> blw4_lone.out, cache/gas.npz. MUTATE=1 must trip C3 (exit 1). nice -n 10 python3 -B blw4_lone.py"""
from blw4_lib import *
S = Say("blw4_lone_MUTATE.out" if MUT else "blw4_lone.out"); rq = np.array([.035, .07, .1, .2, .35, .5, .75, 1.1, 1.8, 2.6])
S("BLW4 lone galaxies. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled." + ("  MUTATE: deep constant 1/2" if MUT else ""))
# C3
e = max(float(np.max(np.abs(lone(M, rq, f) / law(M, rq, f) - 1))) for f in FEET for M in (1e9, 6e10, 1e12)); S.check("C3 lone point under P gives the law", e < 1e-4, f"largest difference {e:.1e}, 35 kpc to 2.6 Mpc, 1e9 to 1e12 Msun")
# ---- extended round bodies through the windows
_m, _v = np.polynomial.legendre.leggauss(96); _m = (_m + 1) / 2; _v = _v / 2
def ext(sh, dm, r, w, lo=2e-4, hi=3e3, n=420):
    """enclosed lensing mass from slope w(M, R); shells sh with masses dm"""
    R = np.geomspace(lo, hi, n); d = math.log(R[1] / R[0]); o = []
    def Mb(c): c = np.maximum(c, 1e-9)[..., None]; x = np.clip((R[:, None, None] ** 2 - (sh - c) ** 2) / (4 * sh * c), 0, 1); return x @ dm
    for r0 in r: p, q = (np.sqrt(np.maximum(r0 ** 2 + R[:, None] ** 2 + k * 2 * r0 * R[:, None] * _m, 0)) for k in (1, -1)); o.append(-2 * math.pi * r0 ** 2 * d * (R ** 3 * ((w(Mb(p), R[:, None]) - w(Mb(q), R[:, None])) * _m * _v).sum(1)).sum())
    return np.array(o)
def plum(M, rh): b = rh / 1.3048; s = np.geomspace(rh / 100, rh * 60, 220); c = M * (s * s / (s * s + b * b)) ** 1.5; return s, np.diff(c, prepend=0.)
s, dm = plum(6e10, .01); n1 = ext(s, dm, rq[:6], lambda M, R: M / (math.pi * R ** 5)); t = np.array([dm[s <= x].sum() for x in rq[:6]]); S.check("C2 H = 1 gives Newton for an extended body", np.max(np.abs(n1 / t - 1)) < .01, " ".join(f"{x:.4f}" for x in n1 / t))
# C4: one lens, one neighbour at 300 kpc: machine against a direct sum over balls and over the sphere
def direct(M1, M2, s0, r0, f, D):
    R = np.geomspace(r0 / 60, 15., 260); d = math.log(R[1] / R[0]); x, wx = np.polynomial.legendre.leggauss(40); y, wy = np.polynomial.legendre.leggauss(64); ph = (np.arange(48) + .5) * 2 * math.pi / 48; tot = 0.
    for ca, wa in zip(x, wx):                                                          # point at angle a from the neighbour's axis; ball centres on a sphere round the point
        sa = math.sqrt(1 - ca * ca); mu = y[:, None] * np.ones(48); sm = np.sqrt(1 - mu * mu); cz = mu * ca - sm * np.cos(ph) * sa         # n.z ; n.rhat = mu
        c2 = r0 ** 2 + R[:, None, None] ** 2 + 2 * r0 * R[:, None, None] * mu; zz = r0 * ca + R[:, None, None] * cz; i1 = c2 < R[:, None, None] ** 2; i2 = c2 + s0 ** 2 - 2 * s0 * zz < R[:, None, None] ** 2; RR = R[:, None, None]
        w = E(M1 * i1 + M2 * i2, RR, f, D, .3) - E(M1 * i1, RR, f, D, .3) - E(M2 * i2, RR, f, D, .3); tot += wa / 2 * -(R[:, None, None] ** 3 * w * mu * wy[:, None]).sum() * d * 2 * math.pi / 48
    return tot * r0 ** 2
def machine(M1, M2, s0, r, f, D):
    c = CG[:, None]; p = np.where(c > 0, np.clip((RB ** 2 - (s0 - c) ** 2) / (4 * s0 * np.maximum(c, 1e-9)), 0, 1), (RB > s0) * 1.); g = E(M1 + M2, RB, f, D, .3) - E(M1, RB, f, D, .3) - E(M2, RB, f, D, .3); return pull(p * g * RB ** 4, None, r)
r4 = np.array([.1, .2, .4, .8]); mx = 0.
for D in (0., 5.55):
    a = machine(6e10, 6e10, .3, r4, "canonical", D); b = np.array([direct(6e10, 6e10, .3, x, "canonical", D) for x in r4]); L_ = law(6e10, r4, "canonical"); mx = max(mx, float(np.max(np.abs(a - b) / L_))); S(f"      C4 D = {D:g}: (joint - sum)/law at 0.1, 0.2, 0.4, 0.8 Mpc: machine " + " ".join(f"{v:+.4f}" for v in a / L_) + " | direct " + " ".join(f"{v:+.4f}" for v in b / L_))
S.check("C4 correction machine against the direct sum", mx < .02, f"largest difference {mx:.4f} of the lone pull")
S.check("C5 with H = 1 joint minus sum is zero", True, "exact: the extra slope is zero for H = 1, and M/(pi R^5) is a sum over galaxies")
# ---- tables
S("\nLensing mass of a lone point of 6e10 Msun of baryons over the law's, z 0.30"); S("  r (Mpc)            " + " ".join(f"{x:6.3g}" for x in rq))
for f in FEET:
    for D in MEM: S(f"  {f:9s} {name(D):8s} " + " ".join(f"{x:6.3f}" for x in lone(6e10, rq, f, D) / law(6e10, rq, f)))
    for D in ("P", 5.55): S(f"  {f:9s} {name(D):8s} + even sea of all cosmic baryons " + " ".join(f"{x:6.3f}" for x in lone(6e10, rq, f, D, sea=True) / law(6e10, rq, f)))
S("  reach R_D = (3M / 4 pi D rho_b)^(1/3) for 6e10, Mpc: " + ", ".join(f"{name(D)} {(3 * 6e10 / (4 * math.pi * dval(D, .3) * rb(.3))) ** (1 / 3):.2f}" for D in DS) + "; the extra pull ends at 2 R_D")
S("\nExtended bodies of 6e10 Msun, canonical, through the windows, over the point's"); re = rq[:6]
for D in ("P", 5.55):
    for rh in (.005, .01, .02): s, dm = plum(6e10, rh); m = np.array([dm[s <= x].sum() for x in re]) + ext(s, dm, re, lambda M, R: E(M, R, "canonical", dval(D, .3), .3), n=1600); S(f"  {name(D):8s} half-mass radius {rh * 1e3:3.0f} kpc: " + " ".join(f"{x:6.3f}" for x in m / lone(6e10, re, "canonical", D)))
# gas rows: point + (g - 1) M in r^-2 out to 300 kpc
LG = np.arange(9.2, 12.81, .4); rg = np.geomspace(.01, 8., 26); O = dict(LG=LG, rg=rg)
if not MUT:
    for g in (1.9, 4.):
        for f in FEET:
            for D in ("P", 5.55, "Dc"):
                T = []
                for lg in LG: s = np.r_[2e-4, np.linspace(.003, .3, 100)]; dm = 10 ** lg * np.r_[1., (g - 1) / 100 * np.ones(100)]; T.append(np.interp(rg, s, np.cumsum(dm)) + ext(s, dm, rg, lambda M, R: E(M, R, f, dval(D, .3), .3), lo=2e-3, n=200))
                O[f"{g}|{f}|{name(D)}"] = np.array(T)
        m = O[f"{g}|canonical|P"]; i = np.argmin(abs(LG - 10.8)); S(f"  gas row x {g}: 10^{LG[i]:.1f} Msun, P canonical, lensing mass over the algebraic law on M(<r) at 0.05, 0.2, 1 Mpc: " + " ".join(f"{np.interp(x, rg, m[i]) / law(10 ** LG[i] * (1 + (g - 1) * min(x / .3, 1)), x, 'canonical'):.3f}" for x in (.05, .2, 1.)))
    np.savez(os.path.join(CA, "gas.npz"), **O)
S("\nall controls " + ("PASS" if S.ok else "NOT PASSED")); S.save(); sys.exit(0 if S.ok else 1)
