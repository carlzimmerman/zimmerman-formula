#!/usr/bin/env python3
"""BLW6 parts 2 and 4: growth, and the trade-off by numbers.   nice -n 10 python3 -W ignore -B blw6_growth.py [MUTATE] -> blw6_growth[_MUTATE].out, .json
1 linear growth of two fluids, the cosmic mean in the balls: response of the pulls to a small wave, k 0.05 to 1 per Mpc (window weights as the coordinator's grow.py). 2 the trade-off: a well mixed web kept silent and a galaxy's outskirts at the same total Newton pull. 3 well mixed lumps above the switch. 4 a box with a lumpy web (lognormal, periodic): what the switch lets through at late times.
MUTATE: the reaction left out in part 1 (ordinary matter gains in law balls, the cold part keeps all of Newton's pull, so momentum is not conserved); the word of form B must change, exit 1. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from blw6_lib import *
import json
from scipy.integrate import solve_ivp
from scipy.special import spherical_jn
M_ = MUT; import blw6_lib as B6
if M_: B6.MUT = False; B6._e = B6._u * B6.H1(B6._u); B6._E = np.concatenate([[0], np.cumsum(.5 * (B6._e[1:] + B6._e[:-1]) * np.diff(B6._u))]) + B6._e[0] * B6._u[0] * 2 / 3; B6._le, B6._lE = np.log(B6._e), np.log(B6._E); B6.J = int(np.argmax(B6._e)); B6.ETOP = float(B6._e[B6.J]); B6._lc = np.linspace(math.log(B6._e[0]), math.log(B6.ETOP), 6000); B6._r1 = np.interp(B6._lc, B6._le[:B6.J + 1], B6._lu[:B6.J + 1]); B6._r2 = np.interp(B6._lc, B6._le[B6.J:][::-1], B6._lu[B6.J:][::-1])          # the law is right in this script's MUTATE; only the reaction goes
OUT, BAD, RES = [], [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
Om, OL, Or, H0 = .315, .685, 9.2e-5, 67.4e3 / (1e3 * KPC); fb = .0493 / .315; X0 = 1 / fb - 1
E_ = lambda a: math.sqrt(Or * a ** -4 + Om * a ** -3 + OL)
P(f"BLW6 growth and the trade-off{' MUTATE (the reaction on the cold part left out)' if M_ else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
q = np.exp(np.linspace(math.log(1e-3), math.log(300), 1500)); wq = spherical_jn(1, q) ** 2; wq /= wq.sum()
def resp(F, k, a, foot):
    """2 x 2: pull on (ordinary, cold) from (ordinary, cold) contrast weighted with its share, over Newton's. Balls hold the mean"""
    R = q / k * a * 1e3; ub = GK * 4 * math.pi / 3 * RHOB0 * a ** -3 * R / A0[foot]; uc = X0 * ub; h = 1e-3; d = lambda u: (e(u * (1 + h)) - e(u * (1 - h))) / (2 * h * u); m1, _ = roots(uc); e1 = d(m1)
    if F == "A": o = (1 + d(ub), 1, 1, 1)
    elif F == "B": L = e(ub) > uc; o = (1 + L * d(ub), 1. - L, 1. - L, 1 + L / np.maximum(e1, 1e-9))
    else: L = ub ** 2 / 2 + E(ub) > (ub + uc) ** 2 / 2; o = (np.where(L, 1 + d(ub), 1), 1. - L, 1. - L, 1. - L)
    if M_ and F == 'B': o = (o[0], o[1], 1, 1)
    return [(wq * v).sum() for v in o]
def grow(F, k, foot, ai=1 / 1090., zs=(2, 0)):
    la = np.linspace(math.log(ai), 0, 60); T = np.array([resp(F, k, math.exp(x), foot) if F else (1, 1, 1, 1) for x in la])
    def rhs(x, y): a = math.exp(x); q_ = E_(a); dl = (-4 * Or * a ** -4 - 3 * Om * a ** -3) / (2 * q_ * q_); f = 1.5 * Om * a ** -3 / q_ ** 2; t = [np.interp(x, la, T[:, j]) for j in range(4)]; return [y[1], -(2 + dl) * y[1] + f * (t[0] * fb * y[0] + t[1] * (1 - fb) * y[2]), y[3], -(2 + dl) * y[3] + f * (t[2] * fb * y[0] + t[3] * (1 - fb) * y[2])]
    s = solve_ivp(rhs, (math.log(ai), 0), [1e-6, 0, 1e-3, 1e-3], rtol=1e-7, atol=1e-13, dense_output=True); return np.array([(lambda y: (fb * y[0] + (1 - fb) * y[2], y[0]))(s.sol(-math.log(1 + z))) for z in zs])
P("\n== 1. Linear growth, the mean counted. Line: total matter within 2 per cent at k 0.05 and 0.2, z 2 and 0")
P("   with a switch every ball of a web with contrast 1 + delta < D is Newton's: pulls, waves and growth are standard exactly, by construction (Lean: mix_silent)."); WORD = {}
for f in FEET:
    for F in FORMS:
        o = []
        for k in (.05, .2, 1.): y, s = grow(F, k, f), grow(None, k, f); r_ = y / s - 1; o.append((k, r_[0, 0], r_[1, 0], r_[1, 1]))
        ok = max(abs(v) for k, a, b, c in o[:2] for v in (a, b)) <= .02; RES[f"growth|{f}|{F} D none"] = [list(map(float, v)) for v in o]; WORD[f, F] = ok; P(f"[{f}] {F} D none: " + "; ".join(f"k {k}: matter z 2 {100 * a:+.0f}, z 0 {100 * b:+.0f} per cent (ordinary {100 * c:+.0f})" for k, a, b, c in o) + f" -> {'GROWTH HOLDS' if ok else 'GROWTH FAILS'}")
P("   any D from 6 up: GROWTH HOLDS (linear)")
if M_: bad = not WORD["canonical", "B"]; P(f"MUTATE: without the reaction B reads {'GROWTH FAILS: the word changed' if bad else 'the same'}"); open(os.path.join(HERE, "blw6_growth_MUTATE.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if bad else 0)
P("\n== 2. The trade-off. OVL1: with a local field energy, if the mix feels no extra pull at a total Newton pull N, no galaxy with less ordinary matter does at that N.\n   Here form B with a switch D at z 0: the web below contrast D feels nothing at any N. Round a galaxy with its counted halo (point of ordinary matter), at radius r:")
r = np.array([5, 10, 20, 40, 60, 100, 150, 200, 300, 450, 700.]); P(f"   r in kpc {r.astype(int).tolist()}")
for f in FEET:
    for Mb in (1e9, 1e10, 6e10):
        sh = shells(m200(Mb), 0.); S = Round(r, point=Mb, cs=sh[0], cm=sh[1]); b, c = GK * Mb / r ** 2, GK * coldin(m200(Mb), r, 0.) / r ** 2; N = b + c; P(f"[{f}] {Mb:.0e}: total Newton pull N / a0 {(N / A0[f]).round(4).tolist()}; share of ordinary matter {(b / N).round(3).tolist()}")
        for D in (6, 20, 60, 200): xb, xc = S.pull("B", D, f); x = xb / N; ok = (x > .02) & (b / N < fb); P(f"      D {D}: extra pull on light over N {x.round(3).tolist()}; both at once (extra above 2 per cent, share below the cosmic {fb:.3f}) at r {r[ok].astype(int).tolist()} kpc, N/a0 {(N / A0[f])[ok].round(4).tolist()}"); RES[f"fork|{f}|{Mb:.0e}|{D}"] = x.tolist()
P("\n== 3. Well mixed lumps (ordinary matter spread like the cold, NFW, cosmic share) are not silent once they are dense: extra on light over N at 0.25, 0.5, 1, 1.5, 2 R200")
for f in FEET:
    for M in (1e10, 1e11, 1e12, 1e13, 1e14):
        R2 = par(M, 0.)[1]; x = np.array([.25, .5, 1, 1.5, 2]) * R2; sh = shells(M, 0.); S = Round(x, bs=sh[0], bm=sh[1] / X5, cs=sh[0], cm=sh[1]); N = GK * coldin(M, x, 0.) * (1 + 1 / X5) / x ** 2; P(f"[{f}] {M:.0e}: N/a0 {(N / A0[f]).round(4).tolist()}; " + "; ".join(f"D {D or 'none'} {(S.pull('B', D, f)[0] / N).round(2).tolist()}" for D in (0, 20, 200)))
P("\n== 4. A lumpy web in a box (lognormal, 128^3 cells, ordinary matter mixed; balls of 14 sizes from 1 cell to a quarter box; z 0). Response of the pulls along Newton's for the longest waves; 1 = Newton")
def web(L, n, sig, seed):
    k = 2 * math.pi * np.fft.fftfreq(n, L / n); kz = 2 * math.pi * np.fft.rfftfreq(n, L / n); km = np.sqrt(k[:, None, None] ** 2 + k[None, :, None] ** 2 + kz ** 2); km[0, 0, 0] = 1; g = np.random.default_rng(seed).normal(size=(n,) * 3); h = .674; Q = km / (Om * h * h); Pk = km ** .965 * (np.log(1 + 2.34 * Q) / (2.34 * Q) * (1 + 3.89 * Q + (16.1 * Q) ** 2 + (5.46 * Q) ** 3 + (6.71 * Q) ** 4) ** -.25) ** 2; fk = np.fft.rfftn(g) * np.sqrt(Pk); fk[0, 0, 0] = 0; d = np.fft.irfftn(fk, s=(n,) * 3); d *= sig / d.std(); return np.exp(d - sig ** 2 / 2) / np.exp(d - sig ** 2 / 2).mean(), km
GF = lambda z: (lambda y: y[1, 0] / y[0, 0])(grow(None, .2, None, zs=(0, z)))
def box(L, sig, z, foot, Ds, excess=False):
    """{D: response (ordinary, cold)} of the longest waves; the web's spread at z 0 is sig, scaled back by linear growth"""
    rho, km = web(L, 128, sig * GF(z), 3); rk = np.fft.rfftn(rho - 1); cell = L / 128; low = (km < 2.01 * 2 * math.pi / L) & (abs(rk) > 0); Rs = np.geomspace(cell, L / 4, 14); dl = math.log(Rs[1] / Rs[0]); U1 = GK * 4 * math.pi / 3 * RHOB0 * (1 + z) ** 3 * 1e3 / (1 + z) / A0[foot]; num = {D: [0., 0.] for D in Ds}          # comoving Mpc
    for R in Rs:
        x = km * R; Wk = 3 * (np.sin(x) - x * np.cos(x)) / x ** 3; m = np.maximum(1 + np.fft.irfftn(rk * Wk, s=rho.shape), 1e-6); ub = U1 * R * (np.maximum(m - 1, 1e-9) if excess else m)
        for D in Ds:
            X = ex("B", ub, X5 * ub, D * U1 * R)
            for i in (0, 1): num[D][i] = num[D][i] + dl * R * Wk[low] * np.fft.rfftn(X[i])[low]          # potential of the extra pull, (4 a0/3) Int dlnR R W_R X
    fine = np.geomspace(1e-3, 3e3, 900); df = math.log(fine[1] / fine[0]); W2 = lambda x: np.where(x > 1e-2, 3 * (np.sin(x) - x * np.cos(x)) / x ** 3, 1.) ** 2; nk = np.array([(df * W2(kk * fine) * fine ** 2).sum() * (1 + X5) * U1 for kk in km[low]]) * rk[low]
    return {D: [1 + float((num[D][i] * np.conj(nk)).real.sum() / (abs(nk) ** 2).sum()) for i in (0, 1)] for D in Ds}, rho
for L, sig in ((60., 1.6), (25., 2.0)):
    for f in FEET:
        o, rho = box(L, sig, 0., f, (0, 6, 20, 200))
        if f == "canonical": P(f"   box {L:.0f} Mpc, spread of ln density {sig}: densest cell {rho.max():.0f}; matter in cells above contrast 6, 20, 200: {[round(100 * float(rho[rho > D].sum() / rho.sum()), 1) for D in (6, 20, 200)]} per cent; waves used k <= {2.01 * 2 * math.pi / L:.2f} per Mpc")
        RES[f"box|{f}|{L:.0f}"] = {str(k): v for k, v in o.items()}; P(f"[{f}] box {L:.0f}: " + "; ".join(f"D {D or 'none'}: on ordinary matter {v[0]:.3f}, on cold {v[1]:.3f}" for D, v in o.items()))
P("   Growth at k 0.2 with the responses of the 60 Mpc box at z 0, 0.5, 1, 2, 4, 8 (both kinds pulled alike by the total; harder reading, post hoc, DEPARTURES.md)")
for f, exc in [(f, False) for f in FEET] + [(f, True) for f in FEET]:
    if exc and f == FEET[0]: P("   The same for the island reading: the law reads only what a ball holds above the cosmic mean (nothing where it holds less). Not a candidate; information, because the lenses like it")
    zz = (0., .5, 1., 2., 4., 8.); o = [box(60., 1.6, z, f, (0,) if exc else (0, 6, 20), exc)[0] for z in zz]
    for D in (0,) if exc else (0, 6, 20):
        T = np.array([q_[D] for q_ in o]); la = -np.log(1 + np.array(zz))[::-1]
        def rhs(x, y): a = math.exp(x); q_ = E_(a); dl = (-4 * Or * a ** -4 - 3 * Om * a ** -3) / (2 * q_ * q_); g = 1.5 * Om * a ** -3 / q_ ** 2; t = [np.interp(x, la, T[::-1, j], left=T[-1, j]) for j in (0, 1)]; s_ = fb * y[0] + (1 - fb) * y[2]; return [y[1], -(2 + dl) * y[1] + g * t[0] * s_, y[3], -(2 + dl) * y[3] + g * t[1] * s_]
        s = solve_ivp(rhs, (-math.log(9.), 0), [1e-2] * 4, rtol=1e-8, dense_output=True); T0 = T; T = np.ones_like(T); s0 = solve_ivp(rhs, (-math.log(9.), 0), [1e-2] * 4, rtol=1e-8, dense_output=True); m = lambda y: fb * y[0] + (1 - fb) * y[2]; v = [m(s.sol(x)) / m(s0.sol(x)) - 1 for x in (-math.log(3), 0.)]; vb = s.sol(0.)[0] / s0.sol(0.)[0] - 1; ok = max(map(abs, v)) <= .02; RES[f"boxgrowth|{f}|{D}{'|excess' if exc else ''}"] = v + [vb]; nm_ = 'island reading' if exc else 'D ' + str(D or 'none'); P(f"[{f}] {nm_}: response z 0 {T0[0].round(3).tolist()}, z 2 {T0[3].round(3).tolist()}; matter z 2 {100 * v[0]:+.1f}, z 0 {100 * v[1]:+.1f} per cent (ordinary {100 * vb:+.0f}) -> {'HOLDS' if ok else 'FAILS'}")
P(f"\nchecks failed: {BAD}"); json.dump(RES, open(os.path.join(HERE, "blw6_growth.json"), "w"), indent=0, default=float); open(os.path.join(HERE, "blw6_growth.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
