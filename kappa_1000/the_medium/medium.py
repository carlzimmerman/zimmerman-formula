"""Waves with a direction at the point where they condense: the law they give, SPARC, and how exactly each premise must hold.
Lines: LINE_FIRST.md. Statistic and star weights as AG6B (read only). python3 medium.py; half a minute."""
import math, os, sys, pathlib
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / 'campaign_fresh_gravity'))
import CFG4_common as C4
Z32, Z52 = 2.6123753486854883, 1.3414872572509171
ZN = [2.6123753486854883, -1.4603545088095868, -0.20788622497735457, -0.025485201889833036, 0.008516928777850331, 0.0044410114862193, -0.003092170180]  # zeta(3/2 - k)
def L(t):
    """Bose function of order 3/2 at exp(-t)."""
    t = np.asarray(t, float); s = np.clip(t, 0, .5); a = -2 * math.sqrt(math.pi) * np.sqrt(s) + sum(z * (-s)**k / math.factorial(k) for k, z in enumerate(ZN))
    j = np.arange(1, 81); b = (np.exp(-np.clip(t, .5, 700)[..., None] * j) / j**1.5).sum(-1)
    return np.where(t < .5, a, b)
def k_(S): j = np.arange(1, int(2 * S) + 1); return 2 * math.sqrt(math.pi) * (j**1.5).sum() / (S * (2 * S + 1) * Z32)
def exact(h, S=1.0):
    j = np.arange(1, int(2 * S) + 1); return 1 - (j / S * L(np.asarray(h)[..., None] * j)).sum(-1) / ((2 * S + 1) * Z32)
TX = np.linspace(math.log(1e-10), math.log(700.), 3000); TAB = {S: np.log(exact(np.exp(TX), S)) for S in (.5, 1., 20.)}
def lean(h, S=1.0):   # from a table; the root below its edge
    h = np.asarray(h, float); return np.where(h < 1e-10, k_(S) * np.sqrt(np.clip(h, 0, None)), np.exp(np.interp(np.log(np.clip(h, 1e-10, 700.)), TX, TAB[S])))
print('table against the formula, largest miss', f'{max(np.abs(lean(np.logspace(-9, 2, 777), S) / exact(np.logspace(-9, 2, 777), S) - 1).max() for S in TAB):.0e}')
def total(u, c, S=1.0): return u + c * lean(u / (c * k_(S))**2, S)
def formb(u, c=1.0): b = u / c**2; return u + c * (-b + np.sqrt(b * b + 4 * b)) / 2
slope = lambda f, h: float((np.log(f(np.array([h * 1.1]))) - np.log(f(np.array([h / 1.1]))))[0] / (2 * math.log(1.1)))

print('G1. THE LAW AT WEAK PULLS')
print('   slope of the lean at h = 1e-6, 1e-5, 1e-4, 1e-3:', ' '.join(f'{slope(exact, h):.4f}' for h in (1e-6, 1e-5, 1e-4, 1e-3)), f'; factor k = {k_(1):.4f}')
# direct count of waves in a periodic box; energies |n|^2 (2 pi/B)^2, r3(m) = number of whole-number triples with squared length m
B = 1000.; top = int(30 * (B / 2 / math.pi)**2); r1 = np.zeros(top + 1); q = np.arange(1, int(top**.5) + 1); r1[0] = 1; r1[q * q] = 2
def add(r):
    o = r.copy()
    for m in q: o[m * m:] += 2 * r[:top + 1 - m * m]
    return o
r3 = add(add(r1)); e = np.arange(1, top + 1) * (2 * math.pi / B)**2
cnt = lambda gap: float((r3[1:] / np.expm1(e + gap)).sum()) / B**3 * (4 * math.pi)**1.5        # waves per thermal volume, lowest one left out
n0 = cnt(0.)
for h in (1e-3, 1e-2, 1e-1, 1.): d = 1 - (cnt(h) + 2 * cnt(2 * h)) / (3 * n0); print(f'   box count at h = {h:5.0e}: lean {d:.5f}, formula {float(exact(np.array([h]))[0]):.5f}, off by {abs(d / float(exact(np.array([h]))[0]) - 1):.1%}')
def box(gap, B):   # sum over j of exp(-j gap) (theta^3 - 1): the same count for a box of any size
    J = np.unique(np.concatenate([np.arange(1, 20001), np.round(np.logspace(math.log10(20001), math.log10(B * B), 4000))])).astype(float); a = J * (2 * math.pi / B)**2
    m = np.arange(1, 9)[:, None]; th = np.where(a > 1, 1 + 2 * np.exp(-a * m * m).sum(0), np.sqrt(math.pi / a) * (1 + 2 * np.exp(-math.pi**2 * m * m / a).sum(0)))
    y = np.exp(-J * gap) * (th**3 - 1); return float(y[:20000].sum() + (np.diff(J[19999:]) * (y[19999:-1] + y[20000:]) / 2).sum() - y[19999] / 2 + y[-1] / 2) / B**3 * (4 * math.pi)**1.5
print(f'   the same by another sum for this box: {box(0., B) / n0 - 1:+.1e}')
for B_ in (1e3, 1e4, 1e5): print(f'   box {B_:.0e}: off by ' + ', '.join(f'{(1 - (box(h, B_) + 2 * box(2 * h, B_)) / (3 * box(0., B_))) / float(exact(np.array([h]))[0]) - 1:+.2%} at h = {h:.0e}' for h in (1e-3, 1e-2, 1e-1)))
g1 = lambda t: -np.log(-np.expm1(-t))
def two(h):   # the same waves in two dimensions, same number per thermal area
    out = []
    for x in np.atleast_1d(h):
        lo, hi = -60., 5.
        for _ in range(60): m = (lo + hi) / 2; s = math.exp(m); lo, hi = (m, hi) if g1(s) + g1(s + x) + g1(s + 2 * x) > 3 * Z32 else (lo, m)
        s = math.exp(lo); a = g1(s), g1(s + x), g1(s + 2 * x); out.append((a[0] - a[2]) / sum(a))
    return np.array(out)
def off(h, eps):   # temperature over condensation temperature = 1 + eps
    f = (1 + eps)**1.5; out = []
    for x in np.atleast_1d(h):
        w = lambda s: f * float((L(np.array([s, s + x, s + 2 * x]))).sum())
        if w(0.) <= 3 * Z32: s = 0.; n = [f * float(L(x * j)) for j in (0, 1, 2)]; out.append(1 - (n[1] + 2 * n[2]) / (3 * Z32)); continue
        lo, hi = 0., 5.
        for _ in range(60): m = (lo + hi) / 2; lo, hi = (m, hi) if w(m) > 3 * Z32 else (lo, m)
        n = [f * float(L(lo + x * j)) for j in (0, 1, 2)]; out.append((n[0] - n[2]) / (3 * Z32))
    return np.array(out)
print(f'   sabotage: two dimensions, slope {slope(two, 1e-6):.3f}; held off the point by 10 per cent in temperature, slope {slope(lambda h: off(h, .1), 1e-6):.3f} (must not be 0.50)')

print('\nG2. SPARC, AG6B line: 0.110 dex or better, star weight 0.50 to 0.80, both footings')
G = C4.load_sparc(); U = np.round(np.arange(.30, 1.2001, .01), 2); K = 3.0857e19
idx = np.concatenate([np.full(len(q_['R']), i) for i, q_ in enumerate(G)]); col = lambda k: np.concatenate([q_[k] for q_ in G])
R, V, eV, Vg, Vd, Vb = col('R') * K, col('Vobs'), col('eV'), col('Vgas'), col('Vdisk'), col('Vbul')
GB = (np.sign(Vg)[:, None] * Vg[:, None]**2 + U * Vd[:, None]**2 + 1.4 * U * Vb[:, None]**2) * 1e6 / R[:, None]; GO = np.repeat(((V * 1e3)**2 / R)[:, None], len(U), 1)
OK = (GB > 0) & (GO > 0) & (V > 0)[:, None]; W = np.where(OK, (1 / (np.clip(eV, 1, None) / np.clip(V, 1, None))**2)[:, None], 0.)
lg, lo_ = np.log10(np.where(OK, GB, 1.)), np.log10(np.where(OK, GO, 1.)); tab = np.linspace(-9, 7, 6001)
def sse(law, a0):   # per galaxy and star weight
    r = lo_ - math.log10(a0) - np.interp(lg - math.log10(a0), tab, np.log10(law(10**tab))); s = W * r * r; return np.array([np.bincount(idx, s[:, i], len(G)) for i in range(len(U))]).T
wt = np.array([np.bincount(idx, W[:, i], len(G)) for i in range(len(U))]).T
def best(s, w=1.): m = (s * w).sum(0) / (wt * w).sum(0); i = int(np.argmin(m)); return math.sqrt(m[i]), U[i]
CS = np.round(np.arange(.30, 4.01, .05), 2); rng = np.random.default_rng(158); BEST = {}
for f in C4.FOOTS:
    a0 = C4.A0[f]; b = best(sse(formb, a0)); print(f'   {f}: form B {b[0]:.4f} at {b[1]:.2f} (AG6B: 0.1009 at 0.60 / 0.0994 at 0.55)')
    for S, name in ((1., 'three directions'), (.5, 'two'), (20., 'very many')):
        s = [sse(lambda u: total(u, c, S), a0) for c in CS]; r = [best(x) for x in s]; i = int(np.argmin([x[0] for x in r])); ok = [c for c, x in zip(CS, r) if x[0] <= .110 and .5 <= x[1] <= .8]
        D = []; SS = np.array(s)
        for _ in range(400):
            w = rng.multinomial(len(G), np.full(len(G), 1 / len(G))).astype(float); D.append(CS[int(np.argmin((np.einsum('g,cgu->cu', w, SS) / np.einsum('g,gu->u', w, wt)).min(1)))])
        q_ = np.percentile(D, (16, 50, 84)); print(f'      {name:16s}: best {r[i][0]:.4f} at star weight {r[i][1]:.2f}, c = {CS[i]:.2f} (galaxies drawn again {q_[0]:.2f} to {q_[2]:.2f}); passes for c = ' + (f'{min(ok):.2f} to {max(ok):.2f}' if ok else 'none'))
        if S == 1.: BEST[f] = CS[i]; one = r[list(CS).index(1.)]; print(f'      {"":16s}  with c = 1 as in form B: {one[0]:.4f} at {one[1]:.2f}')
u = np.logspace(-4, 3, 400)
for f in C4.FOOTS: d = np.log10(total(u, BEST[f]) / formb(u)); print(f'   {f}: whole pull against form B, largest difference {np.abs(d).max():.3f} dex at u = {u[np.abs(d).argmax()]:.2g}')

print('\nG3. HOW EXACTLY IT MUST SIT AT THE POINT (c = 1; whole pull off by 10 per cent)')
PL = (('disc edges', 1e-2), ('300 kpc from a galaxy', 5e-4), ('1 Mpc', 5e-5))
def limit(fun, u0):
    ref = float(total(np.array([u0]), 1.)[0]); lo, hi = -9., 0.
    for _ in range(40): m = (lo + hi) / 2; lo, hi = (m, hi) if abs(fun(10**m, u0) / ref - 1) < .1 else (lo, m)
    return 10**lo
warm = lambda s: (lambda ep, u0: u0 + float(off(np.array([u0 / k_(1)**2]), s * ep)[0]))
for n, u0 in PL: a, b = limit(warm(+1), u0), limit(warm(-1), u0); print(f'   {n:22s} u = {u0:.0e}: too warm by 1 part in {1/a:6.0f}, too cold by 1 part in {1/b:6.0f}')
print('\nG5. HOW EXACTLY PULL AND PUSH MUST CANCEL (what is left of the waves\' own pull)')
def left(ep, u0):
    lo, hi = 0., 1.   # largest root of x = lean(u + ep x); lean is concave, so there is one
    for _ in range(45): m = (lo + hi) / 2; lo, hi = (m, hi) if float(lean((u0 + ep * m) / k_(1)**2)) > m else (lo, m)
    return u0 + lo
for n, u0 in PL: print(f'   {n:22s} u = {u0:.0e}: 1 part in {1/limit(left, u0):6.0f}')
print('\nG4. GROWING SPACE. Temperature as (1+z)^2, number as (1+z)^3, so T over T_c stays; a0 = C^2 k^2 d/kT goes as n^2/T = (1+z)^4: at z = 1', 2**4, 'times larger')
print('\nG6, G7. WEIGHT AND HEAT')
for f, kap in (('canonical', .456), ('alt', .377)):
    a0 = C4.A0[f]; rho = C4.RHO_LAMBDA; s = 4 * math.pi / kap**2
    for c in (1., BEST[f]):
        arm = c * a0 / (4 * math.pi * C4.G_SI * rho); nT = c**3 * k_(1)**2; w = 2.5 * Z52 / Z32 * nT / s
        print(f'   {f:9s} c = {c:.2f}: arm at the density of dark energy {arm/C4.MPC:.0f} Mpc; density needed for arms of 1 kpc: {arm/C4.KPC:.1e} times that; heat n kT = {nT:.2f} against {s:.0f} for empty space; 1 + w = {w:.3f}')
