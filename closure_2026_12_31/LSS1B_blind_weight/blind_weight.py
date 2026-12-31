"""LSS1B: blind second program. Spread of star speeds in 26 small satellites from a fixed recipe.
Run from the repository root:  python3 -B closure_2026_12_31/LSS1B_blind_weight/blind_weight.py
Units kpc, km/s, Msun.
"""
import os, re
import numpy as np
from scipy.integrate import quad, trapezoid
from scipy.optimize import brentq

G, A0, D0, EPS = 4.30197e-6, 3490.54, 0.0740741, 0.003
E1 = D0 / (1 - D0)
DEDGE = D0 + EPS * E1          # cold pull at the edge
GEDGE = E1 - DEDGE             # stars' pull at the edge
CUT = 60.0
HERE = os.path.dirname(os.path.abspath(__file__))
LIST = os.path.join(HERE, '..', '..', 'closure_2026_12_24',
                    'SDR1_satellites_under_the_drag', 'sdr1_list.out')
END = ("LSS1B; information only; adopts nothing; moves no gate word; kappa = 1/2, "
       "5.41 and L* FITTED; footings never pooled.")
out = []
def say(s=''):
    out.append(s); print(s)

# ---- the law at rest: E - D = g, D = max(D0, E/(1+E)) + eps E, solved in closed form
def law(g):
    g = np.asarray(g, float)
    flat = (g + D0) / (1 - EPS)                       # branch D = D0 + eps E
    b = g + EPS                                       # (1-eps) E^2 - (g+eps) E - g = 0
    bend = (b + np.sqrt(b * b + 4 * (1 - EPS) * g)) / (2 * (1 - EPS))
    E = np.where(g < GEDGE, flat, bend)
    return E, np.maximum(D0, E / (1 + E)) + EPS * E

# ---- stars
def stars(kind, Ms, Rh):
    """mass(r), density(r) (true normalisation), outer radius of the stars, scale"""
    if kind == 'hernquist':
        a = Rh / 1.8153
        f = (CUT / (CUT + 1))**2
        return (lambda r: Ms * np.minimum((r / (r + a))**2 / f, 1.0),
                lambda r: Ms / f * a / (2 * np.pi * r * (r + a)**3) * (r <= CUT * a * (1 + 1e-12)), CUT * a, a)
    a = Rh
    return (lambda r: Ms * r**3 / (r * r + a * a)**1.5,
            lambda r: 3 * Ms / (4 * np.pi * a**3) * (1 + (r / a)**2)**-2.5, 3000 * a, a)

def cold(body, kind, Ms, Rh):
    """returns (cold mass function on an ascending grid, end radius; 0 = none, inf = no end)"""
    mst, _, _, a = stars(kind, Ms, Rh)
    g = lambda r: G * mst(r) / (r * r * A0)
    raw = lambda r: law(g(r))[1] * A0 * r * r / G
    if body == 'N':
        return (lambda r: 0 * r), 0.0
    if body == 'F':
        return (lambda r: np.maximum.accumulate(raw(r))), np.inf
    if body == 'S':
        cap = DEDGE / GEDGE * Ms
        rend = brentq(lambda r: raw(r) - cap, 1e-6 * a, 1e6 * a, xtol=1e-14)
        return (lambda r: np.minimum(np.maximum.accumulate(raw(r)), cap)), rend
    # body L: out to the outermost radius with g >= edge
    rtop = 1e-9 * a if kind == 'hernquist' else a / np.sqrt(2)    # radius of the largest g
    if g(rtop) < GEDGE:
        return (lambda r: 0 * r), 0.0
    rend = brentq(lambda r: g(r) - GEDGE, rtop, 1e6 * a, xtol=1e-14)
    return (lambda r: np.maximum.accumulate(raw(np.minimum(r, rend)))), rend

# ---- aperture dispersion.  Isotropic Jeans: rho s^2(r) = int_r rho G M / x^2 dx.  The share of the
# shell r seen within R is 1 - sqrt(1 - R^2/r^2); exchanging the order leaves ONE integral with
# W(x) = (4 pi/3) [x^3 - (x^2-R^2)^(3/2)].
def aperture(kind, Ms, Rh, mcold, rend, n=20001):
    mst, rho, rout, a = stars(kind, Ms, Rh)
    r = np.geomspace(1e-7 * a, rout, n)
    extra = [x for x in (Rh, rend) if r[0] < x < rout]
    r = np.unique(np.concatenate([r, extra]))
    h = np.sqrt(np.maximum(r * r - Rh * Rh, 0))
    W = 4 * np.pi / 3 * (r**3 - h**3)
    share = 1 - h / r
    M = mst(r) + mcold(r)
    lr = np.log(r)
    num = trapezoid(rho(r) * G * M / r * W, lr)
    den = trapezoid(4 * np.pi * r**3 * rho(r) * share, lr)
    return np.sqrt(num / den)

def brute(kind, Ms, Rh, mcold, rend, nR=160, nz=1500):
    """independent: Jeans pressure tabulated by adaptive quadrature, then a plain (R,z) sum"""
    mst, rho, rout, a = stars(kind, Ms, Rh)
    # mcold through accumulate needs an array: a one-point array is the raw law (monotone here)
    M = lambda x: float(mst(x)) + float(np.ravel(mcold(np.array([x])))[0])
    rg = np.geomspace(1e-4 * a, rout, 400)
    P = np.zeros(len(rg))
    for i in range(len(rg) - 2, -1, -1):
        P[i] = P[i + 1] + quad(lambda x: float(rho(x)) * G * M(x) / x**2, rg[i], rg[i + 1])[0]
    R = Rh * (np.arange(nR) + 0.5) / nR                       # midpoints
    u = (np.arange(nz) + 0.5) / nz * np.arcsinh(rout / (1e-3 * a))
    z = 1e-3 * a * np.sinh(u); dz = 1e-3 * a * np.cosh(u) * (u[1] - u[0])
    rr = np.sqrt(R[:, None]**2 + z[None, :]**2)
    ok = rr < rout
    pr = np.interp(np.log(rr), np.log(rg), P) * ok
    w = R[:, None] * dz[None, :]
    num, den = (pr * w), (rho(rr) * ok * w)
    los = np.sqrt(num.sum(1) / den.sum(1))
    lit = den.sum(1)
    return np.sqrt(num.sum() / den.sum()), (los * lit).sum() / lit.sum()

# ---- the list
sats = []
for line in open(LIST):
    m = re.match(r'(\S+)\s+(classical|faint)\s+Rh ([\d.]+) kpc, spread ([\d.]+) \+- ([\d.]+), stars ([\d.e+]+) Msun', line)
    if m:
        sats.append((m[1], m[2], *map(float, m.groups()[2:])))
assert len(sats) == 26

say("LSS1B blind weight of 26 small satellites")
say(f"E1 = {E1:.7f}, edge pull of the stars = {GEDGE:.7f} a0, cap of body S = {DEDGE/GEDGE:.4f} Ms")
say("spreads in km/s; end = radius where the cold charge of L ends over Rh; cold/st = cold over stars inside 4/3 Rh, body L")
say(f"{'name':18s}{'class':10s}{'meas':>5s}{'err':>5s}{'L':>8s}{'S':>8s}{'F':>8s}{'off L':>8s}{'off S':>8s}{'off F':>8s}{'end':>9s}{'cold/st':>9s}{'L Plum':>8s}{'off Pl':>8s}{'endPl':>8s}")
pred = {k: [] for k in 'LSFP'}; ends = []; ratio = []; endsP = []
for name, cls, Rh, sig, err, Ms in sats:
    p = {}
    for b in 'LSF':
        mc, re_ = cold(b, 'hernquist', Ms, Rh)
        p[b] = aperture('hernquist', Ms, Rh, mc, re_)
        if b == 'L':
            r43 = np.array([4 * Rh / 3])
            ends.append(re_ / Rh)
            ratio.append(float(mc(r43)[0] / stars('hernquist', Ms, Rh)[0](r43)[0]))
    mc, re_ = cold('L', 'plummer', Ms, Rh)
    p['P'] = aperture('plummer', Ms, Rh, mc, re_); endsP.append(re_ / Rh)
    o = {k: (sig - p[k]) / np.hypot(err, 0.1 * p[k]) for k in p}
    for k in p: pred[k].append(p[k])
    say(f"{name:18s}{cls:10s}{sig:5.1f}{err:5.1f}{p['L']:8.3f}{p['S']:8.3f}{p['F']:8.3f}{o['L']:8.2f}{o['S']:8.2f}{o['F']:8.2f}"
        f"{ends[-1]:9.4f}{ratio[-1]:9.3f}{p['P']:8.3f}{o['P']:8.2f}{endsP[-1]:8.3f}")
meas = np.array([s[3] for s in sats]); er = np.array([s[4] for s in sats])
say()
for k, t in (('L', 'body L'), ('S', 'body S'), ('F', 'body F'), ('P', 'body L, Plummer stars')):
    q = np.array(pred[k]); off = (meas - q) / np.hypot(er, 0.1 * q)
    say(f"{t:24s} G = {np.median(np.log10(meas / q)):+.4f}   N3 = {int((abs(off) >= 3).sum())} of 26")
names = [s[0] for s in sats]
none = [n for n, e in zip(names, ends) if e == 0]
say(f"\nbody L, no cold charge: {len(none)} of 26: " + ', '.join(none))
say(f"Plummer row, no cold charge: {sum(e == 0 for e in endsP)} of 26")
say("body L, cold charge to at least 0.5 Rh AND cold >= stars inside 4/3 Rh: " +
    (', '.join(n for n, e, q in zip(names, ends, ratio) if e >= 0.5 and q >= 1) or 'none'))

# ---- checks
say("\nCHECKS")
def verdict(ok): return 'PASS' if ok else 'FAIL'
mc0, z0 = cold('N', 'hernquist', 1e6, 0.3)
a1 = aperture('hernquist', 1e6, 0.3, mc0, z0); b1, m1 = brute('hernquist', 1e6, 0.3, mc0, z0)
say(f"1  Hernquist alone, Ms 1e6, Rh 0.3: {a1:.5f} against brute force {b1:.5f}, off by {100*(a1/b1-1):+.3f} per cent (limit 1): {verdict(abs(a1/b1-1) < .01)}")
i = names.index('draco_1'); _, _, Rh, sig, err, Ms = sats[i]
for b in 'LSF':
    mc, re_ = cold(b, 'hernquist', Ms, Rh)
    a2 = aperture('hernquist', Ms, Rh, mc, re_); b2, m2 = brute('hernquist', Ms, Rh, mc, re_)
    say(f"1+ draco_1 body {b}: {a2:.5f} against brute force {b2:.5f}, off by {100*(a2/b2-1):+.3f} per cent: {verdict(abs(a2/b2-1) < .01)}"
        f"   (light-weighted mean of the spread itself instead of its square: {m2:.5f})")
g = np.geomspace(1e-6, 1e3, 200001); E, D = law(g)
r1 = abs(E - D - g).max(); r2 = abs(D - np.maximum(D0, E / (1 + E)) - EPS * E).max()
# a root finder that knows nothing of the closed form, on a coarse set
gg = np.geomspace(1e-6, 1e3, 91)
Er = np.array([brentq(lambda e: e - max(D0, e / (1 + e)) - EPS * e - x, 0, 2e3, xtol=1e-13, rtol=1e-14) for x in gg])
r3 = abs(law(gg)[0] / Er - 1).max()
say(f"2  law met: worst |E-D-g| = {r1:.1e}, worst |D - rule| = {r2:.1e}, closed form against a root finder {r3:.1e} (limit 1e-9): {verdict(max(r1, r2, r3) < 1e-9)}")
# SI, separate lines
GS, MSUN, KPC, A0S = 6.6743e-11, 1.98841e30, 3.0856776e19, 1.1312e-10
j = names.index('segue_1'); aS = 0.024 * KPC / 1.8153
pull = GS * 5.7e2 * MSUN / aS**2; edge = GEDGE * A0S
say(f"3a segue_1 in SI: stars' pull at the centre {pull:.3e} m/s^2 (x{(61/60)**2:.4f} with the cut at 60 a: {pull*(61/60)**2:.3e}), "
    f"edge {edge:.3e} m/s^2, ratio {pull/edge:.3f}; the program gives {'no ' if ends[j]==0 else ''}cold charge: {verdict((pull*(61/60)**2 >= edge) == (ends[j] > 0))}")
need = 4 * (9.6e3)**2 * 0.257 * KPC / GS / MSUN
r43 = np.array([4 * Rh / 3]); mc, re_ = cold('L', 'hernquist', Ms, Rh)
ms43 = stars('hernquist', Ms, Rh)[0](r43)[0]; has = ms43 + mc(r43)[0]
# the same body in SI: end of the cold charge and mass there, from the stars' pull alone
a = 0.257 * KPC / 1.8153; Mn = 6.0e5 * MSUN * (61 / 60)**2
re2 = np.sqrt(GS * Mn / edge) - a; x = min(re2, 4 * 0.257 * KPC / 3); gx = GS * Mn / (x + a)**2 / A0S
b = gx + EPS; Ex = (b + np.sqrt(b*b + 4*(1-EPS)*gx)) / (2*(1-EPS)); has2 = ((Ex - gx) * A0S * x * x / GS + Mn * (4/3/(4/3 + 1/1.8153))**2) / MSUN
s_w = np.sqrt(G * has / (4 * Rh)); s_p = pred['L'][i]
say(f"3b draco_1 inside 4/3 Rh: asked for by the measured spread {need:.3e} Msun; body L has {has:.3e} (SI lines {has2:.3e}); has/asked = {has/need:.3f}; "
    f"SI against program {100*(has2/has-1):+.3f} per cent (limit 0.5): {verdict(abs(has2/has-1) < .005)}")
say(f"   spread by M = 4 s^2 Rh/G from body L's mass {s_w:.3f} km/s against the Jeans value {s_p:.3f} (limit 15 per cent): {verdict(abs(s_w/s_p-1) < .15)}")
w = 0
for (n, c, Rh, sig, err, Ms), l, s, f in zip(sats, pred['L'], pred['S'], pred['F']):
    for b, v in zip('LSF', (l, s, f)):
        mc, re_ = cold(b, 'hernquist', Ms, Rh)
        w = max(w, abs(aperture('hernquist', Ms, Rh, mc, re_, 5001) / v - 1))
say(f"4  grid of 5001 against 20001 radii, largest change of any L, S, F spread: {w:.1e} (limit 1e-4): {verdict(w < 1e-4)}")
say(); say(END)
open(os.path.join(HERE, 'blind_weight.out'), 'w').write('\n'.join(out) + '\n')

# LSS1B; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
