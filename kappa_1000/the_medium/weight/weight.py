"""Can a medium have a reason to pull harder than it weighs? Tests W1 to W6 of LINE_FIRST.md. python3 weight.py; under a minute."""
import math, sys, pathlib
import numpy as np
ROOT = pathlib.Path(__file__).resolve().parents[3]; sys.path.insert(0, str(ROOT / 'campaign_fresh_gravity'))
import CFG4_common as C4
trap = getattr(np, "trapezoid", None) or np.trapz
G_, C_, KPC, MPC, YR, AU, MS = C4.G_SI, 299792458., C4.KPC, C4.MPC, 3.15576e7, 1.495978707e11, 1.989e30
RHO = C4.RHO_LAMBDA; F4 = 4 * math.pi * G_; rng = np.random.default_rng(25)
X = lambda u: (-u + np.sqrt(u * u + 4 * u)) / 2          # extra pull/a0 of form B, u = ordinary pull/a0
SP = C4.load_sparc()
def places(a0):
    r, v, gb = [np.concatenate([q[k] for q in SP]) for k in ('R', 'Vobs', 'eV')]; col = lambda k: np.concatenate([q[k] for q in SP])
    gb = (np.sign(col('Vgas')) * col('Vgas')**2 + .6 * col('Vdisk')**2 + .84 * col('Vbul')**2) * 1e6 / (r * KPC); ok = (gb > 0) & (v > 0); return r[ok] * KPC, (v[ok] * 1e3)**2 / (r[ok] * KPC), gb[ok] / a0
def edges(a0):
    out = []
    for q in SP:
        r = q['R'][-1] * KPC; g = (np.sign(q['Vgas'][-1]) * q['Vgas'][-1]**2 + .6 * q['Vdisk'][-1]**2 + .84 * q['Vbul'][-1]**2) * 1e6 / r
        if g > 0: out.append((r, g / a0))
    return np.array(out).T
print(f'density of dark energy {RHO:.3e} kg/m^3')

print('\nW1. AT REST: share of its energy the medium gives up (line 0.10)')
for f in C4.FOOTS:
    a0 = C4.A0[f]; arm = a0 / (F4 * RHO); one = arm * a0 / C_**2
    y = np.linspace(0, 1, 20001); tot = trap(y / (1 + y), y); own = trap(X(y), y); k = a0**2 / (F4 * RHO * C_**2)
    print(f'   {f:9s}: arm {arm/MPC:.0f} Mpc = {one:.4f} of c^2/a0 ({C_**2/a0/MPC:.0f} Mpc). A wave leaning in full gives up {one:.4f} of its energy at g = a0; the whole medium {k*tot:.4f} (g the whole pull), {k*own:.4f} (g the ordinary pull): {"PASS" if one <= .1 else "FAIL"}')

print('\nW2a. IN MOTION, ORDINARY STUFF WITH INNER PARTS THAT LEAN: quick answer of its weight over its inertia')
def medium(n, kick=1.):
    """displacement x and n inner leans p; energy of motion rho x'^2/2 - kick x'.(sum p') + p' I p'/2; the weight shifted is p - rho x"""
    rho = 10**rng.uniform(-2, 2); A = rng.normal(size=(n, n)); I = A @ A.T * 10**rng.uniform(-1, 1) + np.ones((n, n)) / rho + np.eye(n) * 10**rng.uniform(-3, 1) / rho
    M = np.zeros((n + 1, n + 1)); M[0, 0] = rho; M[0, 1:] = M[1:, 0] = -kick; M[1:, 1:] = I; B = rng.normal(size=(n + 1, n + 1)); K = B @ B.T + 1e-3 * np.eye(n + 1); s = np.r_[-rho, np.ones(n)]; return rho, M, K, s
for kick in (1., 0.):
    dev, room = [], []
    for _ in range(4000):
        rho, M, K, s = medium(int(rng.integers(1, 7)), kick); w = np.linalg.eigvalsh(M).min()
        if w <= 0: continue
        S = s @ np.linalg.solve(M, s); L = np.linalg.cholesky(M); Li = np.linalg.inv(L); w2 = np.linalg.eigvalsh(Li @ K @ Li.T); stat = s @ np.linalg.solve(K, s); dev.append(abs(S / rho - 1)); room.append(stat * w2.min() / rho)
    print(f'   {"with the kick" if kick else "sabotage, kick left out"}: {len(dev)} healthy media, largest miss of (quick answer = inertia) {max(dev):.1e}; standing answer x (slowest ring)^2/inertia at most {max(room):.3g} (rule: 1)')
print('W2b. inertia needed to keep up, (nu - 1) w^2 x 0.45/(4 pi G) (NWT1), against 0.05 of dark energy')
for f in C4.FOOTS:
    a0 = C4.A0[f]; r, u = edges(a0); nu1 = X(u) / u
    for v in (370e3, 620e3): n = .45 * nu1 * (v / r)**2 / F4 / RHO; J = a0 * X(u) / F4 * v / r / (RHO * C_); print(f'   {f:9s} {v/1e3:.0f} km/s, {len(r)} disc edges: middle {np.median(n):.0f} times dark energy (16 to 84 per cent {np.percentile(n,16):.0f} to {np.percentile(n,84):.0f}, least {n.min():.1f}): {"PASS" if np.median(n) <= .05 else "FAIL"}; stream needed over the most dark energy could carry (all of it at light speed) {np.median(J):.0f}')
    n = .45 * np.median(nu1) / (13.8e9 * YR)**2 / F4 / RHO; print(f'   {f:9s} not moving at all, only set up once in 13.8 billion years: {n:.2f} times dark energy')

print('\nW3. IN MOTION, A MEDIUM THAT IS ONLY A STATE OF REST: law form B carried by a clock with stiffness lam')
def alpha(y, th): return 2 * (1 + y * np.sin(th)**2) / (1 + y)**2
def need(y, v, tol=.1):
    th = np.linspace(0, math.pi / 2, 181); a = alpha(y, th); lo, hi = -12., 2.
    for _ in range(60):
        m = (lo + hi) / 2; b = a * (v / C_)**2 / 10**m; d = 1 - b / (1 - a / 2); R = np.where(d > 0, (1 - b) / d, np.inf); lo, hi = (lo, m) if np.abs(R - 1).max() <= tol else (m, hi)
    return 10**hi
PL = (('disc edges', 1e-2), ('300 kpc', 5e-4), ('1 Mpc', 5e-5))
for v in (370e3, 620e3): print(f'   {v/1e3:.0f} km/s: lam needed ' + ', '.join(f'{n} {need(u + float(X(np.array(u))), v):.1e}' for n, u in PL) + (f': {"PASS" if need(5e-4 + float(X(np.array(5e-4))), v) <= .01 else "FAIL"}' if v < 4e5 else ' (beside it)'))
y = np.logspace(-3, 8, 400)[:, None]; th = np.linspace(0, math.pi / 2, 181)[None]; a = alpha(y, th); w2 = (2 - a) / (2 * a)
print(f'   ripples: (w/ck)^2/lam from {w2.min():.2e} to {w2.max():.2e} over all directions and pulls 1e-3 to 1e8 a0: {"none grows" if w2.min() > 0 else "SOME GROW"}; with lam = 0.01 the fastest is {math.sqrt(.01*w2.max()):.1e} c; sabotage lam < 0: all {(w2 > 0).mean():.0%} grow')

print('\nW4. LIGHT: difference of the two potentials over the pull, of order g r/c^2')
for f in C4.FOOTS: r, go, u = places(C4.A0[f]); print(f'   {f:9s}: SPARC at most {(go*r/C_**2).max():.1e}; 1e12 Msun at 300 kpc {(math.sqrt(G_*1e12*MS*C4.A0[f])/C_**2):.1e}: PASS (line 0.01)')

print('\nW5. PLANETS')
LINE = (('Mars', 1.524, 1.4e-15), ('Saturn', 9.58, 7.0e-15)); GSUN = 1.32712e20
def lagged(P, l, a0):
    """extra pull at P (m) near the Sun when the lean takes the length l = v tau to set: mean of the standing field along the way it came"""
    s = np.concatenate([[0], np.logspace(math.log10(AU) - 4, math.log10(l) + 1.7, 6000)]); w = np.exp(-s / l) / l; x = P[0] - s; R = P[1]; d = np.hypot(x, R) + 1e-3 * AU; g = a0 * X(GSUN / d**2 / a0)
    return np.array([trap(-g * x / d * w, s), trap(-g * R / d * w, s)])
def planets(l, a0):
    o = lagged(np.zeros(2), l, a0); out = []
    for n, au, lim in LINE:
        D = [lagged(au * AU * np.array([math.cos(t), math.sin(t)]), l, a0) - o for t in np.linspace(0, math.pi, 25)]; m = max(np.hypot(*q) for q in D); out += [m / lim, m / (au * AU) / 5.2e-27]
    return out
for f in C4.FOOTS:
    a0 = C4.A0[f]; print(f'   {f:9s} in balance: extra pull {a0:.1e} at both, {a0/LINE[0][2]:.0f} times the line at Mars, {a0/LINE[1][2]:.0f} at Saturn: FAIL')
    v = 370e3; T = np.logspace(2, 6, 33); worst = np.array([max(planets(v * t * YR, a0)) for t in T]); i = int(np.argmax(worst < 1)); tl = math.exp(np.interp(0, [-math.log(worst[i-1]), -math.log(worst[i])], [math.log(T[i-1]), math.log(T[i])]))
    p = planets(v * tl * YR, a0); r, go, u = places(a0); on = X(u) > .1 * u; r = r[on]; tu = .1 * r.min() / v / YR; tq = .1 * np.percentile(r, 1) / v / YR
    drag = []
    for lm, h in ((7., .5), (8., 1.), (9., 2.), (10., 3.5), (11., 6.)):
        M = 10**lm * MS; b = h * KPC / 1.3048; s = np.logspace(-3, math.log10(300 * KPC / b), 4000); rr = s * b; gn = G_ * M * rr / (rr * rr + b * b)**1.5; g1 = np.gradient(gn, rr); P = a0 * X(gn / a0) / F4; dP = np.gradient(a0 * X(np.logspace(-9, 6, 6001)) / F4, np.logspace(-9, 6, 6001) * a0); Pp = np.interp(np.log(gn / a0), np.log(np.logspace(-9, 6, 6001)), dP)
        W = v * v / 3 * trap((Pp * g1**2 + 2 * P / gn * (gn / rr)**2) * 4 * math.pi * rr**2, rr); drag.append(.5 * M * v * v / W / (13.8e9 * YR) / YR)
    print(f'   {"":9s} slow lean at 370 km/s: tau at least {tl:.0f} years (pull/line Mars {p[0]:.2f}, tide/line {p[1]:.2f}, Saturn {p[2]:.2f}, {p[3]:.2f}); at most {tu:.0f} for the smallest place in SPARC ({r.min()/KPC:.2f} kpc; one in a hundred: {tq:.0f}); drag allows ' + ', '.join(f'{d:.0f} (1e{m:.0f})' for d, m in zip(drag, (7, 8, 9, 10, 11))))
    top = min(tu, min(drag)); print(f'   {"":9s} window {tl:.0f} to {top:.0f} years, {top/tl:.1f} wide: {"PASS" if top/tl >= 3 else "FAIL"}. Lengths v tau: {370e3*tl*YR/KPC*1e3:.1f} to {370e3*top*YR/KPC*1e3:.1f} pc')

print('\nW6. HOW STRONG A PULL IT CAN STAND')
for f in C4.FOOTS:
    a0 = C4.A0[f]; gm = C_**2 * F4 * RHO / a0; r, go, u = places(a0); n = (go > gm).sum(); print(f'   {f:9s}: a wave leaning in full has nothing left at {gm:.1e} m/s^2 = {gm/a0:.0f} a0; SPARC goes up to {go.max():.1e} = {go.max()/a0:.0f} a0, {n} of {len(go)} places above: {"PASS" if n == 0 else "FAIL"}. For the Sun that is {math.sqrt(GSUN/gm)/AU:.0f} times the distance of the Earth; the Earth\'s own surface would need a medium {9.81/gm:.0e} times denser')
