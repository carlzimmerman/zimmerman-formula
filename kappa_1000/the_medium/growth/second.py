"""Second program for LINE_FIRST.md, no shared code. (a) growth in other variables, own web, fixed Runge-Kutta steps; (b) collapse on fixed radii, matter as 3,000 thin shells that cross and settle by themselves. python3 second.py a|b; under a minute each."""
import sys, numpy as np
from math import pi, sqrt, log, exp, asinh, sinh
from multiprocessing import Pool
c, Mpc, GN = 2.99792458e8, 3.0856776e22, 6.6743e-11; h, Om = .674, .315; H0 = 100e3 * h / Mpc; Ol = 1 - Om; A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); tr = getattr(np, 'trapezoid', None) or np.trapz
soft = lambda K, K1: 1 / (1 + (K / K1)**2)**1.5
# ---------- (a) growth
def web():
    k = np.geomspace(1e-5, 200, 6000); ob, om = .0493 * h * h, Om * h * h; s = 44.5 * log(9.83 / om) / sqrt(1 + 10 * ob**.75); al = 1 - .328 * log(431 * om) * ob / om + .38 * log(22.3 * om) * (ob / om)**2; g = Om * h * (al + (1 - al) / (1 + (.43 * k * s)**4)); q = k / h * (2.7255 / 2.7)**2 / g    # Eisenstein and Hu, no wiggles
    L = np.log(2 * np.e + 1.8 * q); T = L / (L + (14.2 + 731 / (1 + 62.5 * q)) * q * q); P = k**.965 * T * T; x = 8 * k / h; W = 3 * (np.sin(x) - x * np.cos(x)) / x**3; P *= .811**2 / tr(P * W * W * k * k / 2 / pi**2, k); return 1.5 * Om * H0**2 * sqrt(tr(P / 2 / pi**2, k)) * Mpc
GW = web()
def growth(k, lam, K1, a0, zout, n=1200):
    """time = ln a; d, th (matter), J = div X / H0^2 , tc (clock's flow), all per unit H0; K1 None = constant stiffness"""
    k2 = (k * c / H0 / Mpc)**2; N0 = -log(400); ys = []
    for l in (lam, 0.):
        y = np.array([1., 1., 0., 1.]); N = N0; dN = -N0 / n; out = {}; d1 = [1.]; want = sorted(-log(1 + z) for z in zout)
        def f(N, y, amp):
            a = exp(N); H = sqrt(Om / a**3 + Ol); d, u, J, w = y; S = 1.5 * Om / a**3 * d                         # u, w: minus divergence of matter's and the clock's flow over H
            un = max(amp / a0, 1e-9); sq = sqrt(un * un + 4 * un); sl = (2 * (sq - un) / 2 / un + (-1 + (un + 2) / sq) / 2) / 3; s = sl / (1 + sl); dlnH = -1.5 * Om / a**3 / H**2
            A = J / s                                                                                                              # what the clock feels
            return np.array([u, (S + J) / H**2 - (2 + dlnH) * u, l * (1 if K1 is None else soft(3 * H, K1)) * k2 / a**2 / 2 * w - 3 * J, (S + J - A) / H**2 - (2 + dlnH) * w])
        ref = lambda a: np.interp(log(a), RA, RD)
        nn = N; i = 0
        while nn < -1e-9:
            H = sqrt(Om * exp(-3 * nn) + Ol); rate = sqrt(max(l * (1 if K1 is None else soft(3 * H, K1)), 0) * k2) * exp(-nn) / H; dn = min(dN, .5 / max(rate * .8, 1e-9)); nx = [w_ for w_ in want if w_ > nn + 1e-9]; dn = min(dn, (nx[0] if nx else 0.) - nn) if nx else min(dn, -nn)
            amp = GW * ref(exp(nn)) * exp(-2 * nn) * max(y[0] / (ref(exp(nn)) / ref(exp(N0))), 1.)
            s1 = f(nn, y, amp); s2 = f(nn + dn / 2, y + dn / 2 * s1, amp); s3 = f(nn + dn / 2, y + dn / 2 * s2, amp); s4 = f(nn + dn, y + dn * s3, amp); y = y + dn / 6 * (s1 + 2 * s2 + 2 * s3 + s4); nn += dn
            for w_ in want:
                if abs(nn - w_) < 1e-8: out[w_] = y[0]
            i += 1
            if i > 60000 or not np.isfinite(y).all(): return np.full(len(zout), np.inf)
        ys.append(np.array([out[-log(1 + z)] if z else out[min(want, key=abs)] for z in zout]))
    return ys[0] / ys[1]
_a = np.geomspace(1 / 1100, 1, 400); RA = np.log(_a); RD = np.array([2.5 * Om * sqrt(Om / q**3 + Ol) * tr(1 / (np.linspace(1e-7, 1, 4000) * q * np.sqrt(Om / (np.linspace(1e-7, 1, 4000) * q)**3 + Ol))**3, np.linspace(1e-7, 1, 4000) * q) for q in _a]); RD /= RD[-1]
def top(job):
    K1, a0, ks, z, line = job; lo, hi = (-7.5, -3.) if K1 is None else (-4., 0.)
    for _ in range(11):
        m = (lo + hi) / 2; bad = any((growth(k, 10**m, K1, a0, z) > line).any() for k in ks); lo, hi = (lo, m) if bad else (m, hi)
    return 10**((lo + hi) / 2)
def part_a():
    print(f'usual pull of the web today {GW:.2e} m/s^2 (other fit of the spectrum)')
    with Pool(8) as p:
        for f, a0 in A0.items():
            m = p.map(top, [(None, a0, (.05,), (2.,), 1.02)]); print(f'{f}: constant stiffness, 2 per cent at z = 2, k 0.05: {m[0]:.1e} (SHO30: 5.4e-6); growth at 4e-3: {growth(.05, 4e-3, None, a0, (2.,))[0]:.2f}', flush=True)
        KS = (.1, .15, .2, .25, .3)
        for f, a0 in A0.items():
            r = p.map(top, [(K, a0, (.05, .2), (2., 0.), 1.02) for K in KS] + [(K, a0, (3.,), (2.2, 3., 4.2), 1.05) for K in KS]); print(f'{f}: most lam0 for growth / gas: ' + '; '.join(f'K1 {K:g}: {a:.1e} / {b:.1e}' for K, a, b in zip(KS, r, r[len(KS):])), flush=True)
# ---------- (b) collapse, units kpc, km/s, 1e10 Msun
g_, cc = 43007.1 * 1e-0 / 1e3 * 1e-0 * 1e-0, c / 1e3; g_ = 4.30091e4; HH = 100 * h / 1e3                          # G in kpc (km/s)^2 / 1e10 Msun; H0 in km/s/kpc
def pull(u): return .5 * (sqrt(u * u + 4 * u) - u) if np.isscalar(u) else .5 * (np.sqrt(u * u + 4 * u) - u)
def collapse(job):
    from scipy.linalg import solveh_banded, solve_banded
    foot, Mb, lam, k1, zc, ns, nr = job; a0 = A0[foot] * Mpc / 1e3 / 1e6; K1 = k1 * HH; at = lambda t: (Om / Ol)**(1 / 3) * sinh(1.5 * sqrt(Ol) * HH * t)**(2 / 3); ta = lambda a: asinh(sqrt(Ol / Om) * a**1.5) / (1.5 * sqrt(Ol) * HH); rng = np.random.default_rng(3)
    M = 6.41 * Mb / 1e10; a = 1 / 31.; t = ta(a); rb = 3 * HH**2 * Om / (8 * pi * g_); Ht = lambda t: HH * sqrt(Om / at(t)**3 + Ol)
    m = np.concatenate([np.linspace(0, 6 * M, 2 * ns // 3 + 1)[1:], np.geomspace(6 * M, 300 * M, ns // 3 + 1)[1:]]); dm = np.diff(np.append(0, m)); mc = m - dm / 2; d = 1.686 * a * (1 + zc) * sqrt(2) / np.sqrt((mc / M)**.3 + (mc / M)**2); R = (3 * mc / (4 * pi * rb / a**3 * (1 + d)))**(1 / 3); V = Ht(t) * R * (1 - d / 3)
    spin = rng.uniform(.25, .6, len(mc)); L = 0 * mc            # sideways motion, given to a shell when it turns back: a share of the round-orbit value there
    e = np.geomspace(4., 9000., nr + 1); r = np.sqrt(e[1:] * e[:-1]); v = np.interp(r, R, V, left=np.nan); v = np.where(np.isnan(v), r * V[0] / R[0], v); v = np.where(r > R[-1], Ht(t) * r, v); F = np.zeros(nr); dr = np.diff(np.concatenate([[0.], r, [r[-1]**2 / r[-2]]])); t1 = ta(1.); zs = (3., 2., 1., .5, .2, 0.); tz = [ta(1 / (1 + z)) for z in zs]; rows = {}; fl = []; w = v; f = 1.; bad = 0; first = np.full(len(R), np.inf)
    vol = lambda x: x**3 / 3
    while t < t1 * (1 - 1e-12):
        H = Ht(t); h_ = min(.004 * t, .003 * 1.0227 * 1., .4 * (dr[1:-1] / np.maximum(np.abs(v[1:]), 1)).min()); h_ = min(h_, min(x for x in tz if x > t * (1 + 1e-12)) - t)
        # matter, kick and drift; shells may cross
        o = np.argsort(R); cum = np.empty(len(R)); cum[o] = np.cumsum(dm[o]) - dm[o] / 2; Xs = np.interp(R, r, F / r**2) * np.minimum(R / r[0], 1); V += h_ * (-g_ * cum / (R * R + 4.) + L * L / R**3 * (R * R / (R * R + 4.)) - Xs + Ol * HH**2 * R); R = R + h_ * V; neg = R < .3; V[neg] = np.abs(V[neg]); R[neg] = .6 - R[neg]; R = np.maximum(R, .1); turn = (V < 0) & ~np.isfinite(first); first[turn] = t; L[turn] = spin[turn] * np.sqrt(g_ * cum[turn] * R[turn])
        o = np.argsort(R); Rs = R[o]; cs = np.cumsum(dm[o]); Me = np.interp(r, np.append(0, Rs), np.append(0, cs)); far = r > .97 * Rs[-1]; Me = np.where(far, cs[-1] + 4 * pi / 3 * rb / at(t + h_)**3 * (r**3 - Rs[-1]**3), Me); gN = g_ * Me / r**2
        if lam == 0: t += h_; fl.append((t, h_, 0, 0, 0, 0)); continue
        # carry along the flow (upwind), then the stiff part by Newton
        def adv(q, left, right): qq = np.concatenate([[left], q, [right]]); dq = np.diff(qq) / dr; return np.where(v > 0, dq[:-1], dq[1:]) * v
        vs = v - h_ * adv(v, 0., 2 * v[-1] - v[-2]) + h_ * (-gN + Ol * HH**2 * r); Fs = F - h_ * adv(F, 0., 2 * F[-1] - F[-2]); lim = .98 * a0 * r * r; Fs = np.clip(Fs, -lim, lim); Hb = Ht(t + h_); q = cc**2 / 4 * r * r / (.5 * (dr[1:] + dr[:-1]))
        den = vol(np.concatenate([[0.], r])); den = np.diff(den); r2 = r * r
        def all_(w):
            K = np.append(np.diff(np.append(0, r2 * w)) / den, 3 * Hb); s = np.sqrt(1 + (K / K1)**2); X = (Fs + h_ * q * np.diff(2 * lam * K / s)) / r2; b = 1 - np.abs(X) / a0; return K, s, X, b
        w = v.copy(); K, s, X, b = all_(w)
        if (b <= 0).any(): w = Hb * r; K, s, X, b = all_(w)
        for it in range(80):
            res = w - vs - h_ * (X / b - X); p = h_ * (1 / b**2 - 1) * h_ * q / r2; k_ = 2 * lam / s**3; D = np.zeros((3, nr)); D[1] = 1 + p * (np.append(k_[1:-1] / den[1:], 0) * r2 + k_[:-1] / den * r2); D[0, 1:] = -p[:-1] * k_[1:-1] / den[1:] * r2[1:]; D[2, :-1] = -p[1:] * k_[1:-1] / den[1:] * r2[:-1]; dw = -solve_banded((1, 1), D, res); f = 1.
            base = np.abs(res).sum()
            while True:
                K2, s2, X2, b2 = all_(w + f * dw)
                if (b2 > 0).all() and (np.abs(w + f * dw - vs - h_ * (X2 / b2 - X2)).sum() <= base or f < 1e-3): break
                f *= .5
                if f < 1e-12: break
            w = w + f * dw; K, s, X, b = K2, s2, X2, b2
            if np.abs(f * dw).max() < 1e-3: break
        bad += np.abs(f * dw).max() > 1.; v = w; F = X * r2; t += h_; u = lambda p_: g_ * np.interp(p_, r, Me) / p_**2 / a0; q_ = np.array([30., 100., 300., 1000.]); ratio = np.interp(q_, r, X) / (a0 * pull(u(q_))); fl.append((t, h_, *ratio))
        for z, x in zip(zs, tz):
            if abs(t - x) < 1e-12 * t1: rows[z] = (*ratio, np.interp(100, r, v), float(u(np.array([100.]))[0]))
    fl = np.array(fl); k = fl[:, 0] > tz[3]; wt = fl[k, 1]; mean = (fl[k, 2:] * wt[:, None]).sum(0) / wt.sum(); sd = np.sqrt(((fl[k, 2:] - mean)**2 * wt[:, None]).sum(0) / wt.sum()); idx = [int(np.searchsorted(m, x * M)) for x in (.1, .5, 1.)]
    return job, rows, mean, sd, [first[i] * .9778 for i in idx], bad, len(fl)
def part_b(jobs):
    with Pool(8) as p:
        for job, rows, mean, sd, turn, bad, n in p.imap(collapse, jobs):
            print(f'{job[0]}, {job[1]:.0e} Msun, lam0 {job[2]:g}, K1 {job[3]:g} H0 [{job[5]} shells, {job[6]} radii, {n} steps, {bad} poor]: matter turns round (tenth, half, whole) at ' + ', '.join(f'{x:.2f}' for x in turn) + ' Gyr')
            print('      extra pull over the law\'s at 30, 100, 300, 1000 kpc: ' + '; '.join(f'z {z:g}: ' + ' '.join(f'{x:.3f}' for x in w[:4]) for z, w in rows.items())); print('      average from z = 0.5 on: ' + ', '.join(f'{a:.3f} +- {b:.3f}' for a, b in zip(mean, sd)), flush=True)
if __name__ == '__main__':
    w = sys.argv[1] if len(sys.argv) > 1 else 'ab'
    if 'a' in w: part_a()
    if 'b' in w: part_b([('canonical', 1e11, 0., .2, 2., 3000, 140)] + [(f, Mb, l, k, 2., 3000, 140) for l, k in ((.0045, .2), (.006, .15)) for Mb in (1e11, 1e10) for f in A0])
