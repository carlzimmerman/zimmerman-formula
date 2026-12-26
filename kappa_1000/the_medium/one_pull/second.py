"""Second program for LINE_SECOND.md, no code shared with two.c: the clock on FIXED radii (it flows past them), matter as crossing shells, ordinary and cold apart. Units kpc, km/s, 1e10 Msun; time in kpc/(km/s). python3 second.py [fine|finest] [leak] [one i]"""
import sys, time
from math import asinh, sinh, sqrt, pi
from multiprocessing import Pool
import numpy as np
from scipy.linalg import solve_banded
g_, cc, Om, h = 4.30091e4, 299792.458, .315, .674; Ol = 1 - Om; HH = h / 10; A0 = {f: a * 3.0856776e19 / 1e6 for f, a in (('canonical', 9.3603e-11), ('alt', 1.1312e-10))}; GYR = .9777922
at = lambda t: (Om / Ol)**(1 / 3) * sinh(1.5 * sqrt(Ol) * HH * t)**(2 / 3); ta = lambda a: asinh(sqrt(Ol / Om) * a**1.5) / (1.5 * sqrt(Ol) * HH); Ht = lambda t: HH * sqrt(Om / at(t)**3 + Ol); law = lambda gb, a0: gb / 2 + np.sqrt(gb * gb / 4 + gb * a0)
def collapse(job):
    foot, Mb, share, lam, mu2, counted, zc, nb, nd, nr = job; w0 = time.process_time(); a0, mu2 = A0[foot], mu2 * HH**2; K1 = sqrt(mu2 / lam); fb = 1 / (1 + share); Mt = Mb / 1e10 / fb; a = 1 / 31.; t = ta(a); rho = 3 * HH**2 * Om / (8 * pi * g_); rng = np.random.default_rng(11)
    def shells(n): e = np.concatenate([[0], np.geomspace(3e-4, 6, 3 * n // 4), np.geomspace(6, 250, n // 4 + 1)[1:]]) * Mt; m = (e[1:] + e[:-1]) / 2; d = 1.686 * a * (1 + zc) * sqrt(2) / np.sqrt((m / Mt)**.3 + (m / Mt)**2); R = (3 * m / (4 * pi * rho / a**3 * (1 + d)))**(1 / 3); return np.diff(e), m, R, Ht(t) * R * (1 - d / 3)
    db, mb, Rb, Vb = shells(nb); db = fb * db; dc, mc, Rc, Vc = shells(nd); dc = (1 - fb) * dc; tb = np.full(len(Rb), np.inf); Lb = 0 * Rb; Lc = 0 * Rc; turned = np.zeros(len(Rc), bool); spin = rng.uniform(.25, .6, len(Rc))
    r = np.geomspace(3., 7000., nr); v = np.interp(r, Rc, Vc / Rc) * r; F = 0 * r; S = np.zeros(nr + 1); A = 0 * r; Kp = None; rm = np.geomspace(.03, 9000., 2000); sm = 0 * rm; ext = np.append(0, r); mid = np.sqrt(ext[1:] * np.append(r[1:], r[-1]**2 / r[-2])); dm = np.diff(np.append(r[0] / 2, mid)); dv = np.diff(ext**3) / 3; dl = np.diff(np.append(ext, 2 * r[-1] - r[-2]))
    zs = (5., 3., 2., 1., .5, .2, 0.); tz = [ta(1 / (1 + z)) for z in zs]; te = tz[-1]; rows = {}; acc = []; n = poor = 0; P4 = np.array([30., 100., 300., 1000.])
    def inside(x, R, d, tt, part):
        o = np.argsort(R); q = np.append(0, R[o]); c = np.append(0, np.cumsum(d[o])); m = np.interp(x, q, c); m = np.where(x < q[1], c[1] * (x / q[1])**3, m); return np.where(x > .97 * q[-1], c[-1] + part * 4 * pi / 3 * rho / at(tt)**3 * (x**3 - q[-1]**3), m)
    def self_(R, d): o = np.argsort(R); c = np.empty(len(R)); c[o] = np.cumsum(d[o]) - d[o] / 2; return c
    while t < te * (1 - 1e-12):
        H = Ht(t); dt = min(.004 * t, .004 / GYR, 2. * K1 / (8 * H * H), .5 * (dl[:-1] / np.maximum(np.abs(v), 1e-3)).min()); dt = min(dt, min(x for x in tz if x > t * (1 + 1e-12)) - t); X = F / r**2; sc = (S[1:] + S[:-1]) / 2 * counted
        f_ = lambda x, q: np.interp(x, r, q) * np.minimum(x / r[0], 1)
        fell = np.isfinite(tb); on = np.where(fell, np.clip((t - tb) / (.3 * np.where(fell, tb, 1)), 0, 1), 0.); pb = g_ * (self_(Rb, db) + inside(Rb, Rc, dc, t, 1 - fb)) / Rb**2 + f_(Rb, X)
        Vb = (Vb + dt * (-pb + Ol * HH**2 * Rb + on * Lb / Rb**3)) / (1 + dt * on * 11 / np.where(fell, tb, 1)); Rb = np.maximum(Rb + dt * Vb, .05); nw = (Vb < 0) & ~fell; tb[nw] = t; Lb[nw] = .5 * pb[nw] * Rb[nw]**3
        pc = g_ * (self_(Rc, dc) + inside(Rc, Rb, db, t, fb)) * Rc / (Rc**2 + 9.)**1.5 + f_(Rc, X); Vc = Vc + dt * (-pc + f_(Rc, sc * A) + Ol * HH**2 * Rc + Lc**2 * Rc / (Rc**2 + 9.)**2); Rc = Rc + dt * Vc; j = Rc < .2; Vc[j] = np.abs(Vc[j]); Rc[j] = .4 - Rc[j]; nw = (Vc < 0) & ~turned; turned |= nw
        if nw.any(): Lc[nw] = spin[nw] * np.sqrt(g_ * (self_(Rc, dc)[nw] + inside(Rc[nw], Rb, db, t, fb)) * Rc[nw])
        gb, gc = g_ * inside(r, Rb, db, t + dt, fb) / r**2, g_ * inside(r, Rc, dc, t + dt, 1 - fb) / r**2; Hb = 3 * Ht(t + dt)
        up = lambda q, L, R_: np.where(v > 0, np.diff(np.append(L, q)), np.diff(np.append(q, R_))) / np.where(v > 0, dl[:-1], dl[1:]) * v         # carried along by the flow
        vs = v - dt * up(v, 0., 2 * v[-1] - v[-2]) + dt * (-gb - gc + Ol * HH**2 * r); Fs = F - dt * up(F, 0., F[-1]); vf = np.append(np.append(v[0] / 2, (v[1:] + v[:-1]) / 2), v[-1]); face = np.append(np.append(r[0] / 2, (r[1:] + r[:-1]) / 2), 1.01 * r[-1]); 
        if LEAK: dS = np.diff(S) / np.diff(face); S = np.clip(S - dt * vf * np.where(vf > 0, np.append(0, dS), np.append(dS, 0)), 0, 1)
        else:            # s rides on 2,000 markers that go with the clock: no smear. A resting piece moves as its own (inner) side does, K = 0, not as the stretching side; a face takes the marker just outside it
            j = np.searchsorted(r, rm); jn = (j - 1).clip(0, nr - 1); vm = np.interp(rm, r, v) * np.minimum(rm / r[0], 1); vm = np.where((sm > .5) & (j > 0), v[jn] * (r[jn] / rm)**2, vm); rm = rm + dt * np.where(rm < r[-1], vm, rm * Ht(t)); o = np.argsort(rm, kind='stable'); rm, sm = rm[o], sm[o]
            S = np.append(sm, 0.)[np.searchsorted(rm, face)]; S[-1] = 0
        qF = cc**2 / 4 * r**2 / dm; r2 = r * r; sc = (S[1:] + S[:-1]) / 2 * counted; st = 2 * lam * S
        def parts(w): K = np.append(np.diff(np.append(0, r2 * w)) / dv, Hb); Xn = (Fs + dt * qF * np.diff(st * K)) / r2; P = Xn + sc * gc; return K, Xn, P, 1 - np.abs(P) / a0
        def solve(w):
            K, Xn, P, b = parts(w)
            if (b <= 0).any(): return None
            for it in range(60):
                res = w - vs - dt * (P / b - Xn); p = dt * (1 / b**2 - 1) * dt * qF / r2; J = np.zeros((3, nr)); J[1] = 1 + p * (np.append(st[1:-1] / dv[1:], 0) * r2 + st[:-1] / dv * r2); J[0, 1:] = -p[:-1] * st[1:-1] / dv[1:] * r2[1:]; J[2, :-1] = -p[1:] * st[1:-1] / dv[1:] * r2[:-1]
                d = -solve_banded((1, 1), J, res); f = 1.; base = np.abs(res).sum()
                while f > 1e-9:
                    q = parts(w + f * d)
                    if (q[3] > 0).all() and (np.abs(w + f * d - vs - dt * (q[2] / q[3] - q[1])).sum() <= base * (1 + 1e-12) or f < 1e-3): break
                    f /= 2
                if f <= 1e-9: return None
                w = w + f * d; K, Xn, P, b = q
                if np.abs(f * d).max() < 1e-4: return w, K, Xn, P / b
            return w, K, Xn, P / b
        out = solve(v.copy()) or solve(Hb / 3 * r) or solve(v * 0)
        if out is None: poor += 1; Fs = np.clip(Fs, -.5 * a0 * r2, .5 * a0 * r2); S = S * .5; sc = sc * .5; st = 2 * lam * S; out = solve(v * 0)
        if out is None: return job, None, t * GYR, n, poor, time.process_time() - w0
        v, K, X, A = out; F = X * r2; t += dt; n += 1; Kp = K if Kp is None else Kp; lo = np.where(K * Kp < 0, 0, np.minimum(np.abs(K), np.abs(Kp))); Ag = np.append(np.append(0, (A * gc)[1:] + (A * gc)[:-1]) / 2, 0) * counted * 4 / cc**2; e = lam * np.where(S < .5, lo, K)**2 + Ag
        go = np.where(S < .5, e < .7 * mu2, e < 1.3 * mu2); go[-1] = False
        if LEAK: S = S + (go - S) * (1 - np.exp(-dt * GYR / .02))
        # markers beside a resting radius look only at the radius outside them, so the edge cannot creep
        else: i = np.searchsorted(face, rm).clip(1, nr); q = lam * lo**2 + Ag; e = np.where(sm < .5, np.where(S[i - 1] > .5, q[i], np.minimum(q[i - 1], q[i])), np.interp(rm, face, lam * K**2 + Ag)); g2 = np.where(sm < .5, e < .7 * mu2, e < 1.3 * mu2) & (rm < .9 * r[-1]); sm = sm + (g2 - sm) * (1 - np.exp(-dt * GYR / .02))
        Kp = K; ip = lambda x, q: np.interp(x, r, q); ob = ip(P4, gb); tot = ip(P4, gb + gc + X); ratio = tot / law(ob, a0)
        if t > tz[4]: acc.append((dt, *ratio))
        for z, x in zip(zs, tz):
            if abs(t - x) < 1e-12 * te:
                n_ = gb - Ol * HH**2 * r; An = np.sign(n_) * (np.abs(n_) + np.sqrt(n_**2 + 4 * np.abs(n_) * a0)) / 2; k = np.nonzero(S > .5)[0]; rows[z] = (*ratio, *(ip(P4, (An + Ol * HH**2 * r) / law(gb, a0))), *(ip(P4, gc) / ob), sqrt(max(tot[1], 0) * 100), r[min(k[-1], nr - 1)] if len(k) else 0.)
    ac = np.array(acc); m = (ac[:, 1:] * ac[:, :1]).sum(0) / ac[:, 0].sum(); sd = np.sqrt(((ac[:, 1:] - m)**2 * ac[:, :1]).sum(0) / ac[:, 0].sum()); idx = [int(np.searchsorted(mb, x * Mt)) for x in (.1, .5, 1.)]; return job, (rows, m, sd, [tb[i] * GYR for i in idx]), t * GYR, n, poor, time.process_time() - w0
LEAK = 'leak' in sys.argv      # the first draft: s carried from radius to radius with a smear of about one cell
if __name__ == '__main__':
    N = (160, 500, 160) if 'fine' in sys.argv else (160, 500, 260) if 'finest' in sys.argv else (160, 500, 80); J = [(f, M, s, 10., .1, 1, 2., *N) for M, s in ((1e11, 5.41), (1e10, 5.41), (1e11, 29.)) for f in A0] + [('canonical', 1e11, 5.41, 10., .1, 0, 2., *N)]
    if 'one' in sys.argv: J = J[int(sys.argv[-1]):int(sys.argv[-1]) + 1]
    with Pool(min(7, len(J))) as p:
        for job, o, t, n, poor, w in p.imap(collapse, J):
            print(f'{job[0]}, {job[1]:.0e} Msun ordinary, cold {job[2]:g} times that, {"two phases" if job[5] else "COLD PULL NOT COUNTED"} [{job[7]}+{job[8]} shells, {job[9]} radii, {n} steps, {poor} poor, {w:.0f} s]')
            if o is None: print(f'      STOPS at {t:.2f} Gyr', flush=True); continue
            print('      ordinary matter turns round (tenth, half, whole) at ' + ', '.join(f'{x:.2f}' for x in o[3]) + ' Gyr')
            for z, x in o[0].items(): print(f'      z = {z:<4g} pull over the law\'s at 30, 100, 300, 1000 kpc: ' + ' '.join(f'{y:6.3f}' for y in x[:4]) + '  (by the formula with dark energy\'s push: ' + ' '.join(f'{y:6.3f}' for y in x[4:8]) + ')  cold over ordinary inside: ' + ' '.join(f'{y:5.2f}' for y in x[8:12]) + f'  speed at 100 kpc {x[12]:.0f}, rest to {x[13]:.0f} kpc')
            print('      average from z = 0.5 on: ' + ', '.join(f'{a:.3f} +- {b:.3f}' for a, b in zip(o[1], o[2])), flush=True)
