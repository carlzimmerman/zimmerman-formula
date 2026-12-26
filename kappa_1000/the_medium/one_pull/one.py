"""D1, D2, D3, D5 of LINE_FIRST.md: a round patch of ordinary matter and cold dark energy, with a clock that counts the cold part's pull as its own lean. Every run ends where the health line fails. python3 one.py all; under a minute.
Clock shells (r, v, F = r^2 X); P = X + q g_c, A = P/(1 - |P|/a0). Implicit second-order steps, Newton with a numerical band matrix. Ordinary matter: shells that settle at half their greatest size. Cold: shells that cross freely. Units kpc, Gyr, Msun."""
import math, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.linalg import solve_banded
G, C = 4.49850e-6, 3.06601e5; ACC = 3.0857e19 / 3.15576e16**2; A0 = {'canonical': 9.3603e-11 / ACC, 'alt': 1.1312e-10 / ACC}; OM, H0 = .315, .674 * .1022712; OL = 1 - OM; LAM = OL * H0**2; KMS = .977792
tof = lambda z: 2 / (3 * H0 * math.sqrt(OL)) * math.asinh(math.sqrt(OL / OM) * (1 + z)**-1.5); aof = lambda t: (OM / OL)**(1 / 3) * math.sinh(1.5 * H0 * math.sqrt(OL) * t)**(2 / 3); Hof = lambda t: H0 * math.sqrt(OM * aof(t)**-3 + OL); RHO = 3 * H0**2 * OM / (8 * math.pi * G)
XL = lambda u: (-u + np.sqrt(u * u + 4 * u)) / 2
def soft(K, l, K1): k = K / K1; s = np.sqrt(1 + k * k); return 2 * l * K / s, 2 * l / s**3                                   # f', f''
def count(K, K1, form):                                                                                                    # q, q', q''
    if form == 'off': return 0 * K, 0 * K, 0 * K
    if form == 'on': return 0 * K + 1, 0 * K, 0 * K
    k = np.minimum(np.abs(K) / K1, 1e4); d = 1 + k**4; return 1 / d, -4 * k**3 / d**2 / K1 * np.sign(K), (20 * k**6 - 12 * k**2) / d**3 / K1**2
def run(job):
    foot, Mb, share, lam0, k1, form, zc, nb, nd, nc, hmax = job; a0 = A0[foot]; K1 = k1 * H0; t0 = time.time(); fb = 1 / (1 + share); Mg = Mb / fb; t = tof(30.); te = tof(0.); ai = aof(t); g0 = 1.686 * (1 + zc) / 31. * math.sqrt(2)
    prof = lambda M: g0 / np.sqrt((M / Mg)**.3 + (M / Mg)**2); rad = lambda M: (3 * M / (4 * math.pi * RHO * ai**-3 * (1 + prof(M))))**(1 / 3); vel = lambda M: Hof(t) * rad(M) * (1 - prof(M) / 3)
    Mm = np.geomspace(1e-3 * Mg, 300 * Mg, nb); R, V = rad(Mm), vel(Mm); mb = fb * Mm; tta = np.full(nb, np.inf); L2 = 0 * R                          # ordinary matter
    ed = np.concatenate([[0], np.geomspace(2e-4 * Mg, 8 * Mg, nd), np.geomspace(8 * Mg, 300 * Mg, nd // 4 + 1)[1:]]); dm = (1 - fb) * np.diff(ed); mc = (ed[1:] + ed[:-1]) / 2; Rc, Vc = rad(mc), vel(mc); rng = np.random.default_rng(5); spin = rng.uniform(.25, .6, len(mc)); Lc = 0 * mc; back = np.zeros(len(mc), bool)
    lab = np.geomspace(1e-4 * Mg, 250 * Mg, nc); r, v = rad(lab), vel(lab); X = 0 * r; old = None; hold = 1.; cut = 1.; tries = 0; end = None; hist = []; res = {}; zs = [5., 3., 2., 1., .5, .2, 0.]; tz = [tof(z) for z in zs]; worst = (9., 0, 0, 0)
    def fields(rn, tt):
        m = np.interp(rn, R, mb); m = np.where(rn < R[0], mb[0] * np.minimum(rn / R[0], 1)**3, m); c = np.interp(rn, cr, cm); far = rn > .95 * cr[-1]; vol = 4 * math.pi / 3 * RHO * aof(tt)**-3
        return G * np.where(rn > R[-1], mb[-1] + fb * vol * (rn**3 - R[-1]**3), m) / rn**2, G * np.where(far, cm[-1] + (1 - fb) * vol * (rn**3 - cr[-1]**3), c) / rn**2
    while t < te - 1e-9:
        h = min(.004 * t, hmax, te - t) * cut; h = min(h, [x for x in tz if x > t + 1e-9][0] - t); keep = (R.copy(), V.copy(), tta.copy(), L2.copy(), Rc.copy(), Vc.copy(), Lc.copy(), back.copy())
        # matter first, with the clock's last pull
        o = np.argsort(Rc); cum = np.empty(len(Rc)); cum[o] = np.cumsum(dm[o]) - dm[o] / 2; cr = np.append(0, Rc[o]); cm = np.append(0, np.cumsum(dm[o]))
        if len(hist) == 0: Kc = 0 * r + 3 * Hof(t); A = 0 * r; qc = 0 * r
        at = lambda y, f: np.interp(y, r, f) * np.minimum(y / r[0], 1)
        gcR = G * np.interp(R, cr, cm) / R**2; pull = G * mb / R**2 + gcR + at(R, X); fall = np.isfinite(tta); f = np.where(fall, np.clip((t - tta) / (.3 * np.where(fall, tta, 1)), 0, 1), 0.)
        V = (V + h * (-pull + LAM * R + f * L2 / R**3)) / (1 + h * f * 11 / np.where(fall, tta, 1)); R = R + h * V; new = (V < 0) & ~fall; tta[new] = t; L2[new] = .5 * pull[new] * R[new]**3; R = np.maximum.accumulate(np.maximum(R, .05) + 1e-9 * np.arange(nb))
        eps = 3.; Vc = Vc + h * (-(G * (cum + np.interp(Rc, R, mb, left=0.))) * Rc / (Rc**2 + eps**2)**1.5 - at(Rc, X) + at(Rc, qc * A) + LAM * Rc + Lc**2 * Rc / (Rc**2 + eps**2)**2); Rc = Rc + h * Vc; neg = Rc < .2; Vc[neg] = np.abs(Vc[neg]); Rc[neg] = .4 - Rc[neg]; nw = (Vc < 0) & ~back; back |= nw; Lc[nw] = spin[nw] * np.sqrt(G * (cum[nw] + np.interp(Rc[nw], R, mb)) * Rc[nw])
        o = np.argsort(Rc); cr = np.append(0, Rc[o]); cm = np.append(0, np.cumsum(dm[o]))
        F = X * r * r
        if old is None or h > 3 * hold: hh = h; rs, vs, Fs = r, v, F
        else: w = h / hold; c1, c2, hh = (1 + w)**2 / (1 + 2 * w), w * w / (1 + 2 * w), h * (1 + w) / (1 + 2 * w); rs, vs, Fs = c1 * r - c2 * old[0], c1 * v - c2 * old[1], c1 * F - c2 * old[2]
        Hb = 3 * Hof(t + h)
        def resid(y, full=False):
            vn, Xn = y[::2], y[1::2]; rn = rs + hh * vn
            if rn[0] <= 0 or (np.diff(rn) <= 0).any(): return None
            r3 = np.diff(np.append(0, rn)**3); K = np.append(3 * np.diff(np.append(0, rn**2 * vn)) / r3, Hb); gb, gc = fields(rn, t + h); q = count((K[1:] + K[:-1]) / 2, K1, form)[0]; P = Xn + q * gc; ax = 1 - np.abs(P) / a0
            if (ax <= 0).any(): return None
            A = P / ax; Ag = A * gc; Agh = np.concatenate([[Ag[0] / 4], (Ag[1:] + Ag[:-1]) / 2, [Ag[-1]]]); q0, q1, q2 = count(K, K1, form); f1, f2 = soft(K, lam0, K1); fe = f1 + 4 / C**2 * q1 * Agh
            mid = np.concatenate([[rn[0] / 2], (rn[1:] + rn[:-1]) / 2, [1.5 * rn[-1] - .5 * rn[-2]]]); out = np.empty(2 * nc); out[::2] = vn - vs - hh * (A - Xn - gb - gc + LAM * rn); out[1::2] = hh * (Xn - (Fs / rn**2 + hh * C**2 / 4 * np.diff(fe) / np.diff(mid)))
            if not full: return out
            gh = np.concatenate([[gc[0] / 2], (gc[1:] + gc[:-1]) / 2, [gc[-1]]]); ah = np.concatenate([[ax[0]], np.minimum(ax[1:], ax[:-1]), [ax[-1]]]); he = (f2 + 4 / C**2 * (q2 * Agh + q1**2 * gh**2 / ah**2)) / f2; return rn, A, q, K, gb, gc, he
        y = np.empty(2 * nc); y[::2] = v; y[1::2] = X; ok = False; R_ = resid(y)
        if R_ is None: y[1::2] = np.clip(X, -.5 * a0, .5 * a0); R_ = resid(y)
        if R_ is not None:
            for it in range(40):
                J = np.zeros((11, 2 * nc)); sc = np.empty(2 * nc); sc[::2] = 1e-4 + 1e-6 * np.abs(y[::2]); sc[1::2] = 1e-7 * a0 + 1e-6 * np.abs(y[1::2]); bad = False
                for c in range(11):
                    j = np.arange(c, 2 * nc, 11); y2 = y.copy(); y2[j] -= sc[j]; R2 = resid(y2)
                    if R2 is None: bad = True; break
                    d = R_ - R2
                    for jj in j: a_, b_ = max(jj - 5, 0), min(jj + 6, 2 * nc); J[5 + np.arange(a_, b_) - jj, jj] = d[a_:b_] / sc[jj]
                if bad: break
                try: dy = -solve_banded((5, 5), J, R_)
                except Exception: break
                if not np.isfinite(dy).all(): break
                f_ = 1.; b0 = np.abs(R_).sum(); R2 = None
                while f_ > 1e-5:
                    R2 = resid(y + f_ * dy)
                    if R2 is not None and (np.abs(R2).sum() <= b0 * (1 + 1e-9) or f_ < .02): break
                    f_ *= .5
                if R2 is None: break
                y = y + f_ * dy; R_ = R2
                if np.abs(f_ * dy[::2]).max() < 1e-3 and np.abs(f_ * dy[1::2]).max() < 1e-5 * a0: ok = True; break
        if not ok:
            R, V, tta, L2, Rc, Vc, Lc, back = keep; tries += 1; cut *= .5; old = None
            if cut < 1e-4 or time.time() - t0 > 60: k = int(np.argmin(np.diff(r) / r[1:])); end = (t, f'closest shells {np.diff(r)[k] / r[k + 1]:.1e} apart at {r[k]:.3g} kpc; worst bend so far {worst[0]:.2f} at {worst[2]:.3g} kpc, {worst[1]:.2f} Gyr'); break
            continue
        cut = min(1., cut * 1.3); rn, A, qc, Kc, gb, gc, he = resid(y, True); old, hold = (r, v, F), h; r, v, X = rn, y[::2].copy(), y[1::2].copy(); t += h; k = int(np.argmin(he[:-1]))
        if he[k] < worst[0]: worst = (float(he[k]), t, float(r[min(k, nc - 1)]), float(gc[min(k, nc - 1)] / a0))
        if form == 'swap' and he[k] < 0: end = (t, f'the bend turns negative at {r[min(k, nc - 1)]:.3g} kpc, cold pull {gc[min(k, nc - 1)] / a0:.3f} a0, K {Kc[k] / H0:.2f} H0; waves then grow without limit, so the run ends here'); break
        p = np.array([30., 100., 300., 1000.]); tot = np.interp(p, r, gb + gc + X); gbp = np.interp(p, R, mb) * G / p**2; want = gbp + a0 * XL(gbp / a0); ratio = np.where(p > r[0], tot / want, np.nan); held = r[np.argmax(np.append(np.abs(Kc[:-1]) > K1, True)[8:]) + 7]
        hist.append((t, h, *ratio))
        for z, x in zip(zs, tz):
            if abs(t - x) < 1e-9: res[z] = (*ratio, *(np.interp(p, cr, cm) / np.interp(p, R, mb)), np.interp(100, r, v) * KMS, float(np.interp(100, r, gb + gc + X)), held)
    hi = np.array(hist); k = hi[:, 0] > tof(.5); w = hi[k, 1]; mean = sd = None
    if k.any() and end is None: mean = np.nansum(hi[k, 2:] * w[:, None], 0) / np.where(np.isfinite(hi[k, 2:]), w[:, None], 0).sum(0); sd = np.sqrt(np.nansum((hi[k, 2:] - mean)**2 * w[:, None], 0) / np.where(np.isfinite(hi[k, 2:]), w[:, None], 0).sum(0))
    j = [int(np.searchsorted(Mm, x * Mg)) for x in (.1, .5, 1.)]; return job, res, [float(tta[i]) for i in j], end, t, tries, len(hist), mean, sd, worst, time.time() - t0
def show(o):
    job, res, ta, end, tl, tries, n, mean, sd, worst, dt = o; foot, Mb, share, lam0, k1, form, zc, nb, nd, nc, hm = job
    print(f'{foot}, {Mb:.0e} Msun of ordinary matter, cold share {share:g} times that, lam0 {lam0:g}, K1 {k1:g} H0, count {form}, together near z = {zc:g} [{nb}+{nd}+{nc} shells, {n} steps of at most {1e3 * hm:g} Myr, {tries} retried, {dt:.0f} s]: ordinary matter turns round (tenth, half, whole) at ' + ', '.join(f'{x:.2f}' for x in ta) + ' Gyr; ' + (f'STOPS at {end[0]:.2f} Gyr ({end[1]})' if end else 'no crossing'))
    for z in (3., 2., 1., .5, .2, 0.):
        if z in res: w = res[z]; print(f'      z = {z:<4g} whole pull over the law\'s on ordinary matter at 30, 100, 300, 1000 kpc: ' + ' '.join(f'{x:6.3f}' for x in w[:4]) + '   cold over ordinary matter inside: ' + ' '.join(f'{x:5.1f}' for x in w[4:8]) + f'   clock at 100 kpc {w[8]:6.1f} km/s   speed there {math.sqrt(max(w[9], 0) * 100) * KMS:.0f} km/s   rest to {w[10]:.0f} kpc')
    if mean is not None: print('      average from z = 0.5 on: ' + ', '.join(f'{a:.3f} +- {b:.3f}' for a, b in zip(mean, sd)))
    print(f'      health: least bend over the clock\'s own {worst[0]:.3f} (at {worst[1]:.2f} Gyr, {worst[2]:.3g} kpc, cold pull {worst[3]:.3f} a0)' + (' HOLDS' if worst[0] > 0 else ' BREAKS'), flush=True)
if __name__ == '__main__':
    w = sys.argv[1] if len(sys.argv) > 1 else 'main'; N = (120, 500, 140, .004); S = (.03, .1)
    J = [(f, M, s, l, k, 'swap', z, *N) for l, k in ((.03, .1), (.009, .15), (.0037, .2)) for M, s, z in ((1e11, 5.41, 2.), (1e10, 5.41, 2.), (1e11, 29., 2.), (1e12, 5.41, 1.5)) for f in A0][:8 if w == 'main' else None]
    with ProcessPoolExecutor(7) as ex:
        for o in ex.map(run, J): show(o)
