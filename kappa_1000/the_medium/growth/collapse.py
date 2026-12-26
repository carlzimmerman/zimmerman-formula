"""R4 of LINE_FIRST.md: a round patch of matter collapses; does the clock come to rest and carry the law? python3 collapse.py scan|steps; about a minute each.
Clock shells (r, v, F = r^2 X) move with the clock's flow: DF/Dt = (c^2/4) r^2 d_r f'(K); Dv/Dt = A - g_N - X; X = A a0/(a0+A). Matter shells feel g_N + X and settle at about half their greatest size.
Implicit steps of second order (BDF2), Newton on the clock's speeds. Units kpc, Gyr, Msun."""
import math, sys, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.linalg import solve_banded
G, C = 4.49850e-6, 3.06601e5; ACC = 3.0857e19 / 3.15576e16**2; A0 = {'canonical': 9.3603e-11 / ACC, 'alt': 1.1312e-10 / ACC}; OM, H0 = .315, .674 * .1022712; OL = 1 - OM; LAM = OL * H0**2; KMS = .977792
tof = lambda z: 2 / (3 * H0 * math.sqrt(OL)) * math.asinh(math.sqrt(OL / OM) * (1 + z)**-1.5); aof = lambda t: (OM / OL)**(1 / 3) * math.sinh(1.5 * H0 * math.sqrt(OL) * t)**(2 / 3); Hof = lambda t: H0 * math.sqrt(OM * aof(t)**-3 + OL); RHO = 3 * H0**2 * OM / (8 * math.pi * G)
def fp(K, l, K1, form):  # f'(K), f''(K)
    if form == 'one': k = np.maximum(K, 0) / K1                                # soft only while stretched, stiff when pressed together
    elif form == 'root': k = K / K1
    else: k = 0 * K
    s = np.sqrt(1 + k * k); return (2 * l * K / s, 2 * l / s**3)
XL = lambda u: (-u + np.sqrt(u * u + 4 * u)) / 2
def patch(Mb, zc, nm, tilt=.3):
    Mg = 6.41 * Mb; ti = tof(30.); ai = aof(ti); g0 = 1.686 * (1 + zc) / 31.; prof = lambda M: g0 * math.sqrt(2) / np.sqrt((M / Mg)**tilt + (M / Mg)**2.)
    rad = lambda M: (3 * M / (4 * math.pi * RHO * ai**-3 * (1 + prof(M))))**(1 / 3); vel = lambda M: Hof(ti) * rad(M) * (1 - prof(M) / 3); return Mg, ti, rad, vel
class Matter:
    def __init__(s, M, R, V): s.M, s.R, s.V = M, R.copy(), V.copy(); s.q = 0 * R; s.top = R.copy(); s.tta = np.full(len(R), np.inf); s.r_ = R[0]
    def mass(s, r, t):
        m = np.interp(r, s.R, s.M); m = np.where(r < s.R[0], s.M[0] * np.minimum(r / s.R[0], 1)**3, m); return np.where(r > s.R[-1], s.M[-1] + 4 * math.pi / 3 * RHO * aof(t)**-3 * (r**3 - s.R[-1]**3), m)
    def step(s, t, h, X):                      # settle: once falling back, a turning push that holds the shell at half its greatest size, and friction
        T = 1.1 * s.tta; fall = np.isfinite(s.tta); f = np.where(fall, np.clip((t - s.tta) / (.3 * np.where(fall, s.tta, 1)), 0, 1), 0.); g = G * s.M / s.R**2 + X; hold = f * (G * s.M / s.top**2 + X * 0 + 0) * .5 * (s.top / s.R)**3 * 4. * .5
        fr = np.where(fall, f * 12 / np.where(fall, T, 1), 0.); s.V = (s.V + h * (-g + LAM * s.R + hold)) / (1 + h * fr); s.R = s.R + h * s.V; new = (s.V < 0) & ~fall; s.tta[new] = t; s.top = np.where(fall, s.top, s.R)
def run(job):
    Mb, foot, lam0, k1, form, zc, nm, nc, hmax = job; a0 = A0[foot]; K1 = k1 * H0; t0 = time.time(); Mg, t, rad, vel = patch(Mb, zc, nm); te = tof(0.)
    M = np.geomspace(1e-3 * Mg, 300 * Mg, nm); mat = Matter(M, rad(M), vel(M)); Mc = np.geomspace(1e-4 * Mg, 250 * Mg, nc); r = rad(Mc); v = vel(Mc); F = 0 * r; old = None; hold = None; zs = [5., 3., 2., 1., .5, .2, .1, 0.]; tz = [tof(z) for z in zs]; res = {}; cross = None; hist = []; fails = 0; cut = 1.; why = ''; tries = 0
    while t < te - 1e-9:
        h = min(.004 * t, hmax, te - t) * cut; keep = (mat.R.copy(), mat.V.copy(), mat.tta.copy(), mat.top.copy()); nxt = [x for x in tz if x > t + 1e-9][0]; h = min(h, nxt - t); X = F / r**2
        mat.step(t + h, h, np.where(mat.R < r[0], X[0] * mat.R / r[0], np.interp(mat.R, r, X)) if lam0 else 0.)
        if old is None or h > 3 * hold: hh = h; rs, vs, Fs = r, v, F
        else: w = h / hold; c1, c2, hh = (1 + w)**2 / (1 + 2 * w), w * w / (1 + 2 * w), h * (1 + w) / (1 + 2 * w); rs, vs, Fs = c1 * r - c2 * old[0], c1 * v - c2 * old[1], c1 * F - c2 * old[2]
        old_ = (r, v, F); vn = v + (v - old[1]) * h / hold if (old is not None and h <= 3 * hold) else v.copy(); Hb = 3 * Hof(t + h); err = np.inf
        def resid(vn):
            rn = rs + hh * vn
            if (np.diff(rn) <= 0).any() or rn[0] <= 0: return None
            r3 = np.diff(np.append(0, rn)**3); f2 = np.append(0, rn**2 * vn); K = 3 * np.diff(f2) / r3; f1, fpp = fp(np.append(K, Hb), lam0, K1, form); mid = np.concatenate([[rn[0] / 2], (rn[1:] + rn[:-1]) / 2, [1.5 * rn[-1] - .5 * rn[-2]]]); d = np.diff(mid); q = C**2 / 4 * rn**2 / d
            Xn = (Fs + hh * q * np.diff(f1)) / rn**2; ax = 1 - np.abs(Xn) / a0
            if (ax <= 0).any(): return None
            g = G * mat.mass(rn, t + h) / rn**2; A = Xn / ax; return rn, r3, fpp, q, Xn, ax, vn - vs - hh * (A - Xn - g + LAM * rn), g
        o = resid(vn); vv = vn
        if o is None: vv = v.copy(); o = resid(vv)
        if o is None: vv = (Hb / 3) * rs / (1 - hh * Hb / 3); o = resid(vv)      # even stretching: no new push, so the limit |X| < a0 is met
        o2 = o
        for it in range(60 if o is not None else 0):
            rn, r3, fpp, q, Xn, ax, R_, g = o; s = hh * (1 / ax**2 - 1) * hh * q / rn**2      # dA/dX - 1
            up = fpp[1:-1] * 3 / r3[1:]; kd = fpp[:-1] * 3 * rn**2 / r3; dia = 1 + s * (np.append(up, 0) * rn**2 + kd); u_ = np.zeros((3, nc)); u_[1] = dia; u_[0, 1:] = -s[:-1] * up * rn[1:]**2; u_[2, :-1] = -s[1:] * fpp[1:-1] * 3 * rn[:-1]**2 / r3[1:]
            dv = -solve_banded((1, 1), u_, R_); e0 = np.abs(R_ / (1 + s)).max(); f_ = 1.
            while f_ > 1e-6:
                o2 = resid(vv + f_ * dv)
                if o2 is not None and (np.abs(o2[6]).sum() < np.abs(R_).sum() * (1 + 1e-9) or f_ < .02): break
                f_ *= .5
            if o2 is None: break
            vv = vv + f_ * dv; o = o2; err = np.abs(f_ * dv).max()
            if err < 1e-4: break
        if o is None or o2 is None or err > 1e-2:
            mat.R, mat.V, mat.tta, mat.top = keep; tries += 1; cut *= .5; old = None                    # sturdier first-order step after trouble
            if cut < 1e-5: cross = t; k = int(np.argmin(np.diff(r) / r[1:])); why = f'closest shells {np.diff(r)[k] / r[k + 1]:.1e} of their radius apart at {r[k]:.3g} kpc, falling {v[k] * KMS:.0f} km/s, X/a0 there {F[k] / r[k]**2 / a0:.3f}'; break
            continue
        cut = min(1., cut * 1.3); rn, Xn = o[0], o[4]; old, hold = old_, h; r, v, F = rn, vv, Xn * rn**2; t += h; sp = (np.diff(r) / r[1:]).min(); un = G * mat.mass(np.array([30., 100., 300.]), t) / np.array([30., 100., 300.])**2 / a0
        hist.append((t, *(np.interp([30, 100, 300], r, Xn) / (a0 * XL(un)))))
        if sp < 1e-5: cross = t; k = int(np.argmin(np.diff(r) / r[1:])); why = f'at {r[k]:.3g} kpc, falling {v[k] * KMS:.0f} km/s, X/a0 {Xn[k] / a0:.3f}'; break
        for z, x in zip(zs, tz):
            if abs(t - x) < 1e-9:
                p = np.array([10, 30, 100, 300, 1000.]); u = G * mat.mass(p, t) / p**2 / a0; res[z] = (*np.where(p > r[0], np.interp(p, r, Xn) / (a0 * XL(u)), np.nan), np.interp(100, r, v) * KMS, r[0], G * mat.mass(np.array([100.]), t)[0] / 1e4 / a0)
    j = [int(np.searchsorted(M, x * Mg)) for x in (.1, .5, 1.)]; hi = np.array(hist); late = hi[(hi[:, 0] > tof(.5)) & (hi[:, 0] < tof(0.))] if len(hi) else hi
    return job, res, [float(mat.tta[k]) for k in j], (cross, why) if cross is not None else None, t, tries, len(hist), (late[:, 1:].mean(0), late[:, 1:].std(0), (late[:, 1:] < .9).mean(0)) if len(late) and cross is None else None, time.time() - t0
def bare(Mb, zc, nm=120, hmax=.004):
    Mg, t, rad, vel = patch(Mb, zc, nm); M = np.geomspace(1e-3 * Mg, 300 * Mg, nm); mat = Matter(M, rad(M), vel(M))
    while t < tof(0.): h = min(.004 * t, hmax); mat.step(t + h, h, 0.); t += h
    return [float(mat.tta[int(np.searchsorted(M, x * Mg))]) for x in (.1, .5, 1.)]
def show(o):
    job, res, ta, cr, tl, fails, n, late, dt = o; Mb, foot, lam0, k1, form, zc, nm, nc, hm = job
    print(f'{foot}, {Mb:.0e} Msun, lam0 {lam0:g}, K1 {k1:g} H0, {form}, falls together near z = {zc:g} [{nm}+{nc} shells, {n} steps of at most {1e3*hm:g} Myr, {fails} retried, {dt:.0f} s]: matter turns round (inner tenth, half, whole) at ' + ', '.join(f'{x:.2f}' for x in ta) + ' Gyr; ' + (f'CLOCK SHELLS CROSS at {cr[0]:.2f} Gyr ({cr[1]})' if cr is not None else 'no crossing'), flush=True)
    if lam0:
        for z in (3., 2., 1., .5, .2, 0.):
            if z in res: print(f'      z = {z:<4g} extra pull over the law\'s at 10, 30, 100, 300, 1000 kpc: ' + ' '.join(f'{x:7.3f}' for x in res[z][:5]) + f'   clock at 100 kpc {res[z][5]:7.1f} km/s, u(100 kpc) {res[z][7]:.3f}')
        if late: print('      average from z = 0.5 on, scatter, share of the time below 0.9, at 30, 100, 300 kpc: ' + ', '.join(f'{a:.3f} +- {b:.3f} ({100 * c:.0f}%)' for a, b, c in zip(*late)))
if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else 'scan'; S = [(.2, .0045), (.15, .006), (.2, .0025), (.2, .008), (.3, .0025), (.1, .008)]
    if which == 'scan': J = [(Mb, f, l, k, 'root', 2., 120, 150, .004) for k, l in S for Mb in (1e11, 1e10) for f in A0][:int(sys.argv[2]) if len(sys.argv) > 2 else None]
    if which == 'steps': J = [(1e11, 'canonical', .0042, .2, 'root', 2., nm, nc, h) for nm, nc, h in ((120, 150, .002), (120, 300, .004), (240, 150, .004), (120, 100, .008))] + [(1e11, 'canonical', .0042, .2, 'one', 2., 120, 150, .004), (1e11, 'canonical', .0042, .2, 'none', 2., 120, 150, .004), (1e11, 'canonical', .0042, .2, 'root', 1., 120, 150, .004), (1e11, 'canonical', .0042, .2, 'root', 4., 120, 150, .004)]
    for Mb in (1e11, 1e10): print(f'{Mb:.0e} Msun with no law: turns round at ' + ', '.join(f'{x:.2f}' for x in bare(Mb, 2.)) + ' Gyr')
    with ProcessPoolExecutor(7) as ex:
        for o in ex.map(run, J): show(o)
