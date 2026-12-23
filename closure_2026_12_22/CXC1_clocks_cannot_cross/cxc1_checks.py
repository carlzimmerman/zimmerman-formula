"""CXC1 checks on made-up cases, before any voting run: shock tubes with known answers, a halo left alone, a free fall of two far bodies.
  python3 cxc1_checks.py tubes | alone | fall"""
import sys, math, time
import numpy as np, mlx.core as mx
from scipy.optimize import brentq
import cxc1_core as C
f32 = lambda a: mx.array(np.asarray(a, dtype=np.float32))
bad = 0
def say(name, ok, txt):
    global bad; bad += (not ok); print('  [%s] %s  %s' % ('PASS' if ok else 'FAIL', name, txt), flush=True)

def tube(mode, gam, L, Rr, axis, T, n=400):
    """L, Rr = (rho, u, P or K); returns x, rho, u at time T"""
    sh = [4, 4, 4]; sh[axis] = n; sh = tuple(sh); N = int(np.prod(sh)); dx = 1.0 / n; x = (np.arange(n) + 0.5) * dx
    s = [None, None, None]; s[axis] = slice(None); w = x < 0.5; one = np.ones(sh)
    put = lambda a: one * a[tuple(s)]
    rho = put(np.where(w, L[0], Rr[0])); u = put(np.where(w, L[1], Rr[1])); q = put(np.where(w, L[2], Rr[2])); m = np.zeros((3,) + sh); m[axis] = rho * u
    e = q / (gam - 1) + 0.5 * rho * u ** 2 if mode == 0 else rho * q
    f = C.Fluid(f32(np.concatenate([rho.ravel(), m.ravel(), e.ravel()])), sh, gam, mode, 1e-9, 1e-12); t = 0
    while t < T - 1e-9:
        dt = min(0.55 * 1.7 * dx / float(f.speed()), T - t); f.step(dt / dx); mx.eval(f.U); t += dt
    r, v, p = f.parts(); k = [0, 0, 0]; k[axis] = slice(None); k = tuple(k)
    return x, np.array(r).reshape(sh)[k], np.array(v[axis]).reshape(sh)[k]
def sod(x, t, g=1.4):
    rl, pl, rr, pr = 1.0, 1.0, 0.125, 0.1; cl, cr = math.sqrt(g * pl / rl), math.sqrt(g * pr / rr)
    F = lambda p: (p - pr) * math.sqrt(2 / ((g + 1) * rr) / (p + (g - 1) / (g + 1) * pr)) + 2 * cl / (g - 1) * ((p / pl) ** ((g - 1) / 2 / g) - 1)
    p = brentq(F, 1e-3, 1); u = 2 * cl / (g - 1) * (1 - (p / pl) ** ((g - 1) / 2 / g)); r2 = rl * (p / pl) ** (1 / g); a = (g - 1) / (g + 1); r1 = rr * (p / pr + a) / (a * p / pr + 1); S = cr * math.sqrt((g + 1) / 2 / g * p / pr + (g - 1) / 2 / g); c2 = math.sqrt(g * p / r2)
    z = (x - 0.5) / t; ff = (2 / (g + 1) + a / cl * (0 - z)) ** (2 / (g - 1)) * rl
    return np.where(z < -cl, rl, np.where(z < u - c2, ff, np.where(z < u, r2, np.where(z < S, r1, rr))))
def dam(x, t, K, rl, rr):
    """gamma 2 without heat (shallow water, Stoker): P = K rho^2, c^2 = 2 K rho"""
    c = lambda r: math.sqrt(2 * K * r)
    F = lambda r: 2 * (c(rl) - c(r)) - (r - rr) * math.sqrt(K * (r + rr) / (r * rr))
    r1 = brentq(F, rr * (1 + 1e-9), rl); u = 2 * (c(rl) - c(r1)); S = r1 * u / (r1 - rr); z = (x - 0.5) / t
    ff = ((2 * c(rl) - z) / 3) ** 2 / (2 * K)
    return np.where(z < -c(rl), rl, np.where(z < u - c(r1), ff, np.where(z < S, r1, rr)))
if sys.argv[1] == 'tubes':
    for ax in range(3):
        x, r, u = tube(0, 1.4, (1, 0, 1), (0.125, 0, 0.1), ax, 0.2); e = np.mean(np.abs(r - sod(x, 0.2))) / np.mean(r); say('gas, Sod tube, axis %d' % ax, e < 0.012, 'mean error %.4f' % e)
        x, r, u = tube(1, 2.0, (1, 0, 1.0), (0.2, 0, 1.0), ax, 0.15); e = np.mean(np.abs(r - dam(x, 0.15, 1.0, 1, 0.2))) / np.mean(r); say('clock n = 1, dam break, axis %d' % ax, e < 0.01, 'mean error %.4f' % e)
    x, r, u = tube(1, 2.0, (1, 0, 1.0), (0.2, 0, 1.0), 0, 0.15); e = np.mean(np.abs(r - dam(x, 0.15, 1.3, 1, 0.2))) / np.mean(r); say('sabotage: wrong stiffness is noticed', e > 0.02, 'mean error %.4f' % e)
if sys.argv[1] == 'alone':
    for n, R, dx in ((1.0, 0.5, 0.04), (1.0, 1.0, 0.05), (3.0, 1.0, 0.04)):
        for cold in ('clock', 'bodies'):
            H = C.halo_lens(n, R, 3.5, 0.15); s = C.Sim([(H, (0, 0, 0), (0, 0, 0))], [2 * max(R, 1) + 0.4] * 3, dx, cold=cold, nswarm=10); t0 = time.time()
            c0 = C.smooth(s.maps()[0], dx, 0.05).max(); g0 = C.smooth(s.maps()[1], dx, 0.05).max(); lo, hi = 1, 1
            while s.t < 1.0: s.step(); 
            c1 = C.smooth(s.maps()[0], dx, 0.05).max() / c0; g1 = C.smooth(s.maps()[1], dx, 0.05).max() / g0; m, p = s.totals()
            say('left alone %.2f Gyr, n %.1f R %.2f, %s' % (s.t * C.GYR, n, R, cold), abs(c1 - 1) < 0.1 and abs(m / s.M0 - 1) < 0.01, 'central column x %.3f, gas x %.3f, mass x %.4f, %d steps, %.0f ms a step; M_clock %.2f, depth (%.0f km/s)^2' % (c1, g1, m / s.M0, s.nstep, 1000 * (time.time() - t0) / s.nstep, H['Mc'], 1000 * H['h0'] ** .5))
if sys.argv[1] == 'fall':
    H = C.halo_lens(1.0, 0.5, 2.5, 0.10, Rg=0.6); M = 2 * (H['Mc'] + H['Mg']); d0 = 1.6; v0 = 0.3; s = C.Sim([(H, (-d0 / 2, 0, 0), (v0 / 2, 0, 0)), (H, (d0 / 2, 0, 0), (-v0 / 2, 0, 0))], (3.2, 1.6, 1.6), 0.04, nswarm=10)
    while float(s.x[1, 0] - s.x[0, 0]) > 1.25: s.step()
    d = float(s.x[1, 0] - s.x[0, 0]); v = float(s.v[0, 0] - s.v[1, 0]); w = math.sqrt(v0 ** 2 + 2 * C.G0 * M * (1 / d - 1 / d0)); say('two round halos fall as two points', abs(v / w - 1) < 0.02, 'speed %.0f km/s at %.2f Mpc, points %.0f' % (1000 * v, d, 1000 * w)); m, p = s.totals(); say('momentum', np.abs(p).max() < 0.01 * M / 4 * v, 'left over %.1e of one halo\'s' % (np.abs(p).max() / (M / 2 * v / 2)))
print('faults:', bad); sys.exit(1 if bad else 0)
