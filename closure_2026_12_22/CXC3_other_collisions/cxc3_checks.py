"""CXC3 known answers (a) to (c), before the runs. FROZEN_CRITERIA.md section 5.  python3 -B cxc3_checks.py -> cxc3_checks.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, time, sys; import numpy as np, cxc3_lib as L
from scipy.optimize import brentq
from scipy.ndimage import gaussian_filter
from cxc3_lib import _L, P, f_, n_
LG = []; BAD = []
def say(ok, t): s = ("PASS " if ok else "FAIL ") + t; print(s, flush=True); LG.append(s); BAD.append(not ok)
def tube(mode, g, l, r, ax, T, n=400):
    sh = [4, 4, 4]; sh[ax] = n; N = int(np.prod(sh)); dx = 1. / n; x = (np.arange(n) + .5) * dx; s = [None] * 3; s[ax] = slice(None); put = lambda i: np.ones(sh) * np.where(x < .5, l[i], r[i])[tuple(s)]; rho, q = put(0), put(1); U = np.concatenate([rho.ravel(), np.zeros(3 * N), (q / (g - 1) if mode == 0 else rho * q).ravel()]).astype(np.float32); W = np.empty(6 * N, np.float32); t = 0
    while t < T - 1e-7: dt = min(.55 * 1.7 * dx / _L.speed(n_(N), P(U), mode, f_(g), f_(1e-9), f_(1e-12)), T - t); _L.step(*sh, P(U), mode, f_(g), f_(1e-9), f_(1e-12), f_(dt / dx), P(W)); t += dt
    k = [0] * 3; k[ax] = slice(None); return x, U[:N].reshape(sh)[tuple(k)].astype(float)
def sod(x, t, g):
    rl, pl, rr, pr = 1., 1., .125, .1; cl, cr = math.sqrt(g * pl / rl), math.sqrt(g * pr / rr); F = lambda p: (p - pr) * math.sqrt(2 / ((g + 1) * rr) / (p + (g - 1) / (g + 1) * pr)) + 2 * cl / (g - 1) * ((p / pl) ** ((g - 1) / 2 / g) - 1); p = brentq(F, 1e-3, 1); u = 2 * cl / (g - 1) * (1 - (p / pl) ** ((g - 1) / 2 / g)); r2 = rl * (p / pl) ** (1 / g); a = (g - 1) / (g + 1); r1 = rr * (p / pr + a) / (a * p / pr + 1); S = cr * math.sqrt((g + 1) / 2 / g * p / pr + (g - 1) / 2 / g); c2 = math.sqrt(g * p / r2); z = (x - .5) / t; return np.where(z < -cl, rl, np.where(z < u - c2, rl * np.maximum(2 / (g + 1) - a / cl * z, 1e-9) ** (2 / (g - 1)), np.where(z < u, r2, np.where(z < S, r1, rr))))
def dam(x, t, K, rl, rr):
    c = lambda r: math.sqrt(2 * K * r); r1 = brentq(lambda r: 2 * (c(rl) - c(r)) - (r - rr) * math.sqrt(K * (r + rr) / (r * rr)), rr * (1 + 1e-9), rl); u = 2 * (c(rl) - c(r1)); S = r1 * u / (r1 - rr); z = (x - .5) / t; return np.where(z < -c(rl), rl, np.where(z < u - c(r1), ((2 * c(rl) - z) / 3) ** 2 / (2 * K), np.where(z < S, r1, rr)))
if __name__ == "__main__":
    t0 = time.time(); er = lambda r, e: np.abs(r - e).mean() / r.mean()
    for ax in range(3): x, r = tube(0, 5 / 3., (1, 1), (.125, .1), ax, .2); y, q = tube(1, 2., (1, 1.), (.2, 1.), ax, .15); say(max(er(r, sod(x, .2, 5 / 3.)), er(q, dam(y, .15, 1., 1, .2))) < .03, "(a) direction %d: Sod's tube for the gas, mean error %.4f; dam break for the clock, %.4f" % (ax, er(r, sod(x, .2, 5 / 3.)), er(q, dam(y, .15, 1., 1, .2))))
    say(er(q, dam(y, .15, 1.3, 1, .2)) > 5 * er(q, dam(y, .15, 1., 1, .2)), "    a clock 1.3 times stiffer would be noticed, five times the error at least: %.4f" % er(q, dam(y, .15, 1.3, 1, .2)))
    for R in (.3, .5, 1.):
        dx = min(.04, R / 10); H = L.halo_lens(1., R, 3.5, .15); s = L.Sim([(H, (0, 0, 0), (0, 0, 0))], [2.6] * 3, dx, mg=0.); f = lambda: gaussian_filter(s.rc.reshape(s.sh).sum(2, dtype=float) * dx, .05 / dx).max(); c0 = f(); hi = [1.]; t1 = time.time()
        while s.t < 1 / L.GYR: s.step(); hi.append(f() / c0) if s.n % 20 == 0 else 0
        say(max(abs(q - 1) for q in hi) < .1, "(b) a halo left alone for 1 Gyr, R %.1f Mpc: central column between %.3f and %.3f of the start, mass %.4f; %d steps, %.2f s a step" % (R, min(hi), max(hi), s.totals()[0] / s.M0, s.n, (time.time() - t1) / s.n))
    for R in (.5, .35):
        o = json.load(open(L.HERE + "/../CXC2_bullet_scene/cases/clock_n1_R%g_b300_v2700_m1.5.json" % R)); s, v0 = L.scene(1., R, .3, o["vf"], (3.5, 2.3), mg=.015, dx=o["cell"] / 1000); q = 9; best = 9; t1 = time.time()
        while True:
            s.step(); p = q; q = float(np.linalg.norm(s.x[1] - s.x[0])); best = min(best, q)
            if q > best + .05 and q >= .721: break
        k = L.look(s, True); al = L.look(s); w = s.x[1] - s.x[0]; v = float(w @ (s.v[1] - s.v[0]) / q); mine = [1000 * z for z in (k[0][0], k[1][0], k[0][1], k[1][1])]; tot = [1000 * z for z in o["s"] + o["maps"]["50"]["d"]]
        say(max(abs(a - b) for a, b in zip(mine, tot)) < 40 and abs(1000 * v / o["v"] - 1) < .1, "(c) CXC2's case R %.2f: gas lags %.0f and %.0f kpc (there %.0f, %.0f), lens peaks %.0f and %.0f from the galaxies (there %.0f, %.0f), along the line to the gas %.2f and %.2f of the gas lag, %.0f km/s (there %.0f); %d steps, %.0f s" % (R, *mine[:2], *tot[:2], *mine[2:], *tot[2:], al[0][1] / al[0][0], al[1][1] / al[1][0], 1000 * v, o["v"], s.n, time.time() - t1))
    LG.append("%s, %.0f s" % ("ALL PASS" if not any(BAD) else "%d FAIL" % sum(BAD), time.time() - t0)); print(LG[-1]); LG.append("CXC3; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(L.HERE + "/cxc3_checks.out", "w").write("\n".join(LG) + "\n")
