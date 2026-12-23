"""TCL2 blind: known answers (a), (b), (c). python3 known.py -> known.out ((d) and (e) are in score.py)"""
import os
from scipy.optimize import brentq
from model import *
OUT = open(os.path.join(HERE, 'known.out'), 'w')
def say(s): print(s, flush=True); OUT.write(s + '\n')
ok = True
none = np.zeros(1)

# (a) cold halo at rest on the law round the X-COP body, space stands still (no Hubble flow, no mean, no Lambda)
f = body_table('XCOP'); Mt = 144.
for foot, a0 in A0.items():
    eps, D0 = .003, .08 / 1.08; g = np.geomspace(10, 3000, 6000); b = G * Mt * np.where(g < 2000, np.interp(g, np.linspace(0, 2000, 16001), f), 1) / (a0 * g * g)
    # at rest: E = K + b and max(D0, E/(1+E)) + eps E = K
    K = np.array([brentq(lambda E: max(D0, E / (1 + E)) + eps * E - (E - x), 1e-6, 1e4) - x for x in b])
    M = K * a0 * g * g / G
    for tau in (0., 1.):
        n = 12000; E = np.linspace(M[0], M[-1], n + 1); E[0] = 0; mid = .5 * (E[1:] + E[:-1]); keep = mid > M[0]
        E = np.concatenate([[0], E[1:][keep]]); m = np.diff(E); mid = .5 * (E[1:] + E[:-1]); keep = mid > M[0]
        r = np.interp(mid, M, g); v = np.zeros(len(r)); L = np.zeros(len(r))
        ro = np.array([5.]); mo = np.array([Mt]); vo = np.zeros(1)        # one ordinary shell inside R_b: it becomes the body
        p = P(G, a0, 0, H0, Om, 0, eps, D0, 0, tau, 0., 10., Mt, 2000., H0, .05, 0., 5., .05, .02, 1, 1, 0, 1)
        o = call(p, r, v, m, L, ro, vo, mo, f, np.linspace(0, 5, 251), [100, 300, 1000.])
        want = np.interp([100, 300, 1000], g, K); d = np.abs(o[0] / want - 1).max(0); good = d.max() < .02; ok &= good
        say(f'(a) {foot}, tau {tau or "none"}: K asked {np.round(want, 3)}, largest departure in 5 Gyr {np.round(100 * d, 2)} per cent: {"PASS" if good else "FAIL"}')

# (b) uniform ball, no push, no loss, no sideways motion, no body; textbook: quadrature of the ball's energy equation with Lambda
t0 = age(30); n, no = 8000, 2000; M1 = 1000.; dl = .069
E = np.linspace(0, M1, n + 1); mid = .5 * (E[1:] + E[:-1]); r, v = start(mid, dl, t0); Eo = np.linspace(0, M1, no + 1); mio = .5 * (Eo[1:] + Eo[:-1]); ro, vo = start(mio, dl, t0)
rr, vv = r[-1], v[-1]; lam = OL * H0 ** 2; en = .5 * vv ** 2 - G * mid[-1] / rr - lam * rr ** 2 / 6 * 3
pot = lambda x: 2 * (en + G * mid[-1] / x + .5 * lam * x * x)
x = np.linspace(rr, 20 * rr, 20001)
rta = brentq(pot, rr, rr * 200) if pot(rr * 200) < 0 else brentq(pot, rr, x[np.argmax(pot(x) < 0)])
tta = t0 + quad(lambda u: 2 * u * (rta - rr) / np.sqrt(max(pot(rta - (rta - rr) * u * u), 1e-30)), 0, 1, limit=400)[0]
p = P(G, A0['canonical'], OL, H0, Om, RC * Ob * 5.41, .003, .074, 0, 0., 0., 10., 1., 2000., H0, .05, t0, tta * 1.2, .05, .02, 0, 0, 1, 1)
o = call(p, r, v, np.diff(E) * 5.41 / 6.41, np.zeros(n), ro, vo, np.diff(Eo) / 6.41, f, [tta * 1.2])
tt = o[3]; s = tt[n // 10:]; good = np.abs(s / tta - 1).max() < .005; ok &= good
say(f'(b) turn at {tta:.4f} Gyr by the book; shells (outer nine tenths) {s.min():.4f} to {s.max():.4f}: {"PASS" if good else "FAIL"}')

# (c) two streams through each other in empty space (no gravity, no push)
for tau in (.5, 4.):
    n = 8000; r = np.linspace(1e5, 1.4e5, n); u = 200.; s = np.where(np.arange(n) % 2, 1., -1.); v = u * s
    p = P(G, A0['canonical'], 0, H0, Om, 0, .003, .074, 0, tau, 0., 10., 1., 2000., H0, .05, 0., 2., .05, .02, 0, 0, 0, 0)
    call(p, r, v, np.ones(n), np.zeros(n), none + 9e9, none * 1, none * 1, f, [2.])
    q = slice(n // 4, 3 * n // 4); rel = (v[q][s[q] > 0].mean() - v[q][s[q] < 0].mean()) / (2 * u); w = np.exp(-2 / tau); good = abs(rel / w - 1) < .01; ok &= good
    say(f'(c) tau {tau}: relative speed after 2 Gyr {rel:.6f}, asked {w:.6f}: {"PASS" if good else "FAIL"}')

# the push rule itself
w = 0
for D0 in (.02, .074, .5, 2.):
    for D in np.concatenate([np.linspace(.001, 3, 500)]):
        E = lib.push_E(D, D0, .003); w = max(w, abs((max(D0, E / (1 + E)) + .003 * E if E > 0 else D) - D))
say(f'(rule) largest misfit of the solved push rule {w:.1e}'); ok &= w < 1e-9
say('KNOWN ANSWERS a, b, c: ' + ('PASS' if ok else 'FAIL'))
