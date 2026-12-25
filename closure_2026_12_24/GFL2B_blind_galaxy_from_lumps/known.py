"""GFL2B known answers. known.py gas | field | halo canonical|alt | round ; with a last word 'sabotage' each of gas, field, halo must be refused, exit 1. Writes known_<what>.out. (g) and (f) are read by grade.py."""
from lib import *
from scipy.special import erfc
import run as R1
a = sys.argv[1:]; sab = a[-1] == 'sabotage'; a = a[:-1] if sab else a; out = open(os.path.join(HERE, 'known_' + '_'.join(a) + ('_sabotage' if sab else '') + '.out'), 'w'); bad = []
def say(x): print(x, flush=True); out.write(x + '\n'); out.flush()
def line(n, v, w, tol, rel=False): ok = abs(v / w - 1 if rel else v - w) <= tol; say(f"{'PASS' if ok else 'MISS'}  {n}: {v:.5g} against {w:.5g} (line {tol}{'' if rel else ' absolute'})"); ok or bad.append(n)
def end(): say(('REFUSED' if bad else 'NOT REFUSED') if sab else 'ALL PASS' if not bad else 'MISSED: ' + '; '.join(bad)); say(END); sys.exit(1 if bad else 0)
if a[0] == 'gas':
    N, B = 40000, 100.; mp = 6.6e-5; sg = 300 * VK; rho = N * mp / B ** 3
    def make(x, v, mp, seed): s = Run(x, v, np.full(len(x), mp), 0., None, cosmo=False, eps=.001, seed=seed, one=int(sab)); s.meetings = True; return s
    def gas(free, dt, rounds=40, wb=None):
        c = np.zeros(4); led = np.zeros(6); cnt = np.zeros(4)
        for r in range(rounds):
            g = np.random.default_rng(r); x = (g.random((N, 3)) - .5) * B; v = g.standard_normal((N, 3)) * sg; s = make(x, v, mp, 500 + r); s.calm[:] = g.random(N) >= free; ed = 1.
            s.rho[:] = rho; s.t = dt; s.meet(np.arange(N), True); p = led[5]; led += s.led; led[5] = max(p, s.led[5]); cnt += s.cnt
        return led, cnt, N * rounds
    # pairs are drawn for every point; the box edge has a lower density, so the odds are held against the densities the program itself found, and those against N/V inside
    dt = .1 / (RATE * rho); sh = lambda y: erfc(y) + 2 * y * np.exp(-y * y) / np.sqrt(np.pi); X = sh(900 / 600.)
    s = make((np.random.default_rng(1).random((N, 3)) - .5) * B, np.zeros((N, 3)), mp, 1); s.t = 1e-9; s.meet(np.arange(N), True); inn = (np.abs(s.x) < 35).all(1); line('(a) density inside the box over the true one', s.rho[inn].mean(), rho, .04, True)
    led, cnt, n = gas(0., dt); line('(a) meetings over the odds asked for', (led[0] + led[1]) / cnt[0], 1, .03); line('(a) share at w_b or faster', led[1] / (led[0] + led[1]), X, .01); line('(c) momentum of a touching pair, worst change over 300 km/s', led[5] / sg, 0, 1e-12)
    W = WB; globals()['WB'] = 1e9; import lib; lib.WB = 1e9; led, cnt, n = gas(0., dt); line('(a) warmth of a touch over s^2', led[3] / led[0] / sg ** 2, 1.5 * QL * (2 - QL), .03, True); led, cnt, n = gas(0., 100 * dt, 4); line('(a) ten meetings a round, touches only: made over asked', led[0] / cnt[0], 1, .03); lib.WB = W
    led, cnt, n = gas(.5, dt); line('(a) half free: touches over the odds', led[0] / cnt[0], .25 * (1 - X), .03, True); line('(a) half free: breakings over the odds', led[1] / cnt[0], .75 * X, .03, True)
    P = []; nb = 60000; V = 400 * VK
    for r in range(5):
        g = np.random.default_rng(r); T = .08; mq = 1 / (QL * RATE * T) / (nb / B ** 3); x = np.r_[(g.random((nb, 3)) - .5) * B, (g.random((300, 3)) - .5) * [30, 60, 60] - [18, 0, 0]]; v = np.zeros_like(x); v[nb:, 0] = V; s = make(x, v, mq, r); s.eps0 = .001
        for q in range(100): s.x += .5 * T / 100 * s.v; s.t += T / 100; s.n = 0; s.meet(np.arange(nb + 300), True); s.x += .5 * T / 100 * s.v
        P.append(s.v[nb:, 0].mean() / V)
    say(f'      drag, five draws: {np.round(P, 4)}'); line('(b) speed a thin stream keeps', np.mean(P), np.exp(-.5), .03, True); end()
if a[0] == 'field':
    N = 128; u = np.arange(N) - N / 2 + .5; X = np.meshgrid(u, u, u, indexing='ij')
    for n, thr, amp in (('threshold of today', D00, 1.), ('threshold of redshift 2, stronger bells', .22, 2.)):
        hh = [0., 0., 0.]
        for c, s, A in (((-12, 3, 0), (9, 9, 5), 40), ((18, -8, 5), (6, 8, 6), 16), ((2, 20, -14), (5, 5, 7), 9)):
            d = [(q - c0) / s0 for q, c0, s0 in zip(X, c, s)]; y = amp * A * np.exp(-.5 * (d[0] ** 2 + d[1] ** 2 + d[2] ** 2)); hh = [b + y * e / f for b, e, f in zip(hh, d, s)]
        m = np.sqrt(sum(q * q for q in hh)); D = np.where(m > 0, np.maximum(thr, m / (1 + m)) + F.EPSP * m, 0) / np.maximum(m, 1e-30); D0 = F._W.setdefault(N, F.Waves(N)).along([mx.array((D * q).astype(np.float32)) for q in hh]); size = np.sqrt(sum((q * q).sum() for q in hh))
        r = np.sqrt(sum(np.array(q).astype(float) ** 2 for q in D0)) + 1e-30; st = [np.array(q) * Epush(r, thr) / r for q in D0]; so, _, k, e = F.solve(D0, thr, tol=2e-4, nmax=900); er = lambda s: np.sqrt(sum(((np.array(p) - q) ** 2).sum() for p, q in zip(s, hh))) / size
        say(f'      {n}: strongest push {m.max():.2f} a0, {k} rounds; the stand-in is off by {er(st):.3f}'); line(f'(i) {n}: miss of the answer over the size of the push', er(st if sab else so), 0, .002)
    if sab: end()
    for f in A0:
        for mp, w in ((8.2e-6, 1), (6.6e-5, 0)):
            z = []
            for sd in (11, 12, 13):
                x, m, _ = lawhalo(f, sd, mp); Y = np.where(x[:, :1] > 0, x * [1.15, 1, 1], x); s = Run(Y, 0 * Y, m, 0., f, cosmo=False, ballat=(0, 0, 0), gather=False, meet=False); z.append((s.book['net_cube'], s.book['net_standin'])); nn = np.sqrt((((m[:, None] * s.p).sum(0)) ** 2).sum()) / (m * np.sqrt((s.p ** 2).sum(1))).sum()
            z = np.array(z); t = f'(ii) {f}, one half stretched, points of {mp:.1e}e12 Msun: net push over mean push, three draws {z[:, 0].round(5)}, stand-in {z[:, 1].round(4)}, after the rest is taken off {nn:.1e}'; say('      ' + t)
            if w: line(f'(ii) {f}, mean of the draws, before the rest is taken off', z[:, 0].mean(), 0, .002)
        x, m, _ = lawhalo(f, 5); p = [Run(x, 0 * x, m, 0., f, cosmo=False, ballat=(0, 0, 0), gather=False, meet=False, solver=q) for q in (True, False)]; r = np.sqrt((x ** 2).sum(1)); v = vote_r(f)
        for R in v[:-1]: q = (r > .85 * R) & (r < 1.15 * R); b = [((s.p[q] * x[q]).sum(1) / r[q]).mean() for s in p]; line(f'(iii) {f} round halo, {R:.0f} kpc: mean push by the field over the stand-in', b[0] / b[1], 1, .01)
    end()
if a[0] == 'halo':
    f = a[1]; x, m, _ = lawhalo(f); s = Run(x, 0 * x, m, 0., f, cosmo=False, ballat=(0, 0, 0), gather=False, push=not sab); v = vote_r(f); d = []; T = time.time()
    for k in range(60):
        s.step(.05 * (k + 1)); r = np.sqrt(((s.x - s.xb) ** 2).sum(1)); M = np.array([m[r < y].sum() for y in v]); d.append(dmiss(f, v, M))
        if k % 10 == 9: say(f'      t {s.t:.2f} {time.time() - T:.0f} s d {np.round(d[-1], 3)} calm {s.calm.mean():.3f} ball at {np.round(s.xb, 1)} touches {s.led[0]:.0f}')
        if sab and k == 19: break
    d = np.mean(d[-21:], 0)
    for R, y in zip(v, d): line(f'(d) {f} {R:.0f} kpc', y, 0, .06 if R == v[-1] else .03)
    end()
if a[0] == 'round':
    import json
    for f in A0:
        p = R1.fn(0, 'main', f, 1)
        if not os.path.exists(p): say(f + ' not there yet'); bad.append(f); continue
        o = np.load(p); v = vote_r(f); g = json.load(open(os.path.join(REPO, '_external_data', 'gwp14', 'gal', f'{f}_1e+11_7_main.json'))); i = np.searchsorted(RAD, v - 1e-6); d = dmiss(f, v, o['M'][-21:, :2].sum(1)[:, i]).mean(0); w = np.interp(np.log(v), np.log(g['rr']), g['d']); say(f"      {f}: d {np.round(d, 3)}; GWP14 {np.round(w, 3)}; ball at {np.round(o['xe'], 0)}, calm {o['calm'].mean():.3f}, made over asked {o['cnt'][1] / o['cnt'][2]:.3f}")
        for R, y, z in zip(v, d, w): line(f'(e) {f} {R:.0f} kpc', y, z, .10 if R == v[-1] else .06)
    end()
