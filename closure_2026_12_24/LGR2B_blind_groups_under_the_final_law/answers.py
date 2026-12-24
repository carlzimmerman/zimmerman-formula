"""LGR2B known answers (a) to (c), and two checks of the count and of the spreading. python3 answers.py -> answers.out; answers.py sabotage -> must be refused, exit 1. (d) is read by answers.py d -> answers_d.out"""
from law import *
from scipy.special import erfc
mode = sys.argv[1] if len(sys.argv) > 1 else ''; sab = mode == 'sabotage'; out = open(os.path.join(HERE, 'answers' + ('_' + mode if mode else '') + '.out'), 'w'); bad = []
def say(x): print(x, flush=True); out.write(x + '\n'); out.flush()
def line(n, v, w, tol, rel=True):
    ok = abs(v / w - 1 if rel else v - w) <= tol; say(f"{'PASS' if ok else 'MISS'}  {n}: {v:.5g} against {w:.5g} (line {tol}{'' if rel else ' absolute'})"); ok or bad.append(n)
def end(): say(('REFUSED' if bad else 'NOT REFUSED') if sab else 'ALL PASS' if not bad else 'MISSED: ' + '; '.join(bad)); say(END); sys.exit(1 if bad else 0)
if mode == 'd':
    a, b = [miss('canonical', qratio(np.load(p), 'canonical'), 1) for p in (fnew(122, 1, 'canonical', 1, 'old'), fold('full', 122, 1, 'canonical', 1, 'main'))]; line('(d) miss of seed 122, gas alone, canonical, with GWP13\'s law, dex', a, b, .005, False); end()
B = body(2); N, L = 40000, 100.; m = np.full(N, 7.3e-4); sg = 300 * VK; rho = N / L ** 3 * m[0]
def make(x, v, m, seed, slip=0, wb=W900, cosmo=False, t=0.):
    s = Final(x, v, m, len(x), t, B, None, cosmo=cosmo, wb=wb, seed=seed); s.usemesh = False; s.slip = slip; return s
def gas(free, wb=W900, rounds=60, dt=.1 / (rho * RATE * K500)):
    c = np.zeros(5); led = np.zeros(6); stir = 0.
    for r in range(rounds):
        g = np.random.default_rng(100 + r); x = (g.random((N, 3)) - .5) * L; v = g.standard_normal((N, 3)) * sg; s = make(x, v, m, 1000 + r, int(sab), wb); s.calm[:] = g.random(N) >= free; cal = s.calm.copy(); inn = (np.abs(x) < 30).all(1); keep = []; f0 = s.collide
        def col(I, J): f0(I, J); keep.append((I, J, s.kind.copy()))
        s.collide = col; s.t = dt; s.meet(np.arange(N), True); I, J, k = keep[0]; q = inn[I]; w = np.sqrt(((v[I] - v[J]) ** 2).sum(1)); c += [q.sum(), (q & (w >= s.wb)).sum(), (q & (k == 1)).sum(), (q & (k == 2)).sum(), inn.sum()]; p = led[5]; led += s.led; led[5] = max(p, s.led[5])
        t = np.unique(np.r_[I[k == 1], J[k == 1]]); u = np.setdiff1d(np.unique(np.r_[I[k == 2], J[k == 2]]), t); stir = max(stir, np.abs(s.v[u] - v[u]).max(initial=0.))
    return c, led, stir
sh = lambda x: erfc(x) + 2 * x * np.exp(-x * x) / np.sqrt(np.pi); S = sh(900 / 600.)
c, led, stir = gas(0.); line('(a) meetings per charge', 2 * c[0] / c[4], .1, .03); line('(a) share at w_b or faster', c[1] / c[0], S, .01, False); line('(a) a breaking changes no motion, worst change over 300 km/s', stir / sg, 0, 0, False); line('(c) momentum of a touching pair, worst change over 300 km/s', led[5] / sg, 0, 1e-12, False)
c, led, _ = gas(0., 1e3); line('(a) warmth per touch over s^2', led[3] / led[0] / sg ** 2, 1.5 * QL * (2 - QL), .03)
c, led, stir = gas(.5); line('(a) half free: touches, between calm ones only, per charge', 2 * c[2] / c[4], .25 * .1 * (1 - S), .03); line('(a) half free: breakings with a calm one, per charge', 2 * c[3] / c[4], .75 * .1 * S, .03); line('(a) half free: a breaking changes no motion', stir / sg, 0, 0, False)
# (b) a thin cold stream flies through cold charge: 100 steps in which q x K x density x 200 km/s x time = 1
P = []; V = 400 * VK; n = 60000
for r in range(5):
    g = np.random.default_rng(r); T = .08; mp = 1 / (QL * RATE * K500 * T) / (n / L ** 3); x = np.r_[(g.random((n, 3)) - .5) * L, (g.random((300, 3)) - .5) * [30, 60, 60] - [18, 0, 0]]; v = np.zeros_like(x); v[n:, 0] = V; s = make(x, v, np.full(n + 300, mp), r, int(sab)); s.half = 0
    for q in range(100): s.x += .5 * T / 100 * s.v; s.t += T / 100; s.n = 0; s.meet(np.arange(n + 300), True); s.x += .5 * T / 100 * s.v
    P.append([s.v[n:, 0].mean() / V, s.cnt[0, 1] / s.cnt[0, 0]])
P = np.array(P); say(f'      drag, five draws: {P[:, 0].round(4)}'); line('(b) speed the stream keeps', P[:, 0].mean(), np.exp(-.5), .02)
line('(b) meetings drawn over the odds asked for', P[:, 1].mean(), 1, .01)
# charge that only spreads with the universe
t = age(1.); g = np.random.default_rng(9); x = (g.random((N, 3)) - .5) * L; v = H(1.) * x; s = make(x, v, m, 5, 0, cosmo=True, t=t); s.t = t + .01; hz = H(s.z()); s.v = hz * s.x; v = s.v.copy(); s.tm[:] = t; s.meet(np.arange(N), True); say(f'      {s.led[0]:.0f} touches'); line('charge that only spreads loses nothing: worst change over H x 100 kpc', np.abs(s.v - v).max() / (hz * L), 0, 1e-12, False)
end()
