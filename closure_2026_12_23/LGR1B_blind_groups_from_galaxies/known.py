"""LGR1B known answers. python3 known.py -> known.out; python3 known.py sabotage1|sabotage2: must be refused, exit 1"""
from lib import *
from scipy.special import erfc
sab = sys.argv[1] if len(sys.argv) > 1 else ''; out = open(os.path.join(HERE, 'known' + ('_' + sab if sab else '') + '.out'), 'w'); bad = []
def say(x): print(x, flush=True); out.write(x + '\n'); out.flush()
def line(n, v, w, tol, rel=True):
    ok = abs(v / w - 1 if rel else v - w) <= tol; say(f"{'PASS' if ok else 'MISS'}  {n}: {v:.5g} against {w:.5g} (line {tol}{'' if rel else ' absolute'})"); ok or bad.append(n)
B = body(2); rng = np.random.default_rng(5)
# (a) a gas at rest, 60 rounds of 40,000 points in a box 100 kpc wide; pairs begun inside the inner 60 kpc are counted
N, L = 40000, 100.; m = np.full(N, 7.3e-4); sg = 300 * VK
def gas(free, dt, wb=1., rounds=60):
    n = N / L ** 3 * m[0]; c = np.zeros(6); cs = 0
    for q in range(rounds):
        x = (rng.random((N, 3)) - .5) * L; v = rng.standard_normal((N, 3)) * sg; s = Run(x, v, m, N, 0., B, None, cosmo=False); s.a0 = A0['canonical']; s.depth = lambda f: np.full(len(f), (200 * VK) ** 2); s.usemesh = False; s.near = 0.; s.wb = wb * WB; s.nohand, s.half = sab == 'sabotage1', sab == 'sabotage2'
        s.calm[:] = 1; s.calm[rng.random(N) < free] = 0; calm0 = s.calm.copy(); s.rng = np.random.default_rng(1000 + q); s.t = dt; inn = (np.abs(x) < 30).all(1); keep = []; f0 = s.collide
        def col(I, J): keep.append((I, J)); f0(I, J)
        s.collide = col; e0 = (v ** 2).sum() / 2; s.meet(np.arange(N), True); I, J = keep[0]; cs += calm0.sum(); w = np.sqrt(((v[I] - v[J]) ** 2).sum(1)); k = inn[I]; cc = calm0[I] * calm0[J] > 0
        c += [k.sum(), (k & (w >= s.wb)).sum(), (k & cc & (w < s.wb)).sum(), inn.sum(), 0, 0]; led = s.led.copy(); gas.led = gas.led + led if q else led; de = (s.v ** 2).sum() / 2 - e0; gas.bal = max(gas.bal, abs(de - (led[4] - led[3])) / (led[3] + led[4] + 1e-30)) if q else abs(de - (led[4] - led[3])) / (led[3] + led[4] + 1e-30)
    return c, n * RATE * dt
c, p = gas(0., .1 / (N / L ** 3 * m[0] * RATE)); q = 800 / 600.; sh = erfc(q) + 2 * q * np.exp(-q * q) / np.sqrt(np.pi)
line('(a) meetings per charge (each pair counted for both)', 2 * c[0] / c[3], p, .03); line('(a) share at w_b or faster', c[1] / c[0], sh, .01, False)
line('(b) energy: change of motion against warmth and energy handed over, worst round', gas.bal, 0, 1e-9, False); line('(b) momentum of a pair, worst change over 300 km/s', gas.led[5] / sg, 0, 1e-12, False)
line('(b) energy handed over per calm charge that broke, over its y', gas.led[4] / (2 * gas.led[1] - gas.led[2]) / (200 * VK) ** 2, 1, 1e-9)
c, p = gas(0., .1 / (N / L ** 3 * m[0] * RATE), wb=1e3); line('(a) warmth per soft meeting over s^2', gas.led[3] / gas.led[0] / sg ** 2, 1.5, .03)
c, p = gas(.5, .1 / (N / L ** 3 * m[0] * RATE)); line('(a) half free: slow meetings between calm ones per charge', 2 * c[2] / c[3], .25 * p * (1 - sh), .03); line('(a) half free: fast ones with a calm one per charge', 2 * c[1] / c[3], .75 * p * sh, .03)
if sab: say('REFUSED' if bad else 'NOT REFUSED'); sys.exit(1 if bad else 0)
# (c) depth in a round halo on the law round body 2, and what is left of the push's momentum with lumps
def halo(foot, n=None, seed=3, mp=1.46e-3):
    a = A0[foot]; r = np.geomspace(1, 1500, 4000); b = G * B['Mt'] * B['f'](r) / (a * (r * r + 0.)); D0 = Y0 / (1 + Y0); K = Klaw(b)
    for _ in range(200): E = b + K; K = np.maximum(E / (1 + E), D0) + EPS * E
    e = np.searchsorted(r, 700.); r, K, b = r[:e], K[:e], b[:e]; M = K * a * r * r / G; n = n or int(M[-1] / mp); rr = np.interp((np.arange(n) + .5) / n, M / M[-1], r); d = np.random.default_rng(seed).standard_normal((n, 3)); d /= np.sqrt((d ** 2).sum(1))[:, None]
    y = np.zeros(e); g = a * (b + K); y[:-1] = np.cumsum((.5 * (g[1:] + g[:-1]) * np.diff(r))[::-1])[::-1]
    # outside the edge the push falls with D = M/r^2 until D0
    R = np.geomspace(r[-1], 3 * r[-1], 2000); Eo = Epush(G * M[-1] / (a * R * R), D0); y += a * np.sum(.5 * (Eo[1:] + Eo[:-1]) * np.diff(R)); return rr[:, None] * d, np.full(n, M[-1] / n), r, K, y
for f in A0:
    x, m, r, K, y = halo(f, 150000); s = Run(x, 0 * x, m, len(x), 0., B, f, cosmo=False, bodym=B['Mt'], D0=Y0 / (1 + Y0)); s.usemesh = True; s.domesh()
    for R in (20., 50., 100., 200.):
        d = rng.standard_normal((200, 3)); d /= np.sqrt((d ** 2).sum(1))[:, None]; P = R * d; line(f'(c) {f} depth at {R:.0f} kpc, km^2/s^2', s.depth(None, P).mean() / VK ** 2, np.interp(R, r, y) / VK ** 2, .03); say(f'      mesh alone {np.maximum(s.mesh.at(P, s.cen, "y"), 0).mean() / VK ** 2:.5g}')
    P = np.array([[0, 0, 100.]]); u = np.geomspace(100, 4000, 3000); e = np.sqrt((s.P(pull(P / 100 * u[:, None], 5., x, m, m, np.full(len(x), 5.), s.cen)[1], P / 100 * u[:, None]) ** 2).sum(1)); say(f'      at 100 kpc by one long line, the page\'s way: {(.5 * (e[1:] + e[:-1]) * np.diff(u)).sum() / VK ** 2:.5g}'); t = time.time(); s.domesh(); say(f'      one set of meshes: {time.time() - t:.2f} s')
    c = np.sqrt((s.mesh.at(x, s.cen, 'c') ** 2).sum(1)); g = np.sqrt((s.P(pull(x, 5., x, m, m, np.full(len(x), 5.), s.cen)[1], x) ** 2).sum(1)); say(f'      part that is no gradient over the push, round halo: {(c * m).sum() / (g * m).sum():.4f}')
    for X, mm, mesh in [(X, mm, q) for X, mm in ((np.r_[x, .5 * x + [450., 0, 0], .4 * x + [0, 700., 200.]], np.r_[m, m / 4, m / 5]), (np.r_[x, .5 * x + [250., 0, 0]], np.r_[m, m / 4])) for q in (False, True)]: s = Run(X, 0 * X, mm, len(X), 0., B, f, cosmo=False, bodym=B['Mt'], D0=Y0 / (1 + Y0), mesh=mesh); s.xb = np.zeros(3); say(f"      {f} lumps, {len(X) // len(x)}, {'potential' if mesh else 'stand-in'}: net push on all over the sum of its sizes {np.sqrt((((s.p * mm[:, None]).sum(0)) ** 2).sum()) / (np.sqrt((s.p ** 2).sum(1)) * mm).sum():.4f}")
# (d) a halo at rest on the law stays there, meetings on, 3 Gyr
for f in A0:
    x, m, r, K, y = halo(f); s = Run(x, 0 * x, m, len(x), 0., B, f, cosmo=False, bodym=B['Mt'], D0=Y0 / (1 + Y0)); t = time.time(); L = []; R = np.array([50., 100, 200, 300, 500]); k0 = s.read(s.xb, R)[0]
    for q in range(30): s.step(s.t + .1); L.append(s.read(s.xb, R)[:2].sum(0))
    L = np.array(L) / k0; say(f"(d) {f} {len(x)} points, {time.time() - t:.0f} s: K over start, mean of last Gyr at 50 100 200 300 500 kpc: {np.round(L[-10:].mean(0), 3)}; furthest single {np.round(L[np.abs(L - 1).argmax(0), range(5)], 3)}; free {1 - s.calm.mean():.4f}; body moved {np.sqrt((s.xb ** 2).sum()):.1f} kpc")
    for q in (1, 3): line(f'(d) {f} K at {R[q]:.0f} kpc, mean of last Gyr over start', L[-10:, q].mean(), 1, .08)
say('ALL PASS' if not bad else 'MISSED: ' + '; '.join(bad)); say(END)
