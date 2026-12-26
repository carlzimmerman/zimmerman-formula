"""CLS1B known answers, section 6 of the page. python3 checks.py [a b c d e f g] -> checks.out; python3 checks.py h -> the stored run of LGR2B once more, checks_h.out"""
from halos import *
from scipy.special import erfc
which = sys.argv[1:] or list('abdefgc'); hh = which == ['h']; out = open(os.path.join(ME, 'checks_h.out' if hh else 'checks.out' if len(which) == 7 else 'checks_' + ''.join(which) + '.out'), 'w'); bad = []
def say(x): print(x, flush=True); out.write(x + '\n'); out.flush()
def line(n, v, w, tol, rel=True, over=False):
    ok = v > w if over else abs(v / w - 1 if rel else v - w) <= tol; say(f"{'PASS' if ok else 'MISS'}  {n}: {v:.5g} against {'more than ' if over else ''}{w:.5g}" + ('' if over else f" (line {tol}{'' if rel else ' absolute'})")); ok or bad.append(n)
rng = np.random.default_rng(12); unit = lambda n, r=rng: (lambda d: d / np.sqrt((d ** 2).sum(1))[:, None])(r.standard_normal((n, 3)))
D00 = Y0 / (1 + Y0)
def small_body(M, a=5.): return dict(st=1, Mt=M, f=lambda u: (np.asarray(u, float) / (np.asarray(u, float) + a)) ** 2)
def lawhalo(B, foot, n, seed=3, rmax=700.):
    """calm charge at rest on the law round the body B, out to where the push ends or rmax"""
    a = A0[foot]; r = np.geomspace(.5, 3000, 6000); b = G * B['Mt'] * B['f'](np.minimum(r, 2000)) / (a * r * r); K = Klaw(b)
    for _ in range(300): E = b + K; K = np.maximum(E / (1 + E), D00) + EPS * E
    e = min(np.searchsorted(r, rmax), np.argmax(K <= D00 * 1.02) or len(r)); M = np.maximum.accumulate(K[:e] * a * r[:e] ** 2 / G); q = (np.arange(n) + .5) / n; rr = np.interp(q, M / M[-1], r[:e]); return rr[:, None] * unit(n, np.random.default_rng(seed)), M[-1], r[e - 1]
def still(x, v, m, nc, B, foot, link=60., **kw): return Halos(x, v, m, nc, 0., B, foot, cosmo=False, bodym=B['Mt'] if B else None, D0=D00, link=link, **kw)
if hh:
    import run as R1b
    p = os.path.join(DATA, 'onepush_122_1.npz'); B = body(1); lib.ZOBS = .02; fine = np.load(fold('coarse', 122, 1))['fine']
    if not os.path.exists(p):
        x, v, m, nc, t0, info = begin(122, B, fine); S = Halos(x, v, m, nc, t0, B, 'canonical', seed=1122, mode='one', link=1.); T = time.time(); O, fell = R1.go(S, .2 * box(B) / NG, 'one push, 122 body 1', ck=p + '.ck'); np.savez(p, body=O['body'], led=S.led, calm=S.calm); say(f'      {time.time() - T:.0f} s, {S.n} large steps')
    a, b = np.load(p), np.load(fnew(122, 1, 'canonical', 1, 'vote')); q = [miss('canonical', qratio(o, 'canonical'), 1) for o in (a, b)]; line('(h) LGR2B, seed 122, gas alone, canonical: miss, dex', q[0], q[1], .03, False); say(f"      touches {a['led'][0]:.0f} against {b['led'][0]:.0f}, breakings {a['led'][1]:.0f} against {b['led'][1]:.0f}")
if 'a' in which:
    B = body(2)
    for f in A0:
        x, M, R = lawhalo(B, f, 60000); y, M2, _ = lawhalo(small_body(.1), f, 6000, 4); x = np.r_[x, y + [350., 100, 0]]; m = np.r_[np.full(60000, M / 60000), np.full(6000, M / 60000)]; v = 0 * x
        o = lib.Run(x, v, m, len(x), 0., B, f, cosmo=False, bodym=B['Mt'], D0=D00); s = still(x, v, m, len(x), B, f, off=False); s.own[:] = 1; s.great = 1; s.shr[:] = 1; s.mesh.solve(x, m, s.cen, s.a0, s.D0(), 0., None, 6.); i = np.arange(len(x)); p = s.pushon(i); g = own_pull(x, 5., s.own, x, m, np.full(len(x), 5.), s.own, s.cen); g0 = pull(x, 5., x, m, m, np.full(len(x), 5.), s.cen)[1]
        line(f'(a) {f} own pull against LGR1B, largest difference over the mean size', np.sqrt(((g - g0) ** 2).sum(1)).max() / np.sqrt((g0 ** 2).sum(1)).mean(), 0, 1e-4, False); line(f'(a) {f} push, meshes in both', np.sqrt(((p - o.p) ** 2).sum(1)).max() / np.sqrt((o.p ** 2).sum(1)).mean(), 0, 1e-4, False)
if 'b' in which:
    n = 12000; x = rng.normal(0, 300, (n, 3)) + rng.normal(0, 2000, (40, 3))[rng.integers(0, 40, n)]; m = rng.choice([1., 8.], n) * .0085; e = np.where(m > .01, 20., 10.); sid = rng.integers(1, 200, n); g = own_pull(x[:2000], e[:2000], sid[:2000], x, m, e, sid, np.zeros(3)); g0 = np.zeros((2000, 3))
    for i in range(2000): q = sid == sid[i]; d = x[q] - x[i]; g0[i] = G * (m[q, None] * d / ((d * d).sum(1) + .5 * (e[q] ** 2 + e[i] ** 2))[:, None] ** 1.5).sum(0)
    line('(b) own pull against a plain sum, largest difference over its size', (np.sqrt(((g - g0) ** 2).sum(1)) / np.sqrt((g0 ** 2).sum(1))).max(), 0, 1e-4, False); w = hardest(x[:300], e[:300], x, m, e, sid, np.zeros(3)); same = 0
    for i in range(300): d = x - x[i]; a = m[:, None] * d / ((d * d).sum(1) + .5 * (e ** 2 + e[i] ** 2))[:, None] ** 1.5; t = np.stack([np.bincount(sid, a[:, k], 200) for k in range(3)], 1); same += (t ** 2).sum(1).argmax() == w[i]
    line('(b) hardest-pulling halo, share the same as by a plain search', same / 300, 1, 0)
Bg = body(2)
if 'd' in which or 'g' in which:
    def pair(f, at, vel, mode='own', reading='N', seed=5, ng=40000):
        """a great halo on the law round the group body (60,000 charges) and one of 1.2e12 Msun with its own ordinary middle; every halo known from before, as when they stood apart"""
        xg, Mg, R = lawhalo(Bg, f, ng); bs = small_body(.09 if f == 'canonical' else .1); ns = 2500; xs, Ms, Rs = lawhalo(bs, f, ns, seed); mp = Mg / ng; ns = int(round(Ms / mp)); xs = lawhalo(bs, f, ns, seed)[0]; x = np.r_[xg, xs + at, [np.array(at, float)]]; v = np.zeros_like(x); v[ng:] = vel; m = np.r_[np.full(ng + ns, mp), bs['Mt']]
        s = still(x, v, m, ng + ns, Bg, f, mode=mode, reading=reading, link=60.); n = s.nc; s.i2 = np.arange(ng, n)
        if mode == 'own':
            a, b = s.new(), s.new(); s.own[:] = a; s.own[s.i2] = b; s.sett[:] = True; s.hM[a], s.hM[b] = Bg['Mt'], bs['Mt']; s.look = 0; s.domesh(); s.a_, s.b_ = a, b
        s.acc_all(); s.Ms = ns * mp; return s
if 'd' in which:
    for f in A0:
        for mode in ('own', 'one'):
            s = pair(f, [250., 0, 0], [-600 * VK, 0, 0], mode); i = s.i2; w = np.sqrt((s.p[i].mean(0) ** 2).sum()) / np.sqrt((s.a[i].mean(0) ** 2).sum()); say(f'      {f} {mode}: small halo of {s.Ms:.2f}e12 in {len(i)} charges')
            if mode == 'own': line(f'(d) {f} mean push on the small halo over the pull on it', w, 0, 1e-3, False)
            else: line(f'(d) {f} sabotage, one push for all', w, 1e-2, 0, over=True)
def gas(kind, rounds=40, N=40000, L=100., sg=300 * VK):
    """a box of charges, all of one weight; kind e: a stream at 1,200 km/s through settled charge; f: two halos, half of each moving"""
    m = np.full(N, 7.3e-4); rho = N / L ** 3 * m[0]; dt = .1 / (rho * RATE * K500); c = np.zeros(8)
    for r in range(rounds):
        g = np.random.default_rng(300 + r); x = (g.random((N, 3)) - .5) * L; s = Halos(x, 0 * x, m, N, 0., small_body(.1), None, cosmo=False, seed=900 + r, link=1.); s.a0 = A0['canonical']; s.usemesh = False; a, b = s.new(), s.new(); s.hM[a] = s.hM[b] = 10.; vl = s.vline()[a]; inn = (np.abs(x) < 30).all(1)
        v = g.standard_normal((N, 3)); v *= .3 * vl / np.sqrt((v ** 2).sum(1)).max(); one = g.random(N) < .5
        if kind == 'e': s.own[:] = np.where(one, a, b); s.sett[:] = s.own == a; v[~one, 0] += 1200 * VK; still_ = one; s.hcore[a] = np.where(one)[0][:32]; s.hcore[b] = np.where(one)[0][32:64]
        else: mv = g.random(N) < .5; s.own[:] = np.where(one, a, b); v[mv] += unit(mv.sum(), g) * 3 * vl; s.hcore[a] = np.where(one & ~mv)[0][:32]; s.hcore[b] = np.where(~one & ~mv)[0][:32]
        s.v[:] = v; keep = []; f0 = s.collide
        def col(I, J): f0(I, J); keep.append((I, J, s.kind.copy()))
        s.collide = col; s.t = dt; s.meet(np.arange(N), True); I, J, k = keep[0]; q = inn[I]; oI, oJ = one[I], one[J]
        if kind == 'e': br = s.calm == 0; c[:3] += (br & one).sum(), (br & ~one & inn).sum(), (~one & inn).sum(); x_ = q & (oI != oJ)
        else: diff = oI != oJ; mm = mv[I] & mv[J]; c[:7] += (k[diff & ~mm] == 1).sum(), (q & diff & mm & (k == 1)).sum(), inn.sum(), (q & ~diff & (k == 1)).sum(), s.ex[3], (q & diff & ~mm).sum(), (q & diff).sum()
    return c
if 'e' in which:
    c = gas('e'); line('(e) settled charges broken by the stream', c[0], 0, 0, False); p = 1 - np.exp(-.05); line('(e) share of the stream that breaks, odds 0.1 with half the charge settled', c[1] / c[2], p, .03)
if 'f' in which:
    c = gas('f'); line('(f) touches between two halos where not both move', c[0], 0, 0, False); line('(f) touches between two halos where both move, per charge', 2 * c[1] / c[2], .1 / 8, .03); line('(f) touches within one halo, per charge', 2 * c[3] / c[2], .1 / 2, .03); line('(f) meetings drawn between two halos, barred ones too, per charge', 2 * c[6] / c[2], .05, .03)
if 'g' in which:
    f = 'canonical'
    for nm, at, vel, vote in (('at 500 kpc from the middle', [1000., 500, 0], [-1200 * VK, 0, 0], True), ('at 150 kpc, where the tide takes most of it', [900., 150, 0], [-900 * VK, 0, 0], False)):
        s = pair(f, at, vel, ng=12000); T = time.time(); i = s.i2; j = np.arange(12000); k = []
        for q in range(100): s.step(s.t + .02); k.append([(s.own[i] == s.b_).mean(), (s.own[j] == s.a_).mean(), s.x[s.nc][0]])
        k = np.array(k); say(f'      passing {nm}, 2 billion years, {time.time() - T:.0f} s: small one now at x {k[-1, 2]:.0f} kpc; lowest share with its own name {k[:, 0].min():.3f} small, {k[:, 1].min():.3f} great; settled at the end {s.sett[i].mean():.3f}, {s.sett[j].mean():.3f}; broken {1 - s.calm.mean():.4f}')
        cc = s.calm[i] > 0; say(f'      of the small one {1 - cc.mean():.3f} broke (stirred faster than its line of rest, 900 km/s through the great one); of what is still calm {(s.own[i][cc] == s.b_).mean():.3f} bears its own name and {(s.own[i][cc] == s.a_).mean():.3f} the great one\'s')
        if vote: line(f'(g) small halo that passes {nm}: share of its calm charge that bears its name at the end', (s.own[i][cc] == s.b_).mean(), .8, 0, over=True)
        line(f'(g) great halo, the small one passing {nm}: share that bears its name', (s.own[j] == s.a_).mean(), .95, 0, over=True)
    for rd in 'NJ':
        for nm, vel in (('at rest', 0.), ('moving at 500 km/s', 500 * VK)):
            s = pair(f, [0., 0, 0], [vel, 0, 0], reading=rd); s.look = 0; s.domesh(); w = (s.own[s.i2] == s.b_).mean(); want = 0. if rd == 'J' and vel == 0 else 1.
            line(f'(g) reading {rd}, small one laid {nm} in the middle: share that keeps its mark', w, want, .05, False)
if 'c' in which:
    for f in A0:
        for n, vote in ((20000, True), (141, False)):
            Bs = small_body(.09 if f == 'canonical' else .1); x, M, R = lawhalo(Bs, f, n); m = np.full(n, M / n); s = still(x, 0 * x, m, n, Bs, f, link=30. if vote else 127., eps=5. if vote else 10., nmin=20); T = time.time(); r0 = (np.sqrt((x ** 2).sum(1)) < 100).sum(); L = []
            for q in range(100): s.step(s.t + .02); L.append((np.sqrt(((s.x[:n] - s.xb) ** 2).sum(1))[s.calm > 0] < 100).sum() / r0)
            L = np.array(L); t = f'(c) {f} calm charge inside 100 kpc, {M:.2f}e12 Msun out to {R:.0f} kpc in {n} charges, mean of 2nd billion years over the start'
            if vote: line(t, L[50:].mean(), 1, .05)
            else: say(f'      as coarse as in the clusters: {t}: {L[50:].mean():.3f}')
            say(f'      {time.time() - T:.0f} s; range {L.min():.3f} to {L.max():.3f}; settled {s.sett.mean():.3f}, broken {1 - s.calm.mean():.4f}, mean push on itself over its size {np.sqrt((s.p[:n].mean(0) ** 2).sum()) / np.sqrt((s.p[:n] ** 2).sum(1)).mean():.1e}')
say('ALL PASS' if not bad else 'MISSED: ' + '; '.join(bad)); say(END)
