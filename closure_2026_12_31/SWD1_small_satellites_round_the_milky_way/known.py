# SWD1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""SWD1: the known answers that need no long run.   python3 -B known.py [copy rest slope way orbit meet rate] ; prints, and adds the same lines to known.txt beside the data.
   copy: LBL3's stamped program and this copy on LBL3's galaxy of 3e10 in the cluster, f = 1, the copy set to LBL3's steps, bits and softening."""
import os, sys, io, time, json, subprocess, contextlib, numpy as np
import bodies as B
D = B.DATA; T_ = os.path.join(D, 'test'); L3 = os.path.join(B.HERE, '..', 'LBL3_three_dimensions_without_a_middle'); D3 = os.path.join(D, '..', 'lbl3'); ENV = dict(os.environ, OMP_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
BIN = os.environ.get('SWD1_BIN', 'swd1'); LOG = open(os.path.join(D, 'known.txt'), 'a')
def say(*a): s = ' '.join(str(z) for z in a); print(s, flush=True); LOG.write(s + '\n'); LOG.flush()
def go(*a, prog=None): r = subprocess.run(['nice', '-n', '10', prog or os.path.join(D, BIN), *a], capture_output=True, text=True, env=ENV); assert r.returncode == 0, (a, r.returncode, r.stdout[-500:], r.stderr[-300:]); return r.stdout
def last(t, k): return [l for l in t.splitlines() if k in l][-1]
def old_start(gal='3e10'):
    """LBL3's start, with this copy's header (two more numbers)"""
    o = os.path.join(T_, 'lbl3_%s.bin' % gal); a = open(os.path.join(D3, 'ic_%s_10000_1.bin' % gal), 'rb').read(); Re = np.frombuffer(a[8:16])[0]; m = np.frombuffer(a[16:]).reshape(-1, 7); ns = np.frombuffer(a[:8], np.int32)[0]
    ed = np.sqrt((m[ns:, :3] ** 2).sum(1)).max()
    with open(o, 'wb') as f: f.write(a[:8]); f.write(np.array([Re, ed, 1.]).tobytes()); f.write(a[16:])
    return o
def sat(n, w=5, big=4.0, d=1, s='st_'): t = B.label(n, big, 10000, d, w); return ['ic=' + os.path.join(D, s + t + '.bin'), 'cl=' + os.path.join(D, 'host_%s_R%g.tab' % (n, big)), 'em=%g' % (125 / w)]
OLD = ['sb=0', 'em=2.5', 'pe=2', 'rb=2', 'spr=4', 'rpo=25']
def copy():
    o = old_start(); c3 = 'cl=' + os.path.join(D3, 'cluster.tab'); c = 'cl=' + os.path.join(D, 'cluster.tab'); i3 = 'ic=' + os.path.join(D3, 'ic_3e10_10000_1.bin'); p3 = os.path.join(D, 'swd1_is_lbl3_frozen')
    for nm, a3, a in (('alone', [], []), ('in the cluster', ['orb=o1000_150'], ['ro=1000', 'ri=150'])):
        go(i3, c3, *a3, 'seed=1', 'way=1', 'test=dump', 'dump=' + os.path.join(T_, 'k3.dump'), prog=p3); go('ic=' + o, c, *a, *OLD, 'seed=1', 'way=1', 'test=dump', 'dump=' + os.path.join(T_, 'k.dump'))
        x, y = [np.fromfile(os.path.join(T_, k))[8:].reshape(-1, 32) for k in ('k3.dump', 'k.dump')]; w = []
        for lab, s in (('place', slice(0, 3)), ('speed', slice(3, 6)), ('push', slice(7, 10)), ('pull', slice(10, 13)), ('climb, field, depths', slice(13, 21)), ('frame', slice(21, 24)), ('pull of stars', slice(24, 25)), ('round speeds', slice(25, 27))):
            w.append('%s %.1e' % (lab, np.sqrt(((x[:, s] - y[:, s]) ** 2).sum() / max((x[:, s] ** 2).sum(), 1e-30))))
        say('COPY %s, start: the copy against LBL3\'s program, all cold bits: ' % nm + ', '.join(w) + '; labels not the same: %d' % int((np.abs(x[:, 6] - y[:, 6]) > 0).sum() + (np.abs(x[:, 28:31] - y[:, 28:31]) > 1e-6).sum()))
        f3, f = os.path.join(T_, 'k3.json'), os.path.join(T_, 'k.json'); go(i3, c3, *a3, 'seed=1', 'way=1', 'tend=0.2', 'out=' + f3, prog=p3); go('ic=' + o, c, *a, *OLD, 'seed=1', 'way=1', 'tend=0.2', 'out=' + f); j3, j = [json.loads(open(z).read().replace(' nan', ' NaN')) for z in (f3, f)]
        for p, q in zip(j3['out'], j['out']): say('   after %.1f billion years: inside 4/3 Re %.5e and %.5e Msun (%+.4f dex), energy %.6e and %.6e, shares %s and %s' % (p['t'], p['all'][0], q['all'][0], np.log10(q['all'][0] / p['all'][0]), sum(p['E']), sum(q['E']), p['share'], q['share']))
        say('   motion, height, warmth of all meetings: %s and %s' % (j3.get('books'), j.get('books')))
        say('   counts: ' + '; '.join('%s %d / %d' % (k, v, j['counts'].get(k, -1)) for k, v in j3['counts'].items() if v or j['counts'].get(k)))
def rest():
    sys.path.insert(0, L3); save = sys.modules.pop('bodies'); h3 = B.quiet(os.path.join(L3, 'halo_at_rest.py'), 'h3') if 0 else None; import importlib; sys.modules.pop('bodies', None); h3 = importlib.import_module('halo_at_rest'); sys.modules['bodies'] = save; sys.path.pop(0)
    o = old_start(); c = 'cl=' + os.path.join(D, 'cluster.tab'); f = os.path.join(T_, 'k.dump'); go('ic=' + o, c, *OLD, 'test=dump', 'dump=' + f); b = io.StringIO()
    with contextlib.redirect_stdout(b): h3.main(f, '3e10')
    say('REST LBL3\'s 3e10 galaxy, this copy, LBL3\'s own check: ' + b.getvalue().strip().splitlines()[-1])
    for n, w in [(n, w) for n in ('ursa_minor_1', 'tucana_2', 'bootes_1', 'fornax_1', 'draco_1', 'segue_1') for w in (5, 10)]:
        if os.path.exists(sat(n, w)[0][3:]): settled(n, w)
def moments():
    """the same over all moments of the lone runs that were kept (every half billion years): one moment of a grainy halo is noisy"""
    import glob
    for n, w in [(n, w) for n in (os.environ.get('SWD1_SAT') or 'ursa_minor_1 tucana_2 bootes_1 fornax_1 draco_1 segue_1').split() for w in (5, 10)]:
        fs = sorted(glob.glob(os.path.join(D, 'runs', 'calm_way1_%s_R4_w%d_d1_alone.json.snap*' % (n, w)))); res = []
        if len(fs) < 5: continue
        a = open(sat(n, w)[0][3:], 'rb').read(); t = os.path.join(T_, 'moment.bin')
        for f in fs:
            z = np.frombuffer(open(f, 'rb').read()[64:], np.float32).reshape(-1, 7); m = np.frombuffer(a[32:]).reshape(-1, 7).copy(); m[:, :6] = z[:, :6]
            with open(t, 'wb') as q: q.write(a[:32]); q.write(m.tobytes())
            res.append(settled(n, w, quiet=True, ic=t, K=2))
        r = np.array([[(o[3], o[4], g, o[6]) for o, g in zip(*x)] for x in res]); m = r.mean(0); e = r.std(0) / np.sqrt(len(r)); pm = lambda k: ', '.join('%+.3f' % z for z in m[:, k])
        say('REST %s, edge %g Rh, mean of %d moments of the lone run; shells %s Rh' % (n, w, len(r), ', '.join('%.1f to %.1f' % o[:2] for o in res[0][0])))
        say('   push and wall over a0(D + g), its own D: %s (error of the mean %s); worst %.3f; with what the bits\' own motion carries: %s; own D over the law\'s: %s' % (pm(0), ', '.join('%.3f' % z for z in e[:, 0]), np.abs(m[:, 0]).max(), pm(2), pm(3)))
def finer():
    """the same bits, cubes half as large (about eight times the points): is the push on them right?"""
    f = os.path.join(T_, 'k.dump')
    for n, w in (('ursa_minor_1', 5), ('tucana_2', 5)):
        if not os.path.exists(sat(n, w)[0][3:]): continue
        p = []
        for hr, K in ((1, 8), (2, 3)):
            t = 0
            for s in range(K): go(*sat(n, w), 'hr=%d' % hr, 'seed=%d' % (s + 1), 'test=dump', 'dump=' + f); b = np.fromfile(f)[8:].reshape(-1, 32); t = t + b / K
            p.append(t)
        x = p[0][:, :3]; x = x - x.mean(0); r = np.sqrt((x ** 2).sum(1)); nn = x / r[:, None]; a, b = [(q[:, 7:10] * nn).sum(1) for q in p]; e = np.array([.5, 1, 1.4, 2, 2.8, 3.6, 4.5, 5.01]) * w / 5 * 4
        say('FINER %s, edge %g Rh: push and wall with cubes half as large over the usual ones, shells from 0.5, 1, 1.4, 2, 2.8, 3.6, 4.5 Rh to the edge: ' % (n, w) + ', '.join('%+.4f' % (b[(r >= l) & (r < h)].mean() / a[(r >= l) & (r < h)].mean() - 1) for l, h in zip(e[:-1], e[1:])) + '; single bits (root mean square of the difference over the mean push) %.3f' % (np.sqrt(((p[0][:, 7:10] - p[1][:, 7:10]) ** 2).sum(1).mean()) / a.mean()))
def settled(n, w, quiet=False, ic=None, K=8):
    """a halo that has settled: mean of push and wall over each shell against a0(D + g), D its own (cold mass inside r), g the stars'; and its own D against the law's"""
    f = os.path.join(T_, 'k.dump'); tot = None; A = sat(n, w); ic = ic or A[0][3:]; A[0] = 'ic=' + ic
    for s in range(K):   # eight layings of the cubes
        go(*A, 'seed=%d' % (s + 1), 'test=dump', 'dump=' + f); b = np.fromfile(f)[8:].reshape(-1, 32); tot = b.copy() if tot is None else tot + b
    q = tot / K; a = open(ic, 'rb').read(); ns, nc = np.frombuffer(a[:8], np.int32); Rh, ed, ff = np.frombuffer(a[8:32]); m = np.frombuffer(a[32:]).reshape(-1, 7); st = m[:ns]
    c0 = st[:, :3].mean(0); 
    for _ in range(20): i = ((st[:, :3] - c0) ** 2).sum(1) < 100; c0 = st[i, :3].mean(0)
    x = q[:, :3] - c0; r = np.sqrt((x ** 2).sum(1)); nn = x / r[:, None]; push = (q[:, 7:10] * nn).sum(1); rs = np.sort(r); ro = np.sort(np.sqrt(((st[:, :3] - c0) ** 2).sum(1))); mb = m[ns, 6]; ms = st[0, 6]
    Dc = B.G * mb * np.searchsorted(rs, r, side='left') / (r * r * B.a0); g = B.G * ms * np.searchsorted(ro, r) / (r * r * B.a0); gl = B.G * ms * ns * (61 / 60) ** 2 * (r / (r + Rh / 1.8153)) ** 2 / (r * r * B.a0); want = B.a0 * (Dc + g); law = B.Dlaw(gl)
    pull = -((q[:, 10:13]) * nn).sum(1); e = np.array([1, 1.4, 2, 2.8, 3.6, 4.5, 6.3, 9]) * Rh; e = e[e <= .9 * ed * 1.001]; out = []
    # what the bits' own motion carries: -(1/rho) d(rho sigma^2)/dr - 2 (sigma_r^2 - sigma_t^2)/r, from shells
    w3 = m[ns:, 3:6] - st[i, 3:6].mean(0); wr = (w3 * nn).sum(1); wt2 = ((w3 ** 2).sum(1) - wr ** 2) / 2; ee = np.array([.6, .8, 1, 1.2, 1.5, 2, 2.5, 3.1, 3.8, 4.5]) * w / 5 * Rh; sh = [(r >= p) & (r < q_) for p, q_ in zip(ee[:-1], ee[1:])]
    rc = np.array([r[k].mean() for k in sh]); ps = np.array([k.sum() / (q_ ** 3 - p ** 3) * (wr[k] ** 2).mean() for k, p, q_ in zip(sh, ee[:-1], ee[1:])]); c2 = np.polyfit(np.log(rc), np.log(ps), 2); sr2 = lambda z: np.interp(z, rc, [(wr[k] ** 2).mean() for k in sh]); st2 = lambda z: np.interp(z, rc, [wt2[k].mean() for k in sh])
    own = -sr2(r) / r * (2 * c2[0] * np.log(r) + c2[1]) - 2 * (sr2(r) - st2(r)) / r; full = []
    for lo, hi in zip(e[:-1], e[1:]):
        s = (r >= lo) & (r < hi); full.append((push[s].mean() + own[s].mean()) / want[s].mean() - 1); out.append((lo / Rh, hi / Rh, int(s.sum()), push[s].mean() / want[s].mean() - 1, push[s].mean() / pull[s].mean() - 1, push[s].mean() / (B.a0 * (law[s] + gl[s]).mean()) - 1, Dc[s].mean() / law[s].mean() - 1))
    if quiet: return out, full
    f2 = lambda k: ', '.join('%+.3f' % o[k] for o in out)
    say('REST %s, edge %g Rh, settled; shells %s Rh' % (n, w, ', '.join('%.1f to %.1f' % o[:2] for o in out)))
    say('   push and wall over a0(D + g), its own D: %s; worst %.3f' % (f2(3), max(abs(o[3]) for o in out)))
    say('   with what the bits\' own motion carries: %s' % ', '.join('%+.3f' % z for z in full))
    say('   push and wall over the pull at the same bits: %s; over the smooth law: %s; own D over the law\'s: %s' % (f2(4), f2(5), f2(6)))
    return out
def slope():
    o = old_start(); c = 'cl=' + os.path.join(D, 'cluster.tab'); say('SLOPE LBL3\'s galaxy in the cluster: ' + last(go('ic=' + o, c, *OLD, 'ro=1000', 'ri=150', 'test=slope'), 'SLOPE'))
    u = B.info('ursa_minor_1'); say('SLOPE ursa_minor_1 alone: ' + last(go(*sat('ursa_minor_1'), 'test=slope'), 'SLOPE')); say('SLOPE ursa_minor_1, some bits settled in the host: ' + last(go(*sat('ursa_minor_1'), 'ro=%g' % u['far'], 'ri=%g' % u['near'], 'test=slope'), 'SLOPE'))
def way():
    for n, w in (('ursa_minor_1', 5), ('bootes_1', 5), ('ursa_minor_1', 10)):
        if os.path.exists(sat(n, w)[0][3:]):
            for f in (1, .2, .03, .005): say('%s, edge %g Rh: ' % (n, w) + last(go(*sat(n, w), 'tend=%g' % f, 'test=way'), 'WAY'))
def orbit():
    for n in ('ursa_minor_1', 'tucana_2', 'bootes_1', 'fornax_1', 'draco_1', 'segue_1'):
        o = B.info(n)
        for k in ((1, 4) if n == 'ursa_minor_1' else (1,)):
            i = sat(n, s='ic_'); import runs       # the halo before it settles: its bits are at rest, and the first of them gives the point its speed
            if not os.path.exists(i[0][3:]): B.write(n, 4.0, 10000, 1, 5)
            say('%s: ' % n + last(go(*i, 'ro=%g' % o['far'], 'ri=%g' % (o['near'] / k), 'spr=%d' % runs.spr(n, 4.0), 'test=orbit'), 'ORBIT'))
def meet():
    """LBL3's second writing of the rules, fed through this copy; then the same meetings of an enlarged body: speeds times sqrt(f), heights times f"""
    s = open(os.path.join(L3, 'checks_meetings.py')).read(); s = s.replace("DATA = os.path.join('..', '..', '_external_data', 'lbl3')", 'DATA = %r' % T_); o = old_start(); tb = os.path.join(D, 'cluster.tab')
    s = s.replace("os.path.join(DATA, 'lbl3')", repr(os.path.join(D, BIN))).replace("os.path.join(DATA, 'cluster.tab')", repr(tb)).replace("os.path.join(DATA, 'ic_3e10_10000_1.bin')", repr(o)); assert 'lbl3/' not in s.split('import')[1]
    sys.path.insert(0, L3); save = sys.modules.pop('bodies'); b = io.StringIO(); cwd = os.getcwd(); ns = {'__name__': '__main__', '__file__': os.path.join(L3, 'checks_meetings.py')}
    try:
        os.chdir(L3)
        with contextlib.redirect_stdout(b): exec(compile(s, 'checks_meetings', 'exec'), ns)
    finally: os.chdir(cwd); sys.path.pop(0); sys.modules['bodies'] = save
    for l in b.getvalue().splitlines():
        if l.startswith(('MEET', 'DRAWN')): say(l)
    n = 40000; f = B.info('ursa_minor_1'); ff = 4.0 / f['Rh']; rf = np.sqrt(ff); q = ns['cases'](n, 0, o); q[n // 2:, 0] = 1; q[n // 2:, 60] = 1; q[n // 2:, 1:4] = 0; r1 = ns['run'](q, 0, 1, .8, .5, o); p = q.copy()
    for a in (4, 28): p[:, a + 1:a + 4] *= rf; p[:, a + 12:a + 15] *= rf; p[:, a + 16:a + 18] *= rf; p[:, [a + 4, a + 6, a + 7, a + 8, a + 10, a + 11]] *= ff
    i = sat('ursa_minor_1')[0][3:]; g = os.path.join(T_, 'meet'); np.concatenate([[n, 2, .8, .5], p.ravel()]).tofile(g + '.in'); go('ic=' + i, sat('ursa_minor_1')[1], 'test=meet', 'out=' + g); r2 = np.fromfile(g + '.out').reshape(-1, 16)
    half = np.arange(n) < n // 2; lab = (r1[:, 0] != r2[:, 0]) | (half & (r1[:, 4] != r2[:, 4])); dv = np.abs(r2[:, 1:4] / rf - r1[:, 1:4]).max(1); dw = np.where(half, np.abs(r2[:, 5:8] / rf - r1[:, 5:8]).max(1), 0)
    mov = ~half & (r1[:, 12] != r2[:, 12]); say('MEET enlarged %.2f times: %d meetings, %d end in another state or speed (limit 1e-3 km/s); host\'s partner said to move in %d of them at f = 1, in %d enlarged' % (ff, n, int((lab | (dv > 1e-3) | (dw > 1e-3)).sum()), int(r1[~half, 12].sum()), int(r2[~half, 12].sum())))
    # partners out of the host: always settled and at rest
    z = p[:1].copy(); z[:, 0] = 2; z = np.repeat(z, 20000, 0); z[:, 4 + 18] = B.info('ursa_minor_1')['near'] * ff; np.concatenate([[len(z), 2, .8, .5], z.ravel()]).tofile(g + '.in'); go('ic=' + i, sat('ursa_minor_1')[1], 'test=meet', 'out=' + g); r = np.fromfile(g + '.out').reshape(-1, 16)
    say('MEET partners drawn in the host: settled ones %.4f of all, largest speed %.1e km/s, moving %.4f' % ((r[:, 11] == 1).mean(), np.abs(r[:, 13:16]).max(), (r[:, 12] > 0).mean()))
def rate():
    h = B.host(); o = B.info('ursa_minor_1')
    for R in (o['near'], o['far']):
        rho = np.interp(R, h['r'], h['rho']); say('host at %g kpc: %.4e Msun/kpc^3 by hand; ' % (R, rho) + last(go(*sat('ursa_minor_1'), 'ro=%.10g' % (rho / (4.0 / o['Rh'])), 'ri=%g' % R, 'test=rate'), 'RATE'))
if __name__ == '__main__':
    say(time.strftime('%Y-%m-%d %H:%M:%S'), BIN)
    for k in sys.argv[1:] or ['copy', 'rest', 'slope', 'way', 'orbit', 'meet', 'rate']: globals()[k]()
