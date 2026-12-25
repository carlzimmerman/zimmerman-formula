"""Step 4. The one reading. Opens motions.npz. Written and tried on made-up motions (--try) before."""
from common import *
import sky, fit, skies, json
from scipy.stats import chi2 as CH
TRY = '--try' in sys.argv
NS = 20 if TRY else 100
SEP = np.array([2, 3.5, 6, 10, 17, 30.001])            # bins of separation for the directions, near and far apart

def word(zN, zL):
    """zN, zL: distances on (canonical, alt)"""
    n, l = np.abs(zN), np.abs(zL)
    if (n < 2).all() and (l >= 3).all(): return 'FAVOURS NEWTON'
    if (l < 2).all() and (n >= 3).all(): return 'FAVOURS THE BOOST'
    if (n < 2).all() and (l >= 2).all(): return 'LEANS NEWTON'
    if (l < 2).all() and (n >= 2).all(): return 'LEANS TO THE BOOST'
    if (n >= 3).all() and (l >= 3).all(): return 'NEITHER'
    return 'CANNOT TELL'

def xq(p, m):
    f = K*p['d']/1000; v = np.hypot(m[:, 0], m[:, 1])
    return v*f/p['vc'], 2*((m[:, 0]*p['u0'] + m[:, 1]*p['u1'])/v)**2 - 1

def period(p): return np.fmax(p['Pa'], p['Pb'])

def reading(name, p, H, x, sk, mask=None, wfun=None, quietly=False):
    """beta on both footings against the skies sk[(foot, beta)]"""
    out = {}
    mask = np.ones(len(x), bool) if mask is None else mask
    for fi, foot in enumerate(A0):
        y = fit.pull(p, foot); st = fit.step(y); w = None if wfun is None else wfun(p, y)
        CT = fit.stack(H[fi][:, :, mask], st[mask], None if w is None else w[mask])
        b, c, h, L = skies.fits(CT, st, [x], w, mask)[0]
        r = dict(beta=b, scale=c, h=h, L=L, n=int(mask.sum()), weak=int((mask & (y < 1)).sum()))
        for t in (0, 1):
            F = skies.fits(CT, st, sk[foot, t], w, mask); s = skies.span(F[:, 0]); e = np.hypot(s, .1)
            r['mean%d' % t] = F[:, 0].mean(); r['err%d' % t] = e; r['z%d' % t] = (b - F[:, 0].mean())/e; r['raw%d' % t] = s
            r['F%d' % t] = F; r['above%d' % t] = (F[:, 3] < L).mean()
        r['fore'] = (r['mean0'] - r['mean1'])/r['err1'], (r['mean1'] - r['mean0'])/r['err0']
        out[foot] = r
    zN, zL = [np.array([out[f]['z%d' % t] for f in A0]) for t in (0, 1)]
    out['word'] = word(zN, zL)
    fN = word(np.zeros(2), np.array([out[f]['fore'][0] for f in A0])); fL = word(np.array([out[f]['fore'][1] for f in A0]), np.zeros(2))
    if not quietly:
        for f in A0:
            r = out[f]
            print('%-34s %-9s n %5d weak %4d | beta %+.2f | Newton skies %+.2f +- %.2f, z %+.2f | law skies %+.2f +- %.2f, z %+.2f | h %.3f ln scale %+.3f' % (
                name, f, r['n'], r['weak'], r['beta'], r['mean0'], r['err0'], r['z0'], r['mean1'], r['err1'], r['z1'], r['h'], r['scale']))
        print('%-34s WORD by distances: %s   (a typical Newton sky would give: %s; a typical law sky: %s)' % ('', out['word'], fN, fL), flush=True)
    return out

def likeness(p, y):
    """row 10: strong pairs (above 4 a0) weighted to look like the weak ones (below a0) in distance, brightness, period"""
    X = np.stack([np.log(p['d']), np.minimum(p['g1'], p['g2']), np.maximum(p['g1'], p['g2']), np.log(period(p))], 1)
    X = (X - X.mean(0))/X.std(0); X = np.concatenate([np.ones((len(X), 1)), X, X**2], 1)
    u = (y > 4) | (y < 1); t = (y < 1)[u].astype(float); A = X[u]; b = np.zeros(A.shape[1])
    for _ in range(50):
        q = 1/(1 + np.exp(-A@b)); b += np.linalg.solve((A*(q*(1 - q))[:, None]).T@A + 1e-3*np.eye(len(b)), A.T@(t - q) - 1e-3*b)
    w = np.ones(len(y)); s = y > 4; o = np.minimum(np.exp(X[s]@b), np.quantile(np.exp(X[s]@b), .99)); w[s] = o/o.mean()
    return w

def allskies(tag, p, shape, h, errf=1., vary=True, n=NS, keepq=False):
    r = {}; q = {}
    for foot in A0:
        for t in (0, 1):
            x, c = skies.make('%s%s' % ('try_' if TRY else '', tag), p, shape, foot, t, h[foot], n, 5000 + t, errf, vary)
            r[foot, t] = x; q[foot, t] = c
    return (r, q) if keepq else r

def main():
    P0 = sky.load()
    if TRY:                                             # a planted sky stands in for the real motions
        rng = np.random.default_rng(12); xall, qall = sky.pick(P0, sky.OUR, 'canonical', .5, .12, rng)
    else:
        m = np.load(BIG + '/motions.npz'); assert (m['sid_a'] == P0['sid_a']).all(); xall, qall = xq(P0, m['rel'])
        raw = np.hypot(m['raw'][:, 0], m['raw'][:, 1]); cv = P0['cov']
        er = np.sqrt((cv[:, 0] + cv[:, 3])*m['raw'][:, 0]**2 + (cv[:, 1] + cv[:, 4])*m['raw'][:, 1]**2)/raw
        print('real pairs outside my copy of the finder\'s cut: %d of %d' % ((raw > 1.02*.44428*P0['plxraw']**1.5*P0['th']**-.5 + 2*er)[P0['main']].sum(), P0['main'].sum()))
    M = P0['main']; p = sky.sub(P0, M); x, qq = xall[M], qall[M]
    H = skies.tables('main', p, sky.OUR); h = {}
    for fi, foot in enumerate(A0):
        st = fit.step(fit.pull(p, foot)); h[foot] = float(round(np.clip(skies.fits(fit.stack(H[fi], st), st, [x])[0][2], 0, .5), 3))
    print('share h of the first fit, used in the skies for the errors:', h)
    sk, sq = allskies('main', p, sky.OUR, h, keepq=True)
    R = {'main': reading('MAIN', p, H, x, sk)}
    near = p['d'] < 250
    R['near'] = reading('1 near alone', p, H, x, sk, near); R['far'] = reading('2 far alone', p, H, x, sk, ~near)
    print('\nGATES'); g2 = True
    side = {f: int(abs(R['main'][f]['z1']) < abs(R['main'][f]['z0'])) for f in A0}
    for k in ('main', 'near', 'far'):
        for f in A0:
            a = R[k][f]['above%d' % side[f]]; g2 &= a < .985          # above 99 or more of 100 skies: fail
            print('G2 %-5s %-9s minus ln likelihood %.1f, above %.0f of 100 Newton skies, %.0f of 100 law skies' % (k, f, R[k][f]['L'], 100*R[k][f]['above0'], 100*R[k][f]['above1']))
    lab = np.digitize(p['sep'], SEP) - 1 + 5*(~near); mean = lambda q: np.bincount(lab, q, 10)/np.bincount(lab, minlength=10); g3 = True
    for f in A0:
        A = np.array([mean(q) for q in sq[f, side[f]]]); C = np.cov(A.T)*(1 + 1/NS); D = mean(qq) - A.mean(0)
        c = D@np.linalg.solve(C, D)*max(NS - 12, 1)/(NS - 1); pr = CH.sf(c, 10); g3 &= pr > .01
        print('G3 %-9s misfit %.1f for 10 means, chance %.3f; mean of all: data %+.4f, skies %+.4f' % (f, c, pr, qq.mean(), sq[f, side[f]].mean()))
        if f == 'canonical': print('   data ', np.round(mean(qq), 3), '\n   skies', np.round(A.mean(0), 3), '\n   error', np.round(np.sqrt(np.diag(C)), 3), ' (near 2 to 30 kAU, then far)')
    g4 = True
    for f in A0:
        s = fit.pull(p, f) > 4; e = p['err']; md = np.median(e[s]); a, b = s & (e < md), s & (e >= md)
        dd = lambda x: np.log(np.median(x[..., a], -1)) - np.log(np.median(x[..., b], -1))
        S = dd(sk[f, side[f]]); z = (dd(x) - S.mean())/S.std(); g4 &= abs(z) < 2.5
        print('G4 %-9s %d strong pairs, split at error %.4f: small minus large, data %+.3f, skies %+.3f +- %.3f: %+.2f errors' % (f, s.sum(), md, dd(x), S.mean(), S.std(), z))
    print('G1 PASS (known) | G2', 'PASS' if g2 else 'FAIL', '| G3', 'PASS' if g3 else 'FAIL', '| G4', 'PASS' if g4 else 'FAIL')
    print('\nTHE SECOND WAY'); g5 = True
    for f in A0:
        y = fit.pull(p, f); G, kp = fit.gamma_reg(x, y, f); g = {t: np.array([fit.gamma_reg(v, y, f)[0] for v in sk[f, t]]) for t in (0, 1)}
        gap = g[1].mean() - g[0].mean(); sh = (G - g[0].mean())/gap; t = side[f]
        diff = (g[t] - g[0].mean())/gap - R['main'][f]['F%d' % t][:, 0]; ed = skies.span(diff); d = sh - R['main'][f]['beta']; g5 &= abs(d) <= 2*ed
        print('%-9s registered gamma %.4f (its scale %.3f) | Newton skies %.4f +- %.4f, law skies %.4f +- %.4f | share %.2f +- %.2f | share minus beta %+.2f, error %.2f: %+.1f' % (
            f, G, kp, g[0].mean(), skies.span(g[0]), g[1].mean(), skies.span(g[1]), sh, skies.span(g[t])/gap, d, ed, d/ed))
    def judge(w):
        if not g2: return 'NO FIT'
        if not g4 or not g5: return 'CANNOT TELL'
        return w.replace('FAVOURS NEWTON', 'LEANS NEWTON').replace('FAVOURS THE BOOST', 'LEANS TO THE BOOST') if not g3 else w
    W = judge(R['main']['word']); print('the two ways agree:', g5, '\n\n*** WORD:', W, '***\n\nROWS')
    rows = {'1 near alone': R['near'], '2 far alone': R['far']}
    k2 = (p['ca'] == 2) | (p['cb'] == 2); subs = [('3 periods under 1,500 days', period(p) < 1500), ('4 error below 0.10', p['err'] < .1),
        ('5 both stars to G 17', np.maximum(p['g1'], p['g2']) < 17), ('6 only kind 1', ~k2)]
    for n_, m_ in subs: rows[n_] = reading(n_, p, H, x, sk, m_)
    for n_, tag, shape in (('7 published orbit shapes', 'pub', sky.PUB), ('8 sizes all a^-1.6', 's16', sky.S16)):
        rows[n_] = reading(n_, p, skies.tables(tag, p, shape), x, allskies(tag, p, shape, h))
    rows['9 solved errors 1.4 larger'] = reading('9 solved errors 1.4 larger', p, skies.tables('e14', p, sky.OUR, 1.4), x, allskies('e14', p, sky.OUR, h, 1.4))
    rows['10 strong weighted like weak'] = reading('10 strong weighted like weak', p, H, x, sk, None, likeness)
    rows['11 close pairs added'] = reading('11 close pairs added', P0, skies.tables('close', P0, sky.OUR), xall, allskies('close', P0, sky.OUR, h))
    ch = [n_ for n_, r in rows.items() if judge(r['word']) != W]
    print('\nrows whose word differs from', W, ':', ch if ch else 'none', '->', 'FRAGILE' if ch else 'not fragile')
    print('rows whose word by distances alone differs from the main one (%s):' % R['main']['word'], [n_ for n_, r in rows.items() if r['word'] != R['main']['word']])
    print('\nSHOWN, NO VOTE')
    reading('short orbits only (kind 2 alone)', p, H, x, sk, k2 & (np.fmax(p['Pa'], p['Pb']) < 100))
    both = (p['ca'] > 0) & (p['cb'] > 0); print('pairs with both stars solved:', both.sum(), 'middle x %.3f; skies (Newton, canonical) %.3f' % (np.median(x[both]), np.median(sk['canonical', 0][:, both])))
    reading('further stars only of the unseen kind', p, skies.tables('quiet', p, sky.OUR, 1., True), x, sk)
    O = sky.load(True)
    if TRY: xo = sky.pick(O, sky.OUR, 'canonical', 0, .12, np.random.default_rng(13))[0]
    else:
        mo = np.load(BIG + '/motions_ord.npz'); assert (mo['sid_a'] == O['sid_a']).all(); xo = xq(O, mo['rel'])[0]
    HO = skies.tables('ord', O, sky.OUR, k=600)
    for fi, foot in enumerate(A0):
        st = fit.step(fit.pull(O, foot)); CT = fit.stack(HO[fi], st); b, c, hh, L = skies.fits(CT, st, [xo])[0]
        S = skies.fits(CT, st, skies.make('try_ord' if TRY else 'ord', O, sky.OUR, foot, 0, h[foot], 40, 5000)[0])
        print('the old pairs, read before (%d), %-9s beta %+.2f; Newton skies %+.2f +- %.2f; h %.3f' % (len(xo), foot, b, S[:, 0].mean(), np.hypot(skies.span(S[:, 0]), .1), hh))
    nov = allskies('novary', p, sky.OUR, h, 1., False); rn = reading('shapes not drawn anew', p, H, x, nov, None, None, True)
    old = {'canonical': (.03, .24), 'alt': (.02, .23)}
    for f in A0:
        r = R['main'][f]; t = side[f]; sh2 = max(r['F%d' % t][:, 0].var() - rn[f]['F%d' % t][:, 0].var(), 0); lean = r['mean%d' % t] - t
        b, e2 = r['beta'] - lean, r['err%d' % t]**2; o, oe = old[f]; c = min(sh2, oe**2)
        V = np.array([[e2, c], [c, oe**2]]); wi = np.linalg.solve(V, np.ones(2)); print('old and new together %-9s %.2f +- %.2f (shared error of the shapes %.2f)' % (f, wi@[b, o]/wi.sum(), wi.sum()**-.5, c**.5))
if __name__ == '__main__': main()
