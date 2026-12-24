"""Part A, directions, WRITTEN AFTER THE FIRST LOOK at the real directions: the same likelihood, but the speed law is each
list's OWN seen speeds, so that no law is assumed. To first order the ellipse adds
k^2 (sa^2 - sb^2) / 4 * (f'' - f'/v) / f * cos 2 phi, with f the seen density of motions on the sky.
Lining up with the pair is also taken from the list itself. Tried on worlds with hidden stars, beside the first way."""
import sys
from hidden2 import *
from dirs2 import *
E = np.array([0, .06, .09, .12, .15, .21])


def own(P, x, y, turn=0., usec=True):
    """x, y: motion over circular speed. Returns lnL on K2 for each pair."""
    v, th = np.hypot(x, y), np.arctan2(y, x)
    out = np.zeros((len(v), len(K2)))
    psi = th - P['pa_en']
    b = np.digitize(P['s'], E) - 1
    vq = np.quantile(v, np.linspace(0, 1, 9))
    cc = np.array([2 * np.cos(2 * psi[(v >= p) & (v <= q)]).mean() for p, q in zip(vq[:-1], vq[1:])])
    c = np.interp(v, .5 * (vq[1:] + vq[:-1]), cc) if usec else np.zeros(len(v))
    base = 1 + c[:, None] * np.cos(2 * (TH[None, :] - P['pa_en'][:, None]))
    base /= base.sum(1)[:, None]
    u, h = np.linspace(0, 3.2, 321), .04
    for j in range(len(E) - 1):
        g = b == j
        if g.sum() < 100:
            continue
        lg = fit_speed_law(v[g], deg=6)
        f0, fp, fm = lg(u), lg(u + h), lg(np.abs(u - h))
        d1 = (fp - fm) / 2 / h
        d2 = (fp + fm - 2 * f0) / h / h + d1 ** 2
        C = np.where(u > .1, (d2 - d1 / np.maximum(u, .1)) / 4, 0)
        A = np.interp(v[g], u, C) * (P['sa'][g] ** 2 - P['sb'][g] ** 2)
        co = np.cos(2 * (th[g] - P['ax'][g] - turn))
        cg = np.cos(2 * (TH[None, :] - P['ax'][g][:, None] - turn))
        for n, k2 in enumerate(K2):
            a = np.clip(k2 * A, -1.5, 1.5)
            out[g, n] = a * co - np.log((base[g] * np.exp(a[:, None] * cg)).sum(1))
    return out


rng = np.random.default_rng(77)
PP = {}
for L in ('N', 'cN'):
    P = load(L)
    PP[L] = cut(P, P['strong'])
if sys.argv[1] == 'plant':
    n = int(sys.argv[2])
    resp = Resp()
    nb = newton_speeds()
    v, ps = setup()
    cf = align((ps, v))
    tab = Table(fit_speed_law(v))
    for name, k2, iso in (('k2 1', 1, 0), ('k2 1.17', 1.17, 0), ('k2 1.17 + alike 1.4', 1.17, 1.4), ('k2 1.17 + alike 2.5', 1.17, 2.5), ('k2 2.5', 2.5, 0)):
        r = []
        for i in range(n):
            s = {}
            for L in PP:
                P = PP[L]
                q = world(P, nb['close' if L[0] == 'c' else 'wide'], CENTRAL, rng, resp, 'both', k2=k2, iso=iso, vec=True, c=.12)
                f = P['vc'] / P['kd']
                z = (0 * f, 0 * f)
                s[L] = (own(P, *q).sum(0), curve(P, q[0] * f, q[1] * f, z, tab, cf, usecut=False).sum(0), own(P, *q, turn=np.pi / 4).sum(0), np.median(np.hypot(*q)))
            a, b = s['N'], s['cN']
            r.append([best(t)[0] for t in (a[0], b[0], a[0] + b[0], a[1], b[1], a[1] + b[1], a[2] + b[2])] + [a[3], b[3]])
        r = np.array(r)
        m, sd = r.mean(0), r.std(0, ddof=1)
        t = ['%.2f sd %.2f' % (m[i], sd[i]) for i in range(7)]
        print('hidden stars, %-20s OWN SPEEDS N %s, cN %s, both %s | FIRST WAY N %s, cN %s, both %s | null %s | middles %.3f %.3f' % ((name,) + tuple(t) + (m[7], m[8])), flush=True)
else:
    D = {}
    for L in PP:
        P = PP[L]
        e, nn, _, _ = relmotion(P)
        f = P['kd'] / P['vc']
        P['red'] = np.nanmax(np.stack([P['bp_rp1'], P['bp_rp2']]), 0) > 2.3
        P['rmax'] = np.maximum(P['ruwe1'], P['ruwe2'])
        P['G'] = np.maximum(P['phot_g_mean_mag1'], P['phot_g_mean_mag2'])
        P['x'] = np.cos(2 * (P['ax'] - P['pa_en']))
        D[L] = (P, e * f, nn * f)

    def row(name, g, **k):
        A = []
        for L in D:
            P, x, y = D[L]
            m = g(P)
            A.append(own(cut(P, m), x[m], y[m], **k))
        s = '%-18s' % name
        for nm, a in (('N', A[0]), ('cN', A[1]), ('both', np.concatenate(A))):
            s += ' | %-4s %5d %5.2f +- %.2f' % (nm, len(a), best(a.sum(0))[0], boot(a, 200))
        print(s, flush=True)
    al = lambda P: P['s'] > 0
    row('ALL', al)
    row('NULL', al, turn=np.pi / 4)
    row('no lining up', al, usec=False)
    row('not red', lambda P: ~P['red'])
    row('red', lambda P: P['red'])
    row('RUWE < 1.05', lambda P: P['rmax'] < 1.05)
    row('RUWE > 1.05', lambda P: P['rmax'] >= 1.05)
    row('ratio > .07', lambda P: P['s'] > .07)
    row('ratio < .1', lambda P: P['s'] < .1)
    row('ratio .1 to .13', lambda P: (P['s'] >= .1) & (P['s'] < .13))
    row('ratio > .13', lambda P: P['s'] >= .13)
    row('G < 17.5', lambda P: P['G'] < 17.5)
    row('G > 17.5', lambda P: P['G'] >= 17.5)
    row('slower than 1.4', lambda P: P['vt'] < 1.4)
    row('nearer 350 pc', lambda P: P['d_pc'] < 350)
    row('farther 350 pc', lambda P: P['d_pc'] >= 350)
    row('sky < 5', lambda P: P['theta'] < 5)
    row('sky > 5', lambda P: P['theta'] >= 5)
    row('axis along pair', lambda P: P['x'] > .5)
    row('axis across pair', lambda P: P['x'] < -.5)
    row('in between', lambda P: abs(P['x']) <= .5)
