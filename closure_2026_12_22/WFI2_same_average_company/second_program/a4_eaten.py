"""WFI2 addendum A4, second program, part 3 h5: companions eaten near blue AND red hosts, judged on 27 numbers
(speeds, inner shares of blue, inner shares of red against the simulation itself). Run: nice -n 10 python3 a4_eaten.py"""
from a4_attack import *

EF = [(a, 0.) for a in (0., .15, .3, .45, .6)]


def eatjob(arg):
    """blue classes with a share d of the companions inside 150 kpc of the halo centre gone, every d of EAT and every world"""
    si, f = arg
    t, F0, FE, FV = sim_feats(si, .15, 0., False)
    g = t['inhalo'] & (t['r3'] < 150) & (t['R'] < 300)
    h, ab = t['h'][g], np.abs(t['dv'][g])
    rr, cc = [], []
    for v, (kind, q) in enumerate(VAR):
        if kind == 'halo':
            sc = 1.
        elif kind == 'mass':
            sc = np.sqrt(q)
        else:
            sc = np.sqrt(law_mass(q * 10 ** t['m'][h] + t['mst'][g], t['r3'][g], kind) / t['msim'][g])
        b = np.digitize(ab * sc, EDGES) - 1
        k = b < NB
        rr.append(h[k]); cc.append(v * NB + b[k])
    rr, cc = np.concatenate(rr), np.concatenate(cc)
    FX = sp.csr_matrix((np.ones(len(rr)), (rr, cc)), shape=(len(t['m']), len(VAR) * NB))
    one = np.ones((1, len(t['m'])))
    out = dict(lsb=[], lkb=[], pb=[])
    for m in np.linspace(0, np.sqrt(1 - f[0] ** 2 - f[1] ** 2), 6):
        for dr in range(NDRAW):
            lab = label(t['m'], blue_flags(si, f[0], f[1], m, dr, BASE))
            S, _, V = sums(lab, one, F0, FE, FV, list(range(len(VAR))))
            X = np.stack([np.asarray(FX[np.where(lab == k)[0]].sum(0)).reshape(len(VAR), NB) for k in range(3)], 1)      # world, class, bin
            Eb = np.stack([np.asarray(FE[np.where(lab == k)[0]].sum(0)).ravel() for k in range(3)])
            Eb[:, 0] = 0
            a, b, c = [], [], []
            for d in EAT:
                K = net(S[0, :3] - d * Eb, 'ring')
                a.append(np.log(fit_width(np.maximum(V[0] - d * X, 0))[0]))
                b.append(np.log(np.maximum(K[:, 3] / S[0, :3, 0], .003)))
                c.append(np.log(np.maximum(K[:, :3] / K[:, 3:], .02)).T)
            out['lsb'].append(a); out['lkb'].append(b); out['pb'].append(c)
    return si, f, {k: np.array(v) for k, v in out.items()}


def main():
    fn = os.path.join(CACHE, 'a4_eaten.npy')
    if not os.path.exists(fn):
        Z = {}
        with get_context('spawn').Pool(4) as p:
            for si, f, o in p.imap_unordered(eatjob, [(si, f) for si in range(3) for f in EF]):
                Z[(si, f)] = o
        np.save(fn, np.array([Z], dtype=object), allow_pickle=True)
    Z = np.load(fn, allow_pickle=True)[0]
    P = Tee(os.path.join(HERE, 'a4_eaten.out'))
    J = {}
    sw = sky18(True)
    R_ = worlds()
    P('h5) COMPANIONS EATEN near blue hosts (share db) and near red hosts (share dr), inside 150 kpc of the halo centre; links a 0 to 0.6, b 0')
    P('    27 numbers: 9 speed offsets, 9 inner shares of blue, 9 inner shares of red, against the simulation itself; and the 18 of the addendum')
    res = []
    for i, db in enumerate(EAT):
        Q_ = {}
        for si in range(3):
            for f in EF:
                q, b = R_[(si, f)]
                z = Z[(si, f)]
                q2 = dict(q, lsb=z['lsb'][:, i], lkb=z['lkb'][:, i], pb=z['pb'][:, i], r=q['r'] + (z['lkb'][:, i] - z['lkb'][:, 0])[:, None])
                Q_[(si, f)] = (q2, b)
        for j, dr in enumerate(EAT):
            for ab in (True, False):
                LN = Lines(Q_, sw['r'], d=j, absolute=ab, fams=EF)
                x, C = (sw['x27'], sw['cov27']) if ab else (sw['x'], sw['cov'])
                res.append((ab, db, dr, table(x, sw['r'], C, LN, fams=EF)))
    for ab, n in ((True, 27), (False, 18)):
        P('\n %d numbers' % n)
        for nm, vs in [('halos', [0])] + [('law ' + f, LV[f]) for f in FOOT] + [('halos with less mass in blue ones', MV)]:
            c = np.array([[r[3][:, vs].min() for r in res if r[0] == ab and r[1] == db] for db in EAT])
            i, j = np.unravel_index(c.argmin(), c.shape)
            T = [r[3] for r in res if r[0] == ab and r[1] == EAT[i] and r[2] == EAT[j]][0][:, vs]
            p, q = np.unravel_index(T.argmin(), T.shape)
            P('  %-34s best chi2 %.1f at db %.1f dr %.1f link a %.2f %s; chance %.4f (free numbers not counted)' % (
                nm, c.min(), EAT[i], EAT[j], EF[p][0], '' if nm == 'halos' else str(VAR[list(vs)[q]]), chi2d.sf(c.min(), n)))
            J['%d %s' % (n, nm)] = [float(c.min()), EAT[i], EAT[j], EF[p][0]]
            if nm in ('halos', 'law canonical'):
                P('     chi2, rows db, columns dr ' + ' '.join('%.1f' % d for d in EAT))
                for k, d in enumerate(EAT[:5]):
                    P('       db %.1f  ' % d + ' '.join('%6.1f' % z for z in c[k]))
        g = lambda vs: min(r[3][:, vs].min() for r in res if r[0] == ab)
        P('  lead of the law with everything free on both sides: canonical %+.1f, alt %+.1f' % tuple(g([0]) - g(LV[f]) for f in FOOT))
        eq = lambda vs: min((r[3][:, vs].min(), r[1]) for r in res if r[0] == ab and r[1] == r[2])
        P('  the same share eaten near both colours: halos %.1f (d %.1f), law canonical %.1f (d %.1f), alt %.1f (d %.1f)' % (eq([0]) + eq(LV['canonical']) + eq(LV['alt'])))
    json.dump(J, open(os.path.join(HERE, 'a4_eaten.json'), 'w'), indent=1, default=str)
    P('WFI2; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')


if __name__ == '__main__':
    main()
