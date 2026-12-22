"""WFI2 addendum A4, second program, parts 2 and 3: blue galaxies on the law, like for like, and the attack on the lead of the law.
Run: nice -n 10 python3 a4_attack.py 1|2|3   (each writes a4_attack<k>.out); WFI2_SCAT=0.15 with its own cache folder for the noisier star masses."""
from a4_lib import *
if os.environ.get('WFI2_SCAT'):
    import second_attack          # puts the extra scatter into the star-mass map

LV = {f: [VAR.index((f, n)) for n in NLAW] for f in FOOT}
MV = [VAR.index(('mass', q)) for q in FMASS if q < 1] + [0, VAR.index(('mass', 1.1))]
MQ = np.array([q for q in FMASS if q < 1] + [1., 1.1])
A0F, A3F = (0., 0.), (.3, 0.)


def judge_all(x, r, C, LN, k=None, fams=None):
    """best halo world, best law world for each footing (a 0 and a .3 only, as asked), leads"""
    fams = FAM if fams is None else fams
    T = table(x, r, C, LN, k, fams)
    ih = T[:, 0].argmin()
    o = dict(halo=float(T[ih, 0]), hfam=fams[ih], h0=float(T[fams.index(A0F), 0]), T=T)
    for f in FOOT:
        L = T[[fams.index(A0F), fams.index(A3F)]][:, LV[f]]
        i, j = np.unravel_index(L.argmin(), L.shape)
        La = T[:, LV[f]]
        p, q = np.unravel_index(La.argmin(), La.shape)
        o[f] = dict(chi=float(L[i, j]), N=NLAW[j], fam=(A0F, A3F)[i], lead=float(T[ih, 0] - L[i, j]), any=float(La[p, q]), anyfam=fams[p], anyN=NLAW[q])
    return o


def show(P, nm, o, n, J=None):
    P('  %-44s halo %6.1f (a %.2f b %.1f; p %.1e) | %s' % (nm, o['halo'], *o['hfam'], chi2d.sf(o['halo'], n), ' | '.join(
        '%s law %5.1f (N %.1f a %.1f; p %.3f) lead %+5.1f' % (f[:3], o[f]['chi'], o[f]['N'], o[f]['fam'][0], chi2d.sf(o[f]['chi'], n), o[f]['lead']) for f in FOOT)) + ('' if n == 18 else '   [%d numbers]' % n))
    if J is not None:
        J[nm] = {k: (v if not isinstance(v, np.ndarray) else None) for k, v in o.items() if k != 'T'}


def mass_need(x, r, C, LN, f, k=None):
    """factor on the mass inside blue halos at which the halo world of family f does best; with error (chi2 + 1) and the chance there;
    and the largest factor with a chance of 5 and of 1 per cent"""
    lines = np.array([LN.line(f, r, v) for v in MV])
    Cm = C + LN.noise(f, MV[2])
    g = np.linspace(np.log(.3), np.log(1.1), 300)
    kk = np.arange(18) if k is None else np.asarray(k)
    Ci = np.linalg.inv(Cm[np.ix_(kk, kk)])
    L = np.stack([np.interp(g, np.log(MQ), lines[:, i]) for i in range(18)], 1)[:, kk]
    d = x[kk] - L
    c = np.einsum('ij,jk,ik->i', d, Ci, d)
    p = chi2d.sf(c, len(kk) - 1)
    i = c.argmin()
    ok = np.where(c < c[i] + 1)[0]
    top = [np.exp(g[np.where(p > q)[0][-1]]) if (p > q).any() else np.nan for q in (.05, .01)]
    return np.exp(g[i]), np.exp(g[ok[0]]), np.exp(g[ok[-1]]), c[i], p[i], top


def part1():
    P = Tee(os.path.join(HERE, 'a4_attack1.out'))
    J = {}
    sw, su = sky18(True), sky18(False)
    R_ = worlds()
    LN = Lines(R_, sw['r'])
    P('PART 2. LIKE FOR LIKE: 18 numbers, same errors; companions of blue hosts on the law, red hosts keep the simulated halo, places as simulated')
    T = table(sw['x'], sw['r'], sw['cov'], LN)
    P('  best halo world: a %.2f b %.1f chi2 %.1f' % (*FAM[T[:, 0].argmin()], T[:, 0].min()))
    for f in FOOT:
        for fam in (A0F, A3F):
            c = T[FAM.index(fam), LV[f]]
            P('  law %-9s link a %.1f  ' % (f, fam[0]) + '  '.join('N %.2f: %.1f' % z for z in zip(NLAW, c)) + '   best chance %.4f' % chi2d.sf(c.min(), 18))
    for f in FOOT:
        c = [chi(sw['x'], LN.line(A0F, sw['r'], v), sw['cov'] + LN.noise(A0F, v), range(9)) for v in LV[f]]
        P('  speeds alone (9), a 0, %-9s ' % f + '  '.join('N %.2f: %.1f' % z for z in zip(NLAW, c)) + '    halo a 0: %.1f' % chi(sw['x'], LN.line(A0F, sw['r']), sw['cov'] + LN.noise(A0F), range(9)))
    P('  places alone (9), a 0: %.1f for both, a 0.3: %.1f' % tuple(chi(sw['x'], LN.line(q, sw['r']), sw['cov'] + LN.noise(q), range(9, 18)) for q in (A0F, A3F)))

    P('\nPART 3. THE ATTACK. lead = chi2(best halo world of 15) - chi2(best law world, a 0 or 0.3, seven N)')
    show(P, 'main', judge_all(sw['x'], sw['r'], sw['cov'], LN), 18, J)
    show(P, 'unweighted', judge_all(su['x'], su['r'], su['cov'], Lines(R_, su['r'])), 18, J)

    def var(nm, sk={}, si_={}, ln={}):
        s = sky18(True, **sk) if sk else sw
        W_ = worlds(**si_) if si_ else R_
        l = Lines(W_, s['r'], **ln)
        o = judge_all(s['x'], s['r'], s['cov'], l)
        show(P, nm, o, 18, J)
        if 'own' in l.fams:
            ow = table(s['x'], s['r'], s['cov'], l, fams=['own'])[0]
            P('  %-44s    own colours: halo %.1f, law can %.1f alt %.1f' % ('', ow[0], ow[LV['canonical']].min(), ow[LV['alt']].min()))
        return s, l
    P(' a) satellites')
    var('hosts that are centrals only', si_=dict(cen=True))
    var('satellites follow the link too', si_=dict(sat='link'))
    var('satellites random colour', si_=dict(sat='random'))
    P(' b) the link')
    var('peak mass in place of mass now', si_=dict(mass='mp'))
    P(' c) star masses (extra scatter: see a4_attack_scatter.out)')
    var('blue star masses +0.1', sk=dict(blue_shift=.1))
    var('blue star masses -0.1', sk=dict(blue_shift=-.1))
    P(' d) only companions 0.3 dex above the cut')
    var('companions 0.3 above the cut', sk=dict(ccut=.3), si_=dict(ccut=.3, boots=False))
    P(' e) the floor')
    var('floor from pairs at 1000-1500 km/s', sk=dict(floor='vel'), si_=dict(floor='vel', boots=False))
    var('fit: floor shaped as the ring', sk=dict(tmpl=True), si_=dict(tmpl=True, boots=False))
    var('places inside 100 kpc', sk=dict(rin=0), ln=dict(rin=0))
    var('places inside 200 kpc', sk=dict(rin=2), ln=dict(rin=2))
    var('purer colours', sk=dict(pure=True))
    var('margin 0', sk=dict(margin=0.), si_=dict(margin=0.))
    P(' f) parts')
    for q in range(3):
        k = [i for i in range(18) if (i % 9) // 3 == q]
        show(P, SAMPLES[q][0] + ' alone', judge_all(sw['x'], sw['r'], sw['cov'], LN, k), 6, J)
    for q in range(9):
        k = [i for i in range(18) if i % 9 != q]
        show(P, 'without %s %.1f-%.1f' % (SAMPLES[q // 3][0], *BLUE_BINS[q % 3]), judge_all(sw['x'], sw['r'], sw['cov'], LN, k), 16, J)
    show(P, 'speeds alone', judge_all(sw['x'], sw['r'], sw['cov'], LN, list(range(9))), 9, J)
    var('patches of sky redrawn', sk=dict(patch=True))
    json.dump(J, open(os.path.join(HERE, 'a4_attack1.json'), 'w'), indent=1, default=str)
    P('WFI2; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')


def part2():
    P = Tee(os.path.join(HERE, 'a4_attack2.out'))
    J = {}
    sw = sky18(True)
    R_ = worlds()
    LN = Lines(R_, sw['r'])
    x, r, C = sw['x'], sw['r'], sw['cov']
    P('g) LESS MASS IN BLUE HALOS: factor on the mass that moves the companions of blue hosts (all radii inside the halo), at equal company; 18 numbers')
    for f in FAM[::3]:
        m = mass_need(x, r, C, LN, f)
        P('  link a %.2f  factor %.2f (%.2f to %.2f)  chi2 %.1f for 17, chance %.4f; largest factor with a chance of 5 / 1 per cent: %.2f / %.2f' % (f[0], *m[:5], *m[5]))
    m = mass_need(x, r, C, LN, A3F, range(9))
    P('  speeds alone: a 0 %.2f (%.2f to %.2f) chi2 %.1f for 8; a 0.3 %.2f (%.2f to %.2f) chi2 %.1f' % (mass_need(x, r, C, LN, A0F, range(9))[:4] + m[:4]))
    P('  by sample, a 0, 6 numbers: ' + '  '.join('%s %.2f (%.2f to %.2f)' % ((SAMPLES[q][0],) + mass_need(x, r, C, LN, A0F, [i for i in range(18) if (i % 9) // 3 == q])[:3]) for q in range(3)))
    P('  by star mass, a 0, 6 numbers: ' + '  '.join('%.1f-%.1f %.2f (%.2f to %.2f)' % (BLUE_BINS[q] + mass_need(x, r, C, LN, A0F, [i for i in range(18) if i % 3 == q])[:3]) for q in range(3)))

    P('\nh1) WHICH SIDE MAKES THE LEAD? ln speed on the sky against the SIMULATED red curve at the same company; and inner shares, sky against simulation (a 0)')
    bl, rd, wb, wr = [], [], [], []
    for si in range(3):
        q, s = R_[(si, A0F)][0], sw['q'][si]
        co = q['co'][8:16, 0].mean(0)            # simulated red curve, middle of the link
        ev = lambda lk: co[0] + co[1] * lk + co[2] * lk * lk
        K = s['Kr'][:, 0]
        use = K[0] > .02
        d = s['sr'][:, 0][:, use] - ev(np.log(np.maximum(K[:, use], .01)))
        w = 1 / np.nanvar(d[1:], axis=0)
        z = (d * w).sum(1) / w.sum()
        P('  %-4s red classes %+.3f +- %.3f' % (SAMPLES[si][0], z[0], np.nanstd(z[1:])) + '   blue classes ' + ' '.join('%+.3f +- %.3f' % (a, b) for a, b in zip((s['lsb'][:, 0] - ev(s['lkb']))[0], (s['lsb'][:, 0] - ev(s['lkb']))[1:].std(0))) +
          '   (simulated blue at the sky\'s ratio: ' + fmt(LN.line(A0F, r)[3 * si:3 * si + 3]) + ')')
        rd.append((z[0], np.nanvar(z[1:])))
    LA = Lines(R_, r, absolute=True)
    a = LA.line(A0F, r)
    e = np.sqrt(np.diag(sw['cov27']))
    P('  inner share inside 150 kpc, ln(sky/simulated): blue ' + fmt(sw['x27'][9:18] - a[9:18], 2) + ' +- ' + fmt(e[9:18], 2))
    P('                                                 red  ' + fmt(sw['x27'][18:] - a[18:], 2) + ' +- ' + fmt(e[18:], 2))

    P('\nh2) RED HOSTS HAVE EATEN COMPANIONS near them (share d of those inside 150 kpc of the halo centre gone), blue hosts have not. 18 numbers')
    for i, d in enumerate(EAT):
        o = judge_all(x, r, C, Lines(R_, r, d=i))
        show(P, 'eaten %.1f' % d, o, 18, J)
    P('   the same with the shares of blue and red compared one by one (27 numbers: red must then show the loss itself)')
    for i, d in enumerate(EAT):
        o = judge_all(sw['x27'], r, sw['cov27'], Lines(R_, r, d=i, absolute=True))
        show(P, 'eaten %.1f' % d, o, 27, J)

    P('\nh3) BLUE HOSTS HOLD MORE COMPANIONS THAN RED ONES IN A HALO OF THE SAME MASS, at all distances alike (extra share e). 18 numbers')
    for e_ in (0., .15, .3, .5, .75, 1.):
        show(P, 'extra %.2f' % e_, judge_all(x, r, C, Lines(R_, r, extra=e_)), 18, J)
    P('   both at once')
    best = None
    for i, d in enumerate(EAT):
        for e_ in (0., .1, .2, .3, .4, .5, .75):
            l = Lines(R_, r, d=i, extra=e_)
            T = table(x, r, C, l, vs=[0])[:, 0]
            J.setdefault('eat_extra', []).append([d, e_, float(T.min()), FAM[T.argmin()]])
    P('     eaten d (rows) against extra e (0 .1 .2 .3 .4 .5 .75): chi2 of the best halo world')
    for i, d in enumerate(EAT):
        P('       d %.1f  ' % d + ' '.join('%6.1f' % q[2] for q in J['eat_extra'] if q[0] == d) + '   families ' + ' '.join('%.2f/%.1f' % tuple(q[3]) for q in J['eat_extra'] if q[0] == d))
    P('   extra company the simulation itself gives blue hosts at the same halo mass (0.1 dex bins, centrals of 10.6-11.7):')
    for si in range(3):
        t, F0, _, _ = sim_feats(si, .15, 0., False)
        g = t['cen'] & (t['m'] > 10.6) & (t['m'] < 11.7)
        c = net(F0.toarray()[:, None], 'ring')[:, 0, 3] if False else np.asarray(F0[:, 1 + 2 * NB + 3].todense()).ravel() - np.asarray(F0[:, 1 + 2 * NB + 4].todense()).ravel() * ARI[3]
        hb = np.clip(((np.log10(t['mh']) - 11.5) / .1).astype(int), 0, 30)
        z = []
        for nm, bl in [('own', ranks(si, .15, False, 'mh')[5])] + [('a %.1f' % a, blue_flags(si, a, 0., .4, 0, BASE)) for a in (0., .3, .6)]:
            nb, nr = (np.bincount(hb[g & s], minlength=31) for s in (bl, ~bl))
            kb, kr = (np.bincount(hb[g & s], c[g & s], minlength=31) for s in (bl, ~bl))
            ok = (nb > 20) & (nr > 20)
            z.append('%s %+.2f' % (nm, kb[ok].sum() / (nb[ok] * kr[ok] / nr[ok]).sum() - 1))
        P('     %s: ' % SAMPLES[si][0] + ', '.join(z))
    json.dump(J, open(os.path.join(HERE, 'a4_attack2.json'), 'w'), indent=1, default=str)
    P('WFI2; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')


def part3():
    P = Tee(os.path.join(HERE, 'a4_attack3.out'))
    sw = sky18(True)
    R_ = worlds()
    LN = Lines(R_, sw['r'])
    n = 80
    P('h4) HOW OFTEN DOES A FALSE LEAD APPEAR? %d made-up skies of the real size from each world, judged like the sky' % n)
    real = judge_all(sw['x'], sw['r'], sw['cov'], LN)
    P('  the sky: best halo %.1f, best law can %.1f alt %.1f, leads %.1f / %.1f' % (real['halo'], real['canonical']['chi'], real['alt']['chi'], real['canonical']['lead'], real['alt']['lead']))
    with get_context('spawn').Pool(3) as pool:
        for nm, f, v in [('halos a 0', A0F, 0), ('halos a .15', (.15, 0.), 0), ('halos a .3', A3F, 0), ('halos a .6', (.6, 0.), 0), ('halos a 0 b .3', (0., .3), 0),
                         ('law can N 2.5 a 0', A0F, VAR.index(('canonical', 2.5))), ('law alt N 2 a 0', A0F, VAR.index(('alt', 2.))), ('halos with 0.6 of the mass, a 0', A0F, VAR.index(('mass', .6)))]:
            X, R9 = mocks(f, v, n, sw['r'], pool)
            o = [judge_all(X[i], R9[i], sw['cov'], LN) for i in range(n)]
            h = np.array([q['halo'] for q in o])
            L = {k: np.array([q[k]['lead'] for q in o]) for k in FOOT}
            P('  truth %-32s best halo chi2 %5.1f +- %4.1f, no halo world above 1 per cent in %2d of %d | lead can %+6.1f +- %4.1f (largest %+.1f) | alt %+6.1f +- %4.1f (largest %+.1f)' % (
                nm, h.mean(), h.std(), (chi2d.sf(h, 18) < .01).sum(), n, L['canonical'].mean(), L['canonical'].std(), L['canonical'].max(), L['alt'].mean(), L['alt'].std(), L['alt'].max()))
    P('WFI2; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')


def scatter():
    P = Tee(os.path.join(HERE, 'a4_attack_scatter.out'))
    P('c) EXTRA SCATTER of 0.15 dex between simulated and DESI star mass, hosts and companions')
    sw = sky18(True)
    for nm, kw, sk in (('scatter 0.15', {}, {}), ('scatter 0.15, blue star masses +0.1', {}, dict(blue_shift=.1)), ('scatter 0.15, blue star masses -0.1', {}, dict(blue_shift=-.1))):
        s = sky18(True, **sk) if sk else sw
        show(P, nm, judge_all(s['x'], s['r'], s['cov'], Lines(worlds(**kw), s['r'])), 18)
    LN = Lines(worlds(), sw['r'])
    for f in FAM[::3]:
        m = mass_need(sw['x'], sw['r'], sw['cov'], LN, f)
        P('  mass factor of blue halos, link a %.2f: %.2f (%.2f to %.2f)  chi2 %.1f chance %.4f; largest at 5 / 1 per cent %.2f / %.2f' % (f[0], *m[:5], *m[5]))
    P('WFI2; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.')


if __name__ == '__main__':
    if os.environ.get('WFI2_SCAT'):
        scatter()
    else:
        {'1': part1, '2': part2, '3': part3}[sys.argv[1]]()
