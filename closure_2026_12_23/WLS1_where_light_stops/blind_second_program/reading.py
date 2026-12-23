"""The reading. Written after the checks, before the light was seen. Sentences of the criteria: L = (far - near)/error, Hh = (far - h near)/error,
h = far over near of the ordinary halo by the same spin with the row's own weights; error = 80 patches left out in turn (b, random points, repair inside), 0.05 on top.
Rows on parts of the lenses use the main b (new and alone, the row's own sources and repair)."""
from analysis import *
D = Data()
new = grp == 0
lone = grp <= 1
ALL, KI, DE, DN, DF = slice(0, 5), slice(0, 1), slice(1, 5), slice(1, 3), slice(3, 5)
HAL = at(bylabel(disc_halo_light()), lm)
SIM = sim_light(lm)
q = lambda x, e: '%.3f +- %.3f' % (x, e)
def word(L, H): return 'STOPS SHORT' if L <= -3 else ('GOES ON' if abs(L) <= 2 and H >= 3 else 'CANNOT TELL')
bs = {}
def getb(sel, comps, rep):
    k = (sel, comps.start, comps.stop, rep)
    if k not in bs: bs[k] = fitb(D, {'new': new, 'crowd': grp == 2, 'old': grp == 1, 'oldcrowd': grp == 3, 'lone': lone}[sel], comps=comps, rep=rep)
    return bs[k]
for foot, a0 in A0.items():
    print('=====', foot)
    u = light(lm+.35, a0)
    m = at(forecast(a0), lm)
    m2 = at(forecast(a0, 2000.), lm)
    CUT = {rc: at(forecast(a0, float(rc)), lm) for rc in (50, 70, 100, 125, 150, 175, 200, 250, 300, 350, 400, 500, 600, 700, 850, 1000, 1300, 2000)}
    cache = {}
    def row(nm, sel=new, comps=ALL, rep='std', bsel='new', btimes=1., near=NEAR, far=FAR, mod=None, tag='new', full=False):
        k = (tag, rep)
        if k not in cache:
            r = Row(D, sel, u, rep=rep)
            cache[k] = (r, r.den(m), r.den(HAL), r.den(m2) if tag == 'new' else None)
        r, M, H, M2 = cache[k]
        if mod == 2: M = M2
        b = getb(bsel, comps, rep)*btimes
        N = r.N-b[:, None, None]*r.A
        a, f = ratio(N, M, comps, near), ratio(N, M, comps, far)
        h = ratio(H, M, comps, far)[0]/ratio(H, M, comps, near)[0]
        d1, d2 = f-a, f-h*a
        e1, e2 = np.hypot(jk(d1), .05), np.hypot(jk(d2), .05)
        L, Hh = d1[0]/e1, d2[0]/e2
        w = word(L, Hh)
        s = '%-34s near %s  far %s  Q %s  L %5.2f  Hh %5.2f (h %.3f)  b %s  %s' % (nm, q(a[0], np.hypot(jk(a), .05)), q(f[0], np.hypot(jk(f), .05)), q((f/a)[0], jk(f/a)), L, Hh, h, q(b[0], jk(b)), w)
        print(s, flush=True)
        if full:
            print('   without the 0.05: near %.3f far %.3f far - near %.3f' % (jk(a), jk(f), jk(d1)), '; halo', 'FITS' if abs(Hh) <= 2 else ('STRAINED' if abs(Hh) <= 3 else 'FAILS'), '; Hh with 0.55: %.2f' % ((f-.55*a)[0]/np.hypot(jk(f-.55*a), .05)))
            t = ratio(r.A, M, comps, far), ratio(r.A, M, comps, near)
            g = ratio(r.N, M, comps, far), ratio(r.N, M, comps, near)
            k = (g[0]-g[1])/(t[0]-t[1])
            print('   light from around (b = 1) near %.3f far %.3f; it must be counted %.1f times to bring far to near' % (t[1][0], t[0][0], k[0]))
            y = np.stack([ratio(N, M, comps, slice(j, j+1)) for j in range(NR)], 1)
            yh = np.array([ratio(H, M, comps, slice(j, j+1))[0] for j in range(NR)])
            S_ = r.den(SIM)
            ys = np.array([ratio(S_, M, comps, slice(j, j+1))[0] for j in range(NR)])
            C = jk(y)
            hart = (NP-NR-2)/(NP-1)
            Ci = np.linalg.inv(C)*hart
            print('   ring      '+' '.join('%4d-%-4d' % (EDGES[j], EDGES[j+1]) for j in range(NR)))
            print('   over law  '+' '.join('%9.3f' % x for x in y[0])); print('   error     '+' '.join('%9.3f' % x for x in np.sqrt(np.diag(C))))
            print('   spin halo '+' '.join('%9.3f' % x for x in yh)); print('   simulated '+' '.join('%9.3f' % x for x in ys))
            def fit(t): A = (t@Ci@y[0])/(t@Ci@t); return A, (y[0]-A*t)@Ci@(y[0]-A*t)
            res = []
            for rc, X in CUT.items():
                Z = r.den(X)
                t = np.array([ratio(Z, M, comps, slice(j, j+1))[0] for j in range(NR)])
                res.append((rc,)+fit(t))
            best = min(res, key=lambda x: x[2])
            print('   end of the extra mass, height free (chi2 of 10 rings):', ' '.join('%d:%.2f/%.1f' % x for x in res))
            print('   best end %d kpc, height %.2f, chi2 %.1f; within 1 of best: %s; within 4: %s' % (best+([x[0] for x in res if x[2] < best[2]+1], [x[0] for x in res if x[2] < best[2]+4])))
            for nm2, t in (('spin halo', yh), ('simulated', ys)): print('   %s, height free: %.2f chi2 %.1f; as it stands chi2 %.1f' % ((nm2,)+fit(t)+((y[0]-t)@Ci@(y[0]-t),)))
        return w
    main = row('MAIN', full=True)
    print('rows')
    W = {}
    def R(nm, **k): W[nm] = row(nm, **k)
    R('KiDS alone', comps=KI); R('DECADE alone', comps=DE); R('DECADE far sources', comps=DF); R('DECADE near sources', comps=DN)
    R('no repair', rep='none')
    for nm, s in (('strictly alone', d['strictly_alone']), ('no flagged satellite', ~d['flagged_satellite']), ('brighter than 18.9', d['app_mag'] < 18.9),
                  ('z below 0.2', z < .2), ('z above 0.2', z >= .2), ('log star mass below 10.4', lm < 10.4), ('log star mass above 10.4', lm >= 10.4)): R(nm, sel=new & s, tag=nm)
    R('nothing off for around', btimes=0.); R('around twice', btimes=2.); R('b from crowds', bsel='crowd')
    R('near from 65', near=slice(3, 7)); R('near from 95', near=slice(4, 7)); R('far 300 to 650', far=slice(7, 9)); R('far 440 to 1000', far=slice(8, 10)); R('law ended at 2 Mpc', mod=2)
    ch = [k for k in W if W[k] != main]
    print('LANE WORD (%s): %s%s; rows that change it: %s' % (foot, main, ', FRAGILE' if ch else '', ch))
    print('not on the list: repair nowhere below 1'); row('floor', rep='floor')
    print('other groups, with the b of the new and alone')
    row('old and alone', sel=grp == 1, tag='old', full=True)
    row('new and old, alone', sel=lone, tag='lone', full=True)
    row('  the same, b from both', sel=lone, tag='lone', bsel='lone')
    for g, nm, bb in ((2, 'new, not alone', 'crowd'), (3, 'old, not alone', 'oldcrowd')):
        row(nm, sel=grp == g, tag=nm, full=True); row('  the same, own b', sel=grp == g, tag=nm, bsel=bb)
