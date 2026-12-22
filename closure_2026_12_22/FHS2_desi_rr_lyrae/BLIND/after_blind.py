"""Checks made AFTER the blind numbers were locked and the main program was read. Run: python3 -I -B after_blind.py variants NAME | inner"""
import importlib.util
import os
import sys
import numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sp = importlib.util.spec_from_file_location('attack_blind', os.path.join(HERE, 'attack_blind.py'))
A = importlib.util.module_from_spec(sp)
sp.loader.exec_module(A)
P, S, E = A.P, A.S, A.E


def variants(name):
    """the frozen variants and the published-spread test with the fast K giant out"""
    pr = P.prior()
    g = P.read('onestar')['without the K giant | ' + name]['all']
    orig = P.rv_stars

    def no_giant(**k):
        rv, seen = orig(**k)
        return P.pick(rv, ~A.fast_giant(rv)), seen
    P.rv_stars = no_giant
    out = {'nominal': [g['f'], g['sigma'], g['z'], g['word']]}
    print('%-11s fast K giant out: f %.3f +- %.3f z %+.2f %s' % (name, g['f'], g['sigma'], g['z'], g['word']))
    for k, spec in P.variants().items():
        r = P.run_variant(spec, name, pr)
        f = r['f'] / A.BIAS
        z = (f - 1) / g['sigma']
        ch = P.word(z) != g['word']
        out[k] = [f, z, P.word(z), bool(ch)]
        print('  %-42s f %.3f z %+.2f %-11s %s' % (k, f, z, P.word(z), 'CHANGES THE WORD' if ch else ''), flush=True)
    rv, seen = no_giant()
    pm = P.pm_stars(seen)
    fld = E.load_field(P.FIELD, name)
    new = []
    for q in P.make_groups(rv, pm, fld):
        if q.k == 3:
            new.append(E.Group(q.y[:, 1:], q.A[:, 1:], q.q[:, 1:], q.M[:, 1:, 1:], q.K[:, 1:, 1:], q.spread))
        elif q.k == 2:
            new.append(q)
    for nm, s, e, rad in (('K giants', 101.4, 6.1, 92.0), ('H3+ giants', 77.0, 4.5, 100.0), ('Keck RR Lyrae', 70.0, 7.0, 100.0)):
        f = E.Fit(new, pr)
        f.extra = (E.SpreadTable(fld, np.array([rad]), P.ALPHA), s, e)
        f.best()
        v = f.th[0] / A.BIAS
        z = (v - 1) / g['sigma']
        ch = P.word(z) != g['word']
        out['published ' + nm] = [float(v), float(z), P.word(z), bool(ch)]
        print('  radial speeds replaced by published %-14s f %.3f z %+.2f %-11s %s' % (nm, v, z, P.word(z), 'CHANGES THE WORD' if ch else ''))
    P.save('after_variants_' + name, out)


def give_motion(o, kind):
    """DR4 motions for stars outside the fetched tables: BHB by exact DR3 id, RR Lyrae by place in the Gaia RR Lyrae file"""
    n = len(o['ra'])
    for k in ('pmra', 'pmdec', 'pmra_error', 'pmdec_error', 'pmra_pmdec_corr', 'ruwe'):
        o[k] = np.full(n, np.nan)
    if kind == 'BHB':
        x = S.read_csv(os.path.join(S.OCR, 'ocr1_xm.csv'))
        tab = {}
        for i, (a, b) in enumerate(zip(x['dr3_source_id'], x['probable_match'])):
            if b == 'True':
                tab.setdefault(int(a), []).append(i)
        for i in range(n):
            h = tab.get(int(o['dr3'][i]), [])
            if len(h) == 1:
                for k in ('pmra', 'pmdec', 'pmra_error', 'pmdec_error', 'pmra_pmdec_corr', 'ruwe'):
                    s = x[k][h[0]]
                    o[k][i] = float(s) if s else np.nan
    elif kind in ('DR', 'RL'):
        g = S.gaia_rrl()
        j, _ = S.sphere_match(o['ra'], o['dec'], g['ra'], g['dec'], 1.0)
        for k in ('pmra', 'pmdec', 'pmra_error', 'pmdec_error', 'pmra_pmdec_corr', 'ruwe'):
            o[k] = np.where(j >= 0, g[k][np.maximum(j, 0)], np.nan)
    ok = o['ruwe'] < 1.4
    for k in ('pmra', 'pmdec', 'pmra_error', 'pmdec_error', 'pmra_pmdec_corr'):
        ok &= np.isfinite(o[k])
    o['haspm'] = ok
    o['g'] = np.full(n, np.nan)
    return o


def inner():
    """60 to 80 kpc with motions for the radial-speed stars too, and the enclosed masses side by side"""
    G = 4.30091e-6
    res = {}
    for w in ((60.0, 80.0), (60.0, 70.0), (70.0, 80.0), (80.0, 120.0)):
        got, seen = [], []
        for k, o in (('BHB', S.list_bhb()), ('KG', S.list_kg()), ('DR', S.list_dr()), ('RL', S.list_rl())):
            S.add_place(o)
            m = (o['r'] >= w[0]) & (o['r'] < w[1]) & S.sky_ok(o['ra'], o['dec']) & (np.abs(o['vgsr']) <= 400)
            o = give_motion(S.cut(o, m), k) if w[0] < 80 else S.attach_gaia(S.cut(o, m))
            if seen:
                j, _ = S.sphere_match(o['ra'], o['dec'], np.concatenate([q['ra'] for q in seen]), np.concatenate([q['dec'] for q in seen]), 2.0)
                o = S.cut(o, j < 0)
            seen.append(o)
            sp_, es = S.side_speed(o)
            o = S.cut(o, ~(np.where(o['haspm'], (sp_ - 533) / es, -9) > 3))
            got.append(dict({q: o[q] for q in P.KEEP}, list=np.array([k] * len(o['ra']))))
        rv = {q: np.concatenate([g[q] for g in got]) for q in P.KEEP + ('list',)}
        rv = P.pick(rv, ~A.fast_giant(rv))
        pm = P.pm_stars({q: np.concatenate([g[q] for g in seen]) for q in ('ra', 'dec')}, window=w)
        rm = np.median(np.concatenate([rv['r'], pm['r']]))
        for half, sel in (('all', 0), ('north', 1), ('south', -1)):
            a, b = (rv, pm) if sel == 0 else (P.pick(rv, rv['b'] * sel > 0), P.pick(pm, pm['b'] * sel > 0))
            f, th, l, s = A.quick(a, b, error=True)
            v = f * A.CAN.vc(rm)
            res['%d-%d %s' % (*w, half)] = [float(f), float(s), float(v), float(v * v * rm / G / 1e11), float(rm)]
            print('  %3.0f to %3.0f kpc %-5s (%3d + %3d stars, %3d with both): f %.3f +- %.3f beta %+.2f; circular speed %.0f, mass inside %.0f kpc %.2f e11 Msun' % (
                w[0], w[1], half, len(a['ra']), len(b['ra']), a['haspm'].sum(), f, s, th[1], v, rm, v * v * rm / G / 1e11), flush=True)
    P.save('after_inner', res)


if __name__ == '__main__':
    globals()[sys.argv[1]](*sys.argv[2:])
