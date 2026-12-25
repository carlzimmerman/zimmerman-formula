#!/usr/bin/env python3
"""Attacks on the reading of ltg1b.py. Written after the seal and after the reading; moves no word.
  attack_b.py skies FOOT PART   made-up skies for the other samples and clocks
  attack_b.py read              everything against the real discs, writes attack_b.out"""
import os, sys, json
import numpy as np
import ltg1b as L

HERE, EXT = L.HERE, L.EXT
CAUSES = L.NOAGE + L.LATE
N = 100


def clocks(D):
    """Other clocks put on the colour scale by a straight line; second value = extra scatter against the true colour."""
    w = np.load(os.path.join(EXT, 'ltg1_widths.npz'))
    C = {}
    q = np.isfinite(w['d4'])
    b = np.polyfit(w['d4'][q], w['gr'][q], 2)
    for k, v in (('d4', np.polyval(b, D['d4'])), ('outer', None)):
        if v is None:
            q = np.isfinite(D['outer'])
            b = np.polyfit(D['outer'][q], D['gr'][q], 1)
            v = np.polyval(b, D['outer'])
        q = np.isfinite(v)
        e = (D['gr'] - v)[q]
        C[k] = (v, float(np.sqrt(max((1.4826 * np.median(abs(e - np.median(e))))**2 - 0.03**2, 0.02**2))))
    return C


def variants(W):
    D = W.D
    C = clocks(D)
    n = D['n']
    fresh = W.src > 0
    im = np.isfinite(D['Rdi'])
    P = {
        1: {'all, fresh skies': (None, None), 'SPARC out': (fresh, None), 'image discs, listed stars': (im, None),
            'image discs, no SPARC': (im & fresh, None), 'old discs': (D['new'] == 0, None), 'new discs': (D['new'] == 1, None)},
        2: {'SPARC': (~fresh, None), 'Apertif': (W.src == 1, None), 'WALLABY': (W.src == 2, None),
            '4000 A break': (None, 'd4'), 'same discs, colour': (np.isfinite(C['d4'][0]), None),
            'outer colour': (None, 'outer'), 'inside beyond a beam': (D['Rd'] >= D['beam'], None)}}
    return P, C


def pathof(foot, part):
    return os.path.join(EXT, 'ltg1b_attack_%s_%s.npz' % (foot, part))


def skies(foot, part):
    D = L.stores()
    K = json.load(open(os.path.join(EXT, 'ltg1b_cal.json')))[foot]['K']
    W = L.World(D, foot)
    V, C = variants(W)
    V = V[int(part)]
    S = np.zeros((len(CAUSES), N, len(V), 5))
    for a, c in enumerate(CAUSES):
        W.gains(1.4 if c == 'lossrough' else 1.0)
        for k in range(N):
            g = np.random.default_rng([99, {'can': 1, 'alt': 2}[foot], int(part), a, k])
            t = W.truth(g)
            X = W.listing(t, W.speeds(t, c, K, g), g, 1.4 if c == 'lossrough' else 1.0)
            M0 = W.misses(X)
            for b, (pick, clock) in enumerate(V.values()):
                M = M0
                if clock:
                    v, sc = C[clock]
                    M = W.misses(dict(X, gr=np.where(np.isfinite(v), t['gr'] + sc * g.standard_normal(len(v)), np.nan)))
                S[a, k, b] = W.slopes(M, pick=pick)
    np.savez(pathof(foot, part), S=S, names=CAUSES, variants=list(V))


def lines_for(S):
    """Same recipe as the sealed program, without its shown-only causes."""
    keep, L.SHOWN = L.SHOWN, []
    try:
        return L.lines_for(S, CAUSES)
    finally:
        L.SHOWN = keep


def rough(W, K, P, extra, foot, n=60, nb=60):
    """Skies with a wider own level (one disc in ten 'extra' times 0.045 dex off): is the word still right when lines move with the error?"""
    out = {}
    for a, c in enumerate(('loss', 'halo1', 'T2m', 'T2', 'T2loose')):
        W.gains(1.0)
        ws, es, vs = [], [], []
        for k in range(n):
            g = np.random.default_rng([55, a, k])
            t = W.truth(g)
            lv = W.speeds(t, c, K, g)
            odd = (g.random(288) < 0.1) * extra * 0.045 * g.standard_normal(288)
            M = W.misses(W.listing(t, lv + odd[W.id], g))
            v = L.numbers(W.slopes(M), P)[0]
            e = L.numbers(np.array([W.slopes(M, w=L.boot_w(288, W.src, g)) for _ in range(nb)]), P)[0].std(ddof=1)
            q = L.draw_lines(P['A']['tab'], e)
            ws.append(L.word(v, q['noage'], q['late'])); es.append(e); vs.append(v)
        out[c] = (np.mean(vs), np.std(vs), np.mean(es), np.mean([w == 'LATE GAS SHOWS' for w in ws]), np.mean([w == 'NO LATE GAS SEEN' for w in ws]))
    return out


def roughpath(foot):
    return os.path.join(EXT, 'ltg1b_attack_rough_%s.json' % foot)


def read():
    D = L.stores(speeds=True)
    lv = np.log10(D['V'])
    PP = json.load(open(L.LINES))
    out = ['LTG1, second program: attacks on its own reading. Written after the reading; no word moves here.']
    say = out.append
    J = {}
    for foot in ('can', 'alt'):
        P = PP[foot]['main']
        W = L.World(D, foot)
        X = W.listed(lv)
        M = W.misses(X)
        A = lambda W=W, M=M, **k: L.numbers(W.slopes(M, **k), P)[0]
        a0 = A()
        J[foot] = dict(A=float(a0))
        say(''); say('footing %s, main number %+.2f, sealed late line at the real error %.2f' % (foot, a0, 0.26 if foot == 'can' else 0.33))
        V, C = variants(W)
        say(' 1. Other samples and clocks, each with its own skies (right word for the trend-making T = 2 jump / no age on average)')
        for part in (1, 2):
            z = np.load(pathof(foot, part))
            for b, (name, (pick, clock)) in enumerate(V[part].items()):
                p = lines_for(z['S'][:, :, b])
                MM = W.misses(dict(X, gr=C[clock][0])) if clock else M
                r = L.read_row(W, MM, p, pick=pick, nb=300)
                a = r['A']
                m = (np.ones(288, bool) if pick is None else pick) & np.isfinite(MM['gr'])
                say('   %-26s %3d discs  gas, colour edge %+.3f+-%.3f %+.3f+-%.3f  inside %+.3f+-%.3f %+.3f+-%.3f  A %+.2f +- %.2f (%.2f, %.2f) %s  power %.2f / %.2f' % (
                    name, m.sum(), *[u for q in zip(r['slopes'], r['err']) for u in q], a['value'], a['err'], a['noage'], a['late'], a['word'],
                    p['A']['right_late']['T2m'], p['A']['power'][1]))
                J[foot][name] = r
                if name == 'all, fresh skies':
                    s = z['S'][:, :, b]
                    v = L.numbers(s, P)[0]
                    up, dn = max(P['A']['noage'], P['A']['late']), min(P['A']['noage'], P['A']['late'])
                    say('     sealed weights and lines on these fresh skies: ' + ', '.join('%s %.2f' % (c, ((v[k] >= up) if c in L.LATE else (v[k] < dn)).mean()) for k, c in enumerate(CAUSES)))
        # odd discs
        one = np.array([A(pick=np.arange(288) != k) for k in range(288)])
        o = np.argsort(-(one - a0))
        t = []
        for k in (1, 3, 5, 10, 15, 20):
            p = np.ones(288, bool); p[o[:k]] = False
            q = np.ones(288, bool); q[o[::-1][:k]] = False
            t.append('%d: %+.2f / %+.2f' % (k, A(pick=p), A(pick=q)))
        say(' 2. Strongest discs out (those that hold A down / those that hold it up): ' + ', '.join(t))
        say('    largest single pulls: ' + ', '.join('%s %+.2f' % (D['name'][k], one[k] - a0) for k in list(o[:4]) + list(o[::-1][:4])))
        p = np.ones(288, bool); p[o[:5]] = False
        s = W.slopes(M, pick=p)
        say('    without the five that hold it down most: gas, colour edge %+.3f %+.3f, inside %+.3f %+.3f, fit %+.2f' % tuple(s))
        J[foot]['strongest'] = t
        def again(lab, p):
            s = W.slopes(M, pick=p)
            g = np.random.default_rng(8)
            e = L.numbers(np.array([W.slopes(M, pick=p, w=L.boot_w(288, W.src, g)) for _ in range(300)]), P)[0].std(ddof=1)
            q, v = L.draw_lines(P['A']['tab'], e), L.numbers(s, P)[0]
            say('    %-52s %3d discs  gas, colour edge %+.3f %+.3f, inside %+.3f %+.3f, fit %+.2f, A %+.2f +- %.2f (%.2f, %.2f) %s' % (
                lab, p.sum(), *s, v, e, q['noage'], q['late'], L.word(v, q['noage'], q['late'])))
        Z = np.c_[np.eye(3)[W.src], M['mb'] - 10, (M['mb'] - 10)**2, M['x']]
        ee = abs(M['e'] - Z @ L.wls(Z, M['e'], W.sig_e)) / W.sig_e
        ei = np.where(W.has, abs(M['i'] - Z @ L.wls(Z[W.has], M['i'][W.has], W.sig_i[W.has])) / W.sig_i, 0)
        say('    taken out blind to colour, sealed weights:')
        again('discs beyond 3 errors at edge or inside', (ee < 3) & (ei < 3))
        again('discs beyond 2.5 errors at edge or inside', (ee < 2.5) & (ei < 2.5))
        old = D['new'] == 0
        again('old discs, sealed weights', old)
        again('old discs, beyond 3 errors out', old & (ee < 3) & (ei < 3))
        say('    picked by hand because they hold A down (one-sided, not a fair cut):')
        for k in (1, 3, 5, 10):
            p = np.ones(288, bool); p[o[:k]] = False
            again('%d strongest out' % k, p)
        k = o[0]
        say('    the strongest, %s: tilt %.0f, stars %.2f, gas %.2f, gas share %+.2f, colour %.2f, last ring %.1f disc lengths, miss at the edge %+.2f dex' % (
            D['name'][k], D['inc'][k], D['ms'][k], D['mg'][k], M['x'][k], D['gr'][k], D['last'][k] / D['Rd'][k], M['e'][k]))
        for lab, q in (('old', old), ('new', ~old)):
            Zq = Z[q][:, abs(Z[q]).sum(0) > 0]
            say('    gas share alone at the edge, %s discs: %+.3f' % (lab, L.wls(Zq, M['e'][q], W.sig_e[q])[-1]))
        # errors that could hide it
        t = []
        for k in (-0.9, -0.6, -0.3, 0.3, 0.6):
            f = 10**(k * (W.gr - 0.5))
            Y = dict(X, ms=X['ms'] + np.log10(f), st=X['st'] * f[W.id])
            t.append('%+.1f: %+.2f' % (k, A(M=W.misses(Y))))
        say(' 3. True star mass off by colour, dex per mag, A read with the sealed weights: ' + ', '.join(t))
        t = []
        for k in (-0.06, -0.03, 0.03, 0.06):
            t.append('%+.2f: %+.2f' % (k, A(M=W.misses(dict(X, gr=X['gr'] - k * W.tz)))))
        say('    dust with tilt taken out, mag per spread of tilt: ' + ', '.join(t))
        # fit choices
        keep = L.wls.__defaults__
        t = []
        for k in (1.0, 1.5, 3.0, 50.0):
            L.wls.__defaults__ = (None, k, 20)
            t.append('%g: %+.2f' % (k, A()))
        L.wls.__defaults__ = keep
        say('    discs held back beyond k errors: ' + ', '.join(t))
        far = D['eD'] > np.median(D['eD'])
        say('    near half %+.2f, far half %+.2f; %d discs with an inside reading only: %+.2f' % (A(pick=~far), A(pick=far), W.has.sum(), A(pick=W.has)))
        # spread of the real misses against the skies
        q = np.ones(288, bool)
        Z = np.c_[np.eye(3)[W.src], M['mb'] - 10, (M['mb'] - 10)**2, M['x'], M['gr'] - 0.5]
        e = M['e'] - Z @ L.wls(Z, M['e'], W.sig_e)
        say(' 4. Real spread at the edge: %.3f dex (middle 68 in 100: %.3f), own errors %.3f; discs beyond 3 errors: %d' % (
            e.std(), np.diff(np.percentile(e, [16, 84]))[0] / 2, np.median(W.sig_e), (abs(e) > 3 * W.sig_e).sum()))
        if os.path.exists(roughpath(foot)):
            R = json.load(open(roughpath(foot)))
            for ex, r in R.items():
                say('    skies with one disc in ten off by %s times the own level: ' % ex + '; '.join('%s A %+.2f, spread %.2f, error %.2f, LATE %.2f, NO LATE %.2f' % (c, *u) for c, u in r.items()))
        # how far from each cause
        er = json.load(open(os.path.join(HERE, 'ltg1b.json')))['read'][foot]['main']['A']['err']
        say(' 5. Distance of A from the mean of each cause, in the larger of real error and sky spread: ' + ', '.join(
            '%s %+.1f' % (c, (a0 - u[0]) / max(er, u[1])) for c, u in P['A']['tab'].items()))
    say(''); say(' 7. All rows again without discs whose listed colour is redder than 1.0 (redder than normal star light; the sealed program had no such cut)')
    for foot in ('can', 'alt'):
        for world in L.WORLDS:
            W = L.World(D, foot, world)
            M = W.misses(W.listed(lv))
            ok = W.gr <= 1.0
            for q in (L.SAMPLES if world == 'main' else ['all']):
                key = world if q == 'all' else q
                r = L.read_row(W, M, PP[foot][key], q, nb=200, pick=ok)
                J[foot]['notred ' + key] = r
                u = r['A']
                say('    %s %-9s out %d  gas, colour edge %+.3f+-%.3f %+.3f+-%.3f  inside %+.3f+-%.3f %+.3f+-%.3f  A %+.2f +- %.2f (%.2f, %.2f) %s%s' % (
                    foot, key, (~ok).sum(), *[x for y in zip(r['slopes'], r['err']) for x in y], u['value'], u['err'], u['noage'], u['late'], u['word'], '' if u['votes'] else ' (no vote)'))
    # smooth histories once more: does it matter that red discs had more gas before?
    say(''); say(' 6. Pen and paper again, no speed: smooth histories, canonical, slope at the edge for T = 1, 2, 3, 4, 6, 9')
    W = L.World(D, 'can')
    for lab, dm in (("rates' own, 0.3 lighter", -0.3), ('as listed', 0.0)):
        for cover in (True, False):
            v = []
            for T in (1, 2, 3, 4, 6, 9):
                ms = W.ms + dm
                fs, fg = L.smooth_shares(L.rate(W.gr) - 0.3 - dm, ms, W.mg if cover else W.mg - 9, T)
                v.append(W.gas_only(L.pack(W, L.late_dv(W.st * 10**dm, W.gs, W.r, W.a0, fs[W.id], fg[W.id]), ms))[0])
            say('    %-24s %s ' % (lab, 'new stars drawn first from gas already there ' if cover else 'every new star counted as late ordinary mass') + ' '.join('%+.3f' % u for u in v))
    J['note'] = 'attacks move no word'
    json.dump(J, open(os.path.join(EXT, 'ltg1b_attack.json'), 'w'), indent=0)
    out += ['', 'Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.']
    print('\n'.join(out))
    open(os.path.join(HERE, 'attack_b.out'), 'w').write('\n'.join(out) + '\n')


if __name__ == '__main__':
    if sys.argv[1] == 'skies':
        skies(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == 'rough':
        foot = sys.argv[2]
        K = json.load(open(os.path.join(EXT, 'ltg1b_cal.json')))[foot]['K']
        W = L.World(L.stores(), foot)
        P = json.load(open(L.LINES))[foot]['main']
        json.dump({str(x): {c: [float(u) for u in v] for c, v in rough(W, K, P, x, foot).items()} for x in (4, 8)}, open(roughpath(foot), 'w'))
    else:
        read()
