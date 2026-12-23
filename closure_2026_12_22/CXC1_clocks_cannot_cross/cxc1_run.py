"""CXC1 runs: the collisions of FROZEN_CRITERIA.md section 3 and their lag ratio f = d / s.
  python3 cxc1_run.py list                       names of all runs
  python3 cxc1_run.py do NAME [NAME ...]         runs them, one json per run in runs/
  python3 cxc1_run.py grade [MUTATE]             table, kindest f per shape, words; MUTATE grades a twin as a clock (must read WINDOW, exit 1)
Units in the output: kpc, km/s, 1e14 Msun, Gyr. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); RUNS = os.path.join(HERE, 'runs')
OBS, ERR = 0.132, 0.081                      # section 4
BULLET, MACS = (3.5, 2.3), (2.5, 2.6)        # lens mass inside 300 kpc, 1e14 Msun
LAW = {'canonical': 1.15, 'alt': 1.18}       # section 5, footings

def spec():
    """name -> settings. vote: counts for the word. n 3 is run on finer cells (its core is small)."""
    r = {}
    def add(name, n, R, b, vote, **k): r[name] = dict(dict(n=n, R=R, b=b, vote=vote, pair='bullet', cold='clock', G=1.0, vf=1.0, dx=None), **k)
    for n in (1.0, 3.0, 1.5, 0.5):
        for R in ((0.5, 1.0, 1.5) if n in (1.0, 3.0) else (0.5, 1.0)):
            for b in ((0.3, 0.15, 0.0) if n in (1.0, 3.0) else (0.3, 0.0)): add('n%g_R%g_b%d' % (n, R, 1000 * b), n, R, b, True)
    for n in (1.0, 3.0): add('macs_n%g_R1_b0' % n, n, 1.0, 0.0, True, pair='macs'); add('macs_n%g_R0.5_b300' % n, n, 0.5, 0.3, True, pair='macs')
    for v in (1.3, 1.6):                                             # amendment A2: runs whose galaxies stay too close, started faster
        for n, R, b in ((3.0, 1.0, 0.3), (3.0, 1.0, 0.0), (3.0, 1.0, 0.15), (3.0, 0.5, 0.3), (3.0, 0.5, 0.15), (3.0, 0.5, 0.0), (1.5, 0.5, 0.0), (3.0, 1.5, 0.3), (3.0, 1.5, 0.15), (3.0, 1.5, 0.0)): add('n%g_R%g_b%d_v%g' % (n, R, 1000 * b, v), n, R, b, True, vf=v)
        for n, R, b in ((1.0, 0.5, 0.3), (3.0, 1.0, 0.0), (3.0, 0.5, 0.3)): add('macs_n%g_R%g_b%d_v%g' % (n, R, 1000 * b, v), n, R, b, True, pair='macs', vf=v)
    for n, R, b in ((1.0, 1.0, 0.3), (1.0, 0.5, 0.3), (3.0, 0.5, 0.3), (3.0, 1.0, 0.0), (1.0, 1.0, 0.0)): add('twin_n%g_R%g_b%d' % (n, R, 1000 * b), n, R, b, False, cold='bodies')
    for v in (1.3, 1.6): add('twin_n3_R0.5_b300_v%g' % v, 3.0, 0.5, 0.3, False, cold='bodies', vf=v)    # amendment A2, rule 2, for a twin
    add('twin_n3_R1_b300', 3.0, 1.0, 0.3, False, cold='bodies'); add('twin_n1_R0.5_b0', 1.0, 0.5, 0.0, False, cold='bodies')
    for f in LAW:
        for n in (1.0, 3.0): add('law_%s_n%g' % (f, n), n, None, None, False, G=LAW[f])          # at the kindest run of that shape
    for n in (1.0, 3.0):
        add('small_n%g_R0.35_b300' % n, n, 0.35, 0.3, False); add('heat_n%g' % n, n, None, None, False, cold='clock_heat'); add('fast_n%g' % n, n, None, None, False, vf=1.3); add('fine_n%g' % n, n, None, None, False, dx='fine')
    for n in (2.0, 2.5):                                             # no vote: shapes between 1.5 and 3, asked for after n = 3 gave no usable time
        for R, b in ((1.0, 0.3), (0.5, 0.3), (1.0, 0.0)): add('extra_n%g_R%g_b%d' % (n, R, 1000 * b), n, R, b, False)
        add('extratwin_n%g_R1_b300' % n, n, 1.0, 0.3, False, cold='bodies')
    for v in (1.0, 1.3): add('heat_n3_R1_b300_v%g' % v, 3.0, 1.0, 0.3, False, cold='clock_heat', vf=v)    # no vote: heat of the shock kept, for the shape without a usable time
    add('nopressure_n1_R1_b300', 1.0, 1.0, 0.3, False, cold='nopressure')
    return r
def cell(s):
    d = 0.05 if s['R'] >= 1.5 else 0.045 if s['R'] >= 1.0 else 0.04
    if 2 <= s['n'] < 3: d = 0.03 if s['R'] >= 1 else 0.025
    if s['n'] >= 3: d = min(d, s['R'] / 30.0, 0.03) if s['R'] < 1.5 else 0.035
    if s['n'] >= 3 and s['R'] == 0.5 and s['cold'] != 'bodies' and (s['b'] != 0.3 or s['vf'] != 1 or s['pair'] != 'bullet'): d = 0.025    # R/20, to save time; the one at b = 300 has R/30
    if s['R'] < 0.5: d = 0.025
    return d / 1.5 if s['dx'] == 'fine' else d

def run(name, s, verbose=True):
    import mlx.core as mx, cxc1_core as C
    n, R, b = s['n'], s['R'], s['b']; G = C.G0 * s['G']; ma, mb = BULLET if s['pair'] == 'bullet' else MACS; dx = cell(s); t0 = time.time()
    A, B = C.halo_lens(n, R, ma, 0.15, G=G), C.halo_lens(n, R, mb, 0.10, G=G); MA, MB = A['Mc'] + A['Mg'], B['Mc'] + B['Mg']; M = MA + MB
    e = max(R, 1.0); dist = 2 * e; d = math.hypot(dist, b); v0 = s['vf'] * math.sqrt(2 * G * M / d)                    # from rest at infinity, edges touching
    ha = (A, (-dist * MB / M, -b * MB / M, 0.0), (v0 * MB / M, 0.0, 0.0)); hb = (B, (dist * MA / M, b * MA / M, 0.0), (-v0 * MA / M, 0.0, 0.0))
    half = max(dist * MA / M, dist * MB / M) + e + 0.3; box = (2 * half, 2 * (e + b * max(MA, MB) / M + 0.3), 2 * (e + 0.3))
    S = C.Sim([ha, hb], box, dx, cold=s['cold'], G=G, npart=600000); m0, p0 = S.totals(); pu = MA * v0 * MB / M
    rows = []; dmin = 9e9; passed = False; tnext = 0; c0 = None; track = []
    while S.nstep < 4000:
        S.step(); x = np.array(S.x[:2]); sep = float(np.linalg.norm(x[1] - x[0]))
        if sep < dmin: dmin = sep; tp = S.t; vp = float(np.linalg.norm(np.array(S.v[1] - S.v[0])))
        passed = passed or (sep > dmin + 0.05 and dmin < 0.6)
        if passed and sep >= 0.2 and S.t >= tnext:
            tnext = S.t + 0.01; Lc, Lg, X = S.maps(); lens = C.smooth(Lc + Lg, dx, 0.05); xr = C.smooth(X, dx, 0.03); pl, px = C.peaks(lens, dx), C.peaks(xr, dx); only = C.peaks(C.smooth(Lc, dx, 0.05), dx); wide = C.peaks(C.smooth(Lc + Lg, dx, 0.1), dx); r = []
            sw = np.array(S.x[2:2 + 2 * S.ns])[:, :2]
            for q in (0, 1):
                g = x[q][:2]; near = lambda P: min(P, key=lambda p: math.hypot(p[0] - g[0], p[1] - g[1])); a, h = near(pl), near(px); dl, dg = math.hypot(a[0] - g[0], a[1] - g[1]), math.hypot(h[0] - g[0], h[1] - g[1])
                aw = near(wide); w = sw[q * S.ns:(q + 1) * S.ns]; near3 = np.hypot(w[:, 0] - g[0], w[:, 1] - g[1]) < 0.3
                r.append(dict(d=1000 * dl, s=1000 * dg, f=dl / dg if dg > 1e-6 else None, lens=[1000 * a[0], 1000 * a[1]], gas=[1000 * h[0], 1000 * h[1]], gal=[1000 * g[0], 1000 * g[1]], swarm_near=float(near3.mean()), d_wide=1000 * math.hypot(aw[0] - g[0], aw[1] - g[1])))
            rows.append(dict(t=(S.t - tp) * C.GYR, sep=1000 * sep, halves=r, npeaks=len(pl), npeaks_gas=len(px), npeaks_cold=len(only)))
        if passed and (sep > 1.05 or (rows and sep < 0.45 and max(w['sep'] for w in rows) > 450 and S.t > tp + 0.2)): break
        if passed and rows and sep < 0.2: break                       # fell back together after the first passage
        if S.t > tp + 1.6 and passed: break
        if not passed and S.t > 4: break
    m1, p1 = S.totals()
    good = [w for w in rows if 500 <= w['sep'] <= 1000 and all(h['s'] >= 100 for h in w['halves'])]
    for w in good: w['fmean'] = float(np.mean([h['f'] for h in w['halves']]))
    best = min(good, key=lambda w: w['fmean']) if good else None; at720 = min((w for w in rows if w['sep'] >= 500), key=lambda w: abs(w['sep'] - 720)) if any(w['sep'] >= 500 for w in rows) else None
    out = dict(name=name, set=s, dx=1000 * dx, shape=S.shape, steps=S.nstep, seconds=round(time.time() - t0, 1), v_start=1000 * v0, v_pass=1000 * vp, nearest=1000 * dmin, M_clock=[A['Mc'], B['Mc']], depth=[1000 * A['h0'] ** .5, 1000 * B['h0'] ** .5],
               sound=[1000 * (A['h0'] / n) ** .5, 1000 * (B['h0'] / n) ** .5], mass_kept=m1 / m0, momentum_left=float(np.abs(p1 - p0).max() / pu), best=best, at720=at720, rows=rows, sep_max=max([w['sep'] for w in rows] or [0]))
    os.makedirs(RUNS, exist_ok=True); json.dump(out, open(os.path.join(RUNS, name + '.json'), 'w'), indent=0)
    if verbose: print(line(out), flush=True)
    return out
def line(o):
    b = o['best']; s = o['set']; h = 'n %.1f R %.2f b %3.0f %-10s' % (s['n'], s['R'], 1000 * s['b'], s['cold'])
    if not b: return '%-22s %s  no time with both gas offsets >= 100 kpc and 500 to 1000 kpc apart (largest separation %.0f)' % (o['name'], h, o['sep_max'])
    q = b['halves']; a = o['at720']
    return '%-22s %s f %.2f (%.2f, %.2f)  d %4.0f %4.0f  s %4.0f %4.0f  apart %4.0f  peaks %d  | at 720: d %4.0f %4.0f s %4.0f %4.0f | v %4.0f pass, near %3.0f, M %.1f %.1f, mass %.3f mom %.3f, %d steps %.0f s' % (
        o['name'], h, b['fmean'], q[0]['f'], q[1]['f'], q[0]['d'], q[1]['d'], q[0]['s'], q[1]['s'], b['sep'], b['npeaks'], a['halves'][0]['d'], a['halves'][1]['d'], a['halves'][0]['s'], a['halves'][1]['s'], o['v_pass'], o['nearest'], *o['M_clock'], o['mass_kept'], o['momentum_left'], o['steps'], o['seconds'])
def load():
    return {f[:-5]: json.load(open(os.path.join(RUNS, f))) for f in sorted(os.listdir(RUNS)) if f.endswith('.json')} if os.path.isdir(RUNS) else {}
def kindest(D, n):
    v = [o for o in D.values() if o['set']['vote'] and o['set']['n'] == n and o['best']]
    return min(v, key=lambda o: o['best']['fmean']) if v else None
def word(f): return 'SHUT' if f >= OBS + 5 * ERR else 'WINDOW' if f < OBS + 3 * ERR else 'CANNOT TELL'

if __name__ == '__main__':
    SP = spec(); cmd = sys.argv[1]
    if cmd == 'list': print('\n'.join('%-22s %s' % (k, {a: b for a, b in v.items() if a != 'pair'}) for k, v in SP.items()))
    if cmd == 'do':
        for name in sys.argv[2:]:
            s = dict(SP[name])
            if s['R'] is None:                                     # a check at the kindest voting run of its shape
                k = kindest(load(), s['n'])['set']; s.update(R=k['R'], b=k['b'], pair=k['pair'])
            run(name, s)
    if cmd == 'grade':
        D = load(); MUT = 'MUTATE' in sys.argv; bad = 0; order = {'WINDOW': 0, 'CANNOT TELL': 1, 'SHUT': 2}
        print('measured f = %.3f +- %.3f: SHUT from %.2f, WINDOW below %.2f' % (OBS, ERR, OBS + 5 * ERR, OBS + 3 * ERR))
        for k in SP:
            if k in D: print(line(D[k]))
            else: print('%-22s not run' % k)
        tw = [o for k, o in D.items() if k.startswith('twin') and (o['set']['n'] >= 3 or o['set']['R'] <= 0.5)]; tw = [o for o in tw if o['best']]; okc = len(tw) >= 3 and all(o['best']['fmean'] <= 0.25 and min(h['s'] for h in o['at720']['halves']) >= 100 for o in tw)
        print('\ncontrol (bodies that pass through, halos narrower than their distance): %s, f %s' % ('OK' if okc else 'FAILS', ' '.join('%.2f' % o['best']['fmean'] for o in tw)))
        far = {}                                                   # no vote: runs without a usable time, read at their largest separation
        for o in D.values():
            if o['set']['cold'].startswith('clock') and not o['best'] and o['rows']:
                w = max(o['rows'], key=lambda q: q['sep']); far.setdefault(o['set']['n'], []).append((np.mean([h['d'] for h in w['halves']]) / np.mean([h['s'] for h in w['halves']]), w['sep'], o['name']))
        for n in sorted(far): print('no usable time, n %.1f: mean lens offset over mean gas offset at the largest separation %s' % (n, ' '.join('%.2f (%.0f kpc)' % v[:2] for v in sorted(far[n]))))
        W = {}
        for n in (0.5, 1.0, 1.5, 3.0):
            need = [k for k, s in SP.items() if s['vote'] and s['n'] == n and s['b'] == 0.3 and s['R'] in (0.5, 1.0) and s['pair'] == 'bullet'] + (['n%g_R1_b0' % n, 'macs_n%g_R1_b0' % n] if n in (1.0, 3.0) else [])
            miss = [k for k in need if k not in D]; o = kindest(D, n)
            if MUT and n == 1.0: o = D['twin_n1_R0.5_b300']          # sabotage: the pass-through twin graded as a clock
            if o is None: W[n] = 'NOT EVALUABLE'; print('n %.1f: no run' % n); continue
            f = o['best']['fmean']; w = word(f) if okc and not miss else 'NOT EVALUABLE'; W[n] = w
            print('n %.1f: kindest f = %.2f in %s, %.1f errors above the measurement: %s%s' % (n, f, o['name'], (f - OBS) / ERR, w, ' (missing: %s)' % ' '.join(miss) if miss else ''))
            for foot in LAW:
                q = D.get('law_%s_n%g' % (foot, n))
                if q and q['best']: fw = q['best']['fmean']; print('       %s, with the law\'s pull: f = %.2f: %s -> word on this footing %s' % (foot, fw, word(fw), min((w, word(fw)), key=lambda z: order.get(z, -1))))
            for c in ('heat', 'fast', 'fine'):
                q = D.get('%s_n%g' % (c, n))
                if q: print('       check %s: %s' % (c, 'f = %.2f: %s%s' % (q['best']['fmean'], word(q['best']['fmean']), '' if word(q['best']['fmean']) == w else '  <- other word: FRAGILE') if q['best'] else 'no usable time'))
        fam = 'NOT EVALUABLE' if 'NOT EVALUABLE' in W.values() else 'SHUT' if set(W.values()) == {'SHUT'} else 'WINDOW' if 'WINDOW' in W.values() else 'CANNOT TELL'
        print('\nform B\'s clock (n = 1): %s\nthe family: %s' % (W[1.0], fam))
        if MUT: print('MUTATE: twin graded as a clock reads %s' % W[1.0]); sys.exit(1 if W[1.0] == 'WINDOW' else 0)
