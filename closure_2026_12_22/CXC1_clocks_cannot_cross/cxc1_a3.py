"""CXC1 amendment A3: heavy central galaxies, wider passages, and a second measure: mass at the galaxies against mass at the gas (Bullet, Clowe et al. 2006).
  python3 cxc1_a3.py list | do NAME ... | grade [MUTATE]      runs in runs3/, one json and one small map file per run
Uses cxc1_core.py and the run loop of cxc1_run.py unchanged; adds a mass on each galaxy (felt by everything, seen by the lens).
MUTATE grades a halo of bodies that pass through as if it were a clock (must read WINDOW, exit 1).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); RUNS3 = os.path.join(HERE, 'runs3')
KM = ((0.31, 0.085), (0.18, 0.078)); UNIT = {'1.83e9': 18.27, '3.1e9': 31.0}      # measured differences; surface mass unit in 1e14 Msun per Mpc^2
L5, L3 = 28.74, 11.83; F5, F3 = 0.132 + 5 * 0.081, 0.132 + 3 * 0.081; ORD = ['WINDOW', 'CANNOT TELL', 'SHUT']

def spec():
    r = {}
    def add(name, n, R, b, m, vote, cold='clock', vf=1.0): r[name] = dict(n=n, R=R, b=b, mgal=m, vote=vote, pair='bullet', cold=cold, G=1.0, vf=vf, dx=None)
    nm = lambda p, n, R, b, m: '%sn%g_R%g_b%d_m%g' % (p, n, R, 1000 * b, 100 * m)          # m in 1e12 Msun in the name
    for m in (0.13, 0.0, 0.03):
        for b in (0.3, 0.0):
            for R in (0.5, 1.0, 1.5): add(nm('', 1.0, R, b, m), 1.0, R, b, m, True)
    for m in (0.13, 0.0):
        for b in (0.4, 0.15):
            for R in (0.5, 1.0): add(nm('', 1.0, R, b, m), 1.0, R, b, m, True)
    for vf in (1.3, 1.6):                                          # amendment A2, rule 2: runs without a usable time, started faster; they vote
        for b, m in ((0.3, 0.13), (0.0, 0.13), (0.4, 0.13), (0.15, 0.13), (0.3, 0.03), (0.0, 0.03)): add(nm('', 1.0, 0.5, b, m) + '_v%g' % vf, 1.0, 0.5, b, m, True, vf=vf)
    for n in (1.5, 0.5):
        for m in (0.13, 0.0):
            for b in (0.3, 0.0):
                for R in (0.5, 1.0): add(nm('', n, R, b, m), n, R, b, m, True)
    for R, b, m in ((0.5, 0.3, 0.0), (0.5, 0.0, 0.0), (1.0, 0.3, 0.0), (1.0, 0.0, 0.0), (0.5, 0.3, 0.03), (1.5, 0.3, 0.0)): add(nm('twin_', 1.0, R, b, m), 1.0, R, b, m, False, cold='bodies')
    for b in (0.6, 1.0):
        for R in (0.5, 1.0):
            for m in (0.0, 0.13): add(nm('wide_', 1.0, R, b, m), 1.0, R, b, m, False)
    add('slow_n1_R1_b150_m0', 1.0, 1.0, 0.15, 0.0, False, vf=0.8)
    # amendment A4: galaxies of 1.5e12 Msun, and faster starts where the galaxies do not reach 721 kpc. 'v4' = votes in A4's reading
    for b in (0.3, 0.0, 0.4, 0.15):
        for R in (0.5, 1.0, 1.5):
            if R == 1.5 and b in (0.4, 0.15): continue
            add(nm('', 1.0, R, b, 0.015), 1.0, R, b, 0.015, False)
            for vf in (1.3, 1.6):
                for m in (0.0, 0.015):
                    if R != 1.0: add(nm('', 1.0, R, b, m) + '_v%g' % vf, 1.0, R, b, m, False, vf=vf)
    for b in (0.3, 0.0):
        for R in (0.5, 1.0): add(nm('twin_', 1.0, R, b, 0.015), 1.0, R, b, 0.015, False, cold='bodies')
        for vf in (1.3, 1.6):
            for m in (0.0, 0.015): add(nm('twin_', 1.0, 0.5, b, m) + '_v%g' % vf, 1.0, 0.5, b, m, False, cold='bodies', vf=vf)
    return r

def do(name, s):
    import mlx.core as mx, cxc1_core as C, cxc1_run as R
    mx.set_cache_limit(1 << 30)                                   # keep the graphics memory small on a shared machine
    R.RUNS = RUNS3; os.makedirs(RUNS3, exist_ok=True); AP, MAPS = [], []
    of, om = C.Sim._force, C.Sim.maps
    def _force(self):
        self.star = C.deposit(C.corners(self.x[:self.ng], self.shape, self.dx), mx.full((self.ng,), s['mgal']), self.N, self.dx)
        self.rho_c = self.cold_rho(); self.g, self.phi = self.grav.acc(self.rho_c + self.gas.U[:self.N] + self.star); self.cor = C.corners(self.x, self.shape, self.dx); self.ap = C.interp(self.g, self.cor)
    def maps(self):
        c, g, x2 = om(self); c = c + np.array(self.star).reshape(self.shape).sum(2) * self.dx; x = np.array(self.x[:2])[:, :2]; dx = self.dx
        X, Y = np.meshgrid(*[(np.arange(k) + .5 - k / 2) * dx for k in self.shape[:2]], indexing='ij'); px = C.peaks(C.smooth(x2, dx, 0.03), dx); q = {}
        gas = [min(px, key=lambda p: math.hypot(p[0] - g_[0], p[1] - g_[1]))[:2] for g_ in x]
        for sig in (0.0, 0.05, 0.1):                              # mean surface mass inside 100 kpc, each cell weighted by the share of it inside the circle (4 x 4 points)
            t = C.smooth(c + g, dx, sig) if sig else c + g; v = []
            for p in (x[0], x[1], gas[0], gas[1]):
                w = sum((np.hypot(X + a * dx - p[0], Y + b * dx - p[1]) < 0.1) for a in (-.375, -.125, .125, .375) for b in (-.375, -.125, .125, .375)) / 16.0; v.append(float((t * w).sum() / w.sum()))
            q['%d' % (1000 * sig)] = v                            # at galaxy A, galaxy B, gas of A, gas of B, 1e14 Msun per Mpc^2
        AP.append(q); MAPS.append((np.asarray(c + g, np.float32), np.asarray(x2, np.float32), x.astype(np.float32))); return c, g, x2
    C.Sim._force, C.Sim.maps = _force, maps
    try: o = R.run(name, s, verbose=False)
    finally: C.Sim._force, C.Sim.maps = of, om
    assert len(AP) == len(o['rows'])
    for w, q in zip(o['rows'], AP): w['kap'] = q
    json.dump(o, open(os.path.join(RUNS3, name + '.json'), 'w'), indent=0); k = [i for i, w in enumerate(o['rows']) if w['sep'] >= 450]
    if k: np.savez_compressed(os.path.join(RUNS3, name + '.npz'), mass=np.array([MAPS[i][0] for i in k]), xray=np.array([MAPS[i][1] for i in k]), gal=np.array([MAPS[i][2] for i in k]), t=np.array([o['rows'][i]['t'] for i in k]), dx=o['dx'])
    print(line(o), flush=True)

def words(w, sig='50'):
    """one moment: f, its word; chi2 of the mass measure (kinder unit), its word; both together"""
    f = float(np.mean([h['f'] for h in w['halves']])); v = w['kap'][sig]
    c = min(sum((max(0.0, m - (v[i] - v[i + 2]) / u) / e) ** 2 for i, (m, e) in enumerate(KM)) for u in UNIT.values())
    a = 'SHUT' if f >= F5 else 'WINDOW' if f < F3 else 'CANNOT TELL'; b = 'SHUT' if c >= L5 else 'WINDOW' if c < L3 else 'CANNOT TELL'
    return f, a, c, b, max(a, b, key=ORD.index)
D4 = 721.0
def at721(o):
    """amendment A4: values at the first moment after the closest passage at which the galaxies, moving apart, are 721 kpc from each other"""
    q = o['rows']
    for a, b in zip(q, q[1:]):
        if a['sep'] < D4 <= b['sep']:
            u = (D4 - a['sep']) / (b['sep'] - a['sep']); mix = lambda x, y: (1 - u) * x + u * y
            return dict(t=mix(a['t'], b['t']), sep=D4, v=(b['sep'] - a['sep']) / (b['t'] - a['t']) / 1.02271, kap={s: [mix(x, y) for x, y in zip(a['kap'][s], b['kap'][s])] for s in a['kap']},
                        halves=[dict(s=mix(x['s'], y['s']), d=mix(x['d'], y['d']), f=mix(x['f'], y['f'])) for x, y in zip(a['halves'], b['halves'])])
    return None
def read4(o):
    """one run by A4: f over its own window, mass at 721 kpc, the harsher of the two"""
    w = at721(o); r = read(o)
    if not w or not r or min(h['s'] for h in w['halves']) < 100: return None
    f, a, c, b, both = words(w); return dict(w=w, f721=f, wf721=a, c=c, wc=b, fmin=r['fmin'], wf=r['wf'], word=max(r['wf'], b, key=ORD.index), at721=both)
def usable(o): return [w for w in o['rows'] if 500 <= w['sep'] <= 1000 and all(h['s'] >= 100 for h in w['halves'])]
def read(o, sig='50'):
    q = [(words(w, sig), w) for w in usable(o)]
    if not q: return None
    j = min(q, key=lambda z: (ORD.index(z[0][4]), max((z[0][0] - F3) / (F5 - F3), (z[0][2] - L3) / (L5 - L3))))      # kindest moment for both together
    return dict(n=len(q), fmin=min(z[0][0] for z in q), fmed=float(np.median([z[0][0] for z in q])), cmin=min(z[0][2] for z in q), cmed=float(np.median([z[0][2] for z in q])), shf=np.mean([z[0][1] == 'WINDOW' for z in q]), shc=np.mean([z[0][3] == 'WINDOW' for z in q]),
                shb=np.mean([z[0][4] == 'WINDOW' for z in q]), wf=min((z[0][1] for z in q), key=ORD.index), wc=min((z[0][3] for z in q), key=ORD.index), wb=j[0][4], f=j[0][0], c=j[0][2], w=j[1])
def line(o):
    s = o['set']; h = '%-24s n %.1f R %.2f b %4.0f gal %4.1fe12 %-7s' % (o['name'], s['n'], s['R'], 1000 * s['b'], 100 * s['mgal'], s['cold']); r = read(o)
    if not r: return '%s no usable time (largest separation %.0f)' % (h, o['sep_max'])
    v = r['w']['kap']['50']; u = UNIT['3.1e9']
    return '%s | peaks: f %.2f med %.2f %3.0f%% %s | mass: chi2 %.1f med %.0f %3.0f%% %s | both: %s (f %.2f chi2 %.0f, %.0f kpc apart, galaxies %.2f %.2f gas %.2f %.2f) | %d moments, near %.0f, kept %.3f, %.0f s' % (
        h, r['fmin'], r['fmed'], 100 * r['shf'], r['wf'], r['cmin'], r['cmed'], 100 * r['shc'], r['wc'], r['wb'], r['f'], r['c'], r['w']['sep'], v[0] / u, v[1] / u, v[2] / u, v[3] / u, r['n'], o['nearest'], o['mass_kept'], o['seconds'])
def load(): return {f[:-5]: json.load(open(os.path.join(RUNS3, f))) for f in sorted(os.listdir(RUNS3)) if f.endswith('.json')} if os.path.isdir(RUNS3) else {}

if __name__ == '__main__':
    SP = spec(); cmd = sys.argv[1]
    if cmd == 'list': print('\n'.join(SP))
    if cmd == 'do':
        for k in sys.argv[2:]: do(k, dict(SP[k]))
    if cmd == 'grade':
        D = {k: o for k, o in load().items() if o['rows'] and 'kap' in o['rows'][0]}; MUT = 'MUTATE' in sys.argv
        print('measured: f 0.132 +- 0.081 (SHUT from %.2f, WINDOW below %.2f); mass at galaxy minus mass at gas +0.31 +- 0.085 and +0.18 +- 0.078 (chi2 SHUT from %.1f, WINDOW below %.1f)' % (F5, F3, L5, L3))
        print('kap columns in units of 3.1e9 Msun per square kpc; per cent = share of the usable moments that read WINDOW\n')
        for k in SP: print(line(D[k]) if k in D else '%-24s not run' % k)
        tw = {k: read(D[k]) for k in ('twin_n1_R0.5_b300_m0', 'twin_n1_R0.5_b0_m0') if k in D}; okc = len(tw) == 2 and all(r and r['wb'] == 'WINDOW' for r in tw.values())
        print('\ncontrol (bodies that pass through, R = 0.5, both measures at one moment): %s' % ('OK' if okc else 'FAILS: ' + str({k: r and r['wb'] for k, r in tw.items()})))
        W = {}
        for n in (1.0, 1.5, 0.5):
            V = {k: s for k, s in SP.items() if s['vote'] and s['n'] == n}; miss = [k for k in V if k not in D]; Q = [(k, read(D[k])) for k in V if k in D]; Q = [(k, r) for k, r in Q if r]
            if MUT and n == 1.0: Q.append(('twin_n1_R0.5_b300_m0', read(D['twin_n1_R0.5_b300_m0'])))                   # sabotage: a pass-through halo among the clocks
            if not Q: print('n %.1f: nothing to read' % n); W[n] = 'NOT EVALUABLE'; continue
            light = [(k, r) for k, r in Q if SP[k]['mgal'] == 0 and SP[k]['b'] <= 0.3]; pick = lambda key, qs: min((r[key] for _, r in qs), key=ORD.index)
            j = min(Q, key=lambda z: (ORD.index(z[1]['wb']), max((z[1]['f'] - F3) / (F5 - F3), (z[1]['c'] - L3) / (L5 - L3)))); W[n] = pick('wb', Q) if okc and not miss else 'NOT EVALUABLE'
            print('\nn %.1f (%d runs with a reading%s)' % (n, len(Q), ', MISSING ' + ' '.join(miss) if miss else ''))
            if light: print('   as frozen, peaks alone, galaxies without mass:  %s (smallest f %.2f)' % (pick('wf', light), min(r['fmin'] for _, r in light)))
            print('   peaks alone, with heavy galaxies too:           %s (smallest f %.2f)' % (pick('wf', Q), min(r['fmin'] for _, r in Q)))
            print('   mass alone:                                     %s (smallest chi2 %.1f)' % (pick('wc', Q), min(r['cmin'] for _, r in Q)))
            print('   BOTH AT ONE MOMENT:                             %s   kindest %s: f %.2f, chi2 %.1f, %.0f kpc apart' % (W[n], j[0], j[1]['f'], j[1]['c'], j[1]['w']['sep']))
            for sig in ('0', '100'):
                z = min((read(D[k], sig)['wb'] for k, _ in Q), key=ORD.index); print('   check, map smoothed by %3s kpc: %s%s' % (sig, z, '' if z == pick('wb', Q) else '  <- other word: FRAGILE'))
        for k in ('slow_n1_R1_b150_m0',):
            if k in D and read(D[k]): z = read(D[k])['wb']; print('   check, slower start: %s%s' % (z, '' if z == W[1.0] else '  <- other word'))
        print('\n----- amendment A4: mass read once, at 721 kpc and moving apart; galaxies of 0 and 1.5e12 Msun vote -----')
        lab = {'c': 'clock', 'b': 'bodies'}; R4 = {k: read4(D[k]) for k in SP if k in D}
        for k in SP:
            if k in D and SP[k]['n'] == 1.0:
                r = R4[k]; u = UNIT['3.1e9']
                if r: v = r['w']['kap']['50']; print('%-28s %-6s mass chi2 %4.0f %-11s f there %.2f, smallest f %.2f %-11s both %-11s | galaxies %.2f %.2f gas %.2f %.2f, gas offsets %.0f %.0f, %.2f Gyr after, %.0f km/s apart' % (k, SP[k]['cold'], r['c'], r['wc'], r['f721'], r['fmin'], r['wf'], r['word'], v[0] / u, v[1] / u, v[2] / u, v[3] / u, r['w']['halves'][0]['s'], r['w']['halves'][1]['s'], r['w']['t'], r['w']['v']))
                else: w = max(D[k]['rows'], key=lambda q: q['sep']) if D[k]['rows'] else None; print('%-28s %-6s no reading at 721 kpc (largest distance %.0f%s)' % (k, SP[k]['cold'], D[k]['sep_max'], '; there chi2 %.0f, f %.2f' % (words(w)[2], words(w)[0]) if w and all(h['f'] is not None for h in w['halves']) else ''))
        base = lambda k: k.split('_v1.')[0]; V4 = [k for k in R4 if SP[k]['n'] == 1.0 and SP[k]['cold'] == 'clock' and SP[k]['mgal'] in (0.0, 0.015) and SP[k]['b'] <= 0.4 and not k.startswith(('slow', 'wide')) and (SP[k]['vf'] == 1.0 or not R4.get(base(k)))]
        got = [(k, R4[k]) for k in V4 if R4[k]]; T4 = {b: next((R4[k] for k in ('twin_n1_R0.5_%s_m0' % b, 'twin_n1_R0.5_%s_m0_v1.3' % b, 'twin_n1_R0.5_%s_m0_v1.6' % b) if R4.get(k)), None) for b in ('b300', 'b0')}
        ok4 = all(r and r['word'] == 'WINDOW' for r in T4.values()); print('control by A4 (bodies, R = 0.5, first start that reaches 721 kpc): %s %s' % ('OK' if ok4 else 'FAILS', {b: r and (r['word'], round(r['c'], 1), round(r['fmin'], 2)) for b, r in T4.items()}))
        if got: k, r = min(got, key=lambda z: (ORD.index(z[1]['word']), z[1]['c'])); W4 = r['word']; print('n = 1, voting runs with a reading: %d of %d. Kindest %s: %s (mass chi2 %.0f at 721 kpc, smallest f %.2f). Smallest mass chi2 of all: %.0f. With both read at 721 kpc: %s' % (len(got), len(V4), k, W4, r['c'], r['fmin'], min(z['c'] for _, z in got), min((z['at721'] for _, z in got), key=ORD.index)))
        else: W4 = 'NOT EVALUABLE'
        print('n = 1 by A4: %s' % (W4 if ok4 else 'NOT EVALUABLE (the control fails); without the control it would read ' + W4))
        lite = [read(D[k]) for k in D if SP[k]['n'] == 1.0 and SP[k]['cold'] == 'clock' and SP[k]['mgal'] in (0.0, 0.015, 0.03) and SP[k]['b'] <= 0.4 and not k.startswith(('slow', 'wide'))]; lite = [r for r in lite if r]
        print('for comparison, A3\'s window with galaxies up to 3e12 Msun: %s (%d runs, smallest chi2 %.0f, smallest f %.2f)' % (min((r['wb'] for r in lite), key=ORD.index), len(lite), min(r['cmin'] for r in lite), min(r['fmin'] for r in lite)))
        print('\nform B\'s clock (n = 1), both measures, by A3: %s' % W[1.0])
        if MUT: print('MUTATE: reads %s' % W[1.0]); sys.exit(1 if W[1.0] == 'WINDOW' else 0)
