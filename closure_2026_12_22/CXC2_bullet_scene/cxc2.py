"""CXC2: every halo is brought into the Bullet's own scene (galaxies 721 kpc apart, moving apart at 2700 or 4740 km/s) and read once (FROZEN_CRITERIA.md, AMENDMENT_A1.md).
  python3 cxc2.py list | do NAME ... | grade [MUTATE]       one json per case in cases/
Solver: ../CXC1_clocks_cannot_cross/cxc1_core.py, unchanged. Only the start speed is tuned.
MUTATE grades a halo of bodies that pass through as if it were a clock: must read WINDOW, exit 1.
Units inside: Mpc, 1000 km/s, 1e14 Msun. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, 'cases'); sys.path.insert(0, os.path.join(HERE, '..', 'CXC1_clocks_cannot_cross'))
DIST = 0.721; SPEEDS = (2700, 4740); TOL = 0.05; VFMAX = 5.0; ML = (3.5, 2.3); GASLAG = 0.1
KM = ((0.31, 0.085), (0.18, 0.078)); EF = 0.195; UNIT = {'1.83e9': 18.27, '3.1e9': 31.0}; L5, L3 = 34.6, 16.3; M3 = 11.83; GASAT = (0.209, 0.194); ORD = ['WINDOW', 'CANNOT TELL', 'SHUT']
LAW = {'canonical': 1.15, 'alt': 1.18}

def spec():
    r = {}
    r['try_clock'] = dict(kind='clock', n=1.0, R=0.6, b=0.2, v=3500, m=0.01, G=1.0, dx=1.0, cold='clock', fgas=0.17, ml=1.0, vote=False)       # try-outs of the program, not in the list of the page
    r['try_bodies'] = dict(r['try_clock'], kind='twin', cold='bodies')
    def add(kind, n, R, b, v, m, **k):
        s = dict(dict(kind=kind, n=n, R=R, b=b, v=v, m=m, G=1.0, dx=1.0, cold='clock' if kind == 'clock' else 'bodies', fgas=0.17, ml=1.0, vote=kind == 'clock'), **k)
        r[k.get('name') or '%s_n%g_R%g_b%d_v%d_m%g' % (kind, n, R, 1000 * b, v, 100 * m)] = {a: c for a, c in s.items() if a != 'name'}
    for v in SPEEDS:
        for R in (0.5, 1.0, 0.7, 0.35, 1.5):
            for b in (0.3, 0.0, 0.15):
                for m in (0.015, 0.0): add('clock', 1.0, R, b, v, m)
            for b in (0.3, 0.0): add('twin', 1.0, R, b, v, 0.0)
        for R in (0.5, 1.0, 1.5):
            for b in (0.3, 0.0, 0.15): add('clock', 3.0, R, b, v, 0.015)
            for b in (0.3, 0.0): add('twin', 3.0, R, b, v, 0.0)
        for n in (1.5, 0.5, 2.0):
            for R in (0.5, 1.0):
                for b in (0.3, 0.0): add('clock', n, R, b, v, 0.015); add('twin', n, R, b, v, 0.0)
    for v in SPEEDS:                                                # printed, no vote on the control
        for R in (0.5, 1.0):
            for b in (0.3, 0.0): add('twin', 1.0, R, b, v, 0.015)
    for f, g in LAW.items(): add('clock', 1.0, None, None, None, None, name='law_' + f, G=g, vote=False)              # at the kindest n = 1 case
    for k, a in dict(finer=dict(dx=1 / 1.5), heat=dict(cold='clock_heat'), gal3e12=dict(m=0.03), gas12=dict(fgas=0.12), gas22=dict(fgas=0.22), light=dict(ml=0.8)).items(): add('clock', 1.0, None, None, None, a.pop('m', None), name='check_' + k, vote=False, **a)
    for k, a in dict(finer=dict(dx=1 / 1.5), heat=dict(cold='clock_heat'), gal3e12=dict(m=0.03), gas12=dict(fgas=0.12), gas22=dict(fgas=0.22), light=dict(ml=0.8), canonical=dict(G=1.15), alt=dict(G=1.18)).items(): add('clock', 1.0, 0.5, 0.3, 2700, a.pop('m', 0.015), name='r05_' + k, vote=False, **a)      # departure D6: the same checks where the control is good; no vote
    for R in (0.5, 1.0):
        for b in (0.45, 0.6): add('clock', 1.0, R, b, 2700, 0.015, name='wide_R%g_b%d' % (R, 1000 * b), vote=False); add('twin', 1.0, R, b, 2700, 0.0, name='widetwin_R%g_b%d' % (R, 1000 * b), vote=False)      # wider than any published model; no vote
    for n, R, b, v in ((3.0, 0.5, 0.3, 2700), (3.0, 0.5, 0.15, 2700), (3.0, 0.5, 0.0, 2700), (3.0, 0.5, 0.15, 4740), (3.0, 0.5, 0.0, 4740), (2.0, 0.5, 0.0, 2700), (2.0, 0.5, 0.0, 4740)): add('clock', n, R, b, v, 0.015, name='patient_n%g_R%g_b%d_v%d' % (n, R, 1000 * b, v), vote=False, patient=True)      # departure D8
    add('clock', 3.0, 0.5, 0.3, 4740, 0.015, name='n3_finer', vote=False, dx=1 / 1.5)      # departure D9: the one case that passes, on cells 1.5 times finer; no vote
    return r
def cell(s):
    R, n = s['R'], s['n']; d = 0.05 if R >= 1.5 else 0.045 if R >= 1.0 else 0.04 if R >= 0.5 else 0.028      # departure D1: R = 0.35 with as many cells across the halo as R = 0.5
    if 1.5 <= n < 3: d = min(d, 0.03 if R >= 1 else 0.025)
    if n >= 3: d = min(d, max(R / 30.0, 0.025), 0.03) if R < 1.5 else 0.035      # departure D1: 25 kpc for R = 0.5, not 17
    return d * s['dx']

def one(s, vf):
    """one collision; stops when the galaxies, moving apart, have passed the distance of the scene. Returns the two frames round it, or None"""
    import mlx.core as mx, cxc1_core as C
    n, R, b = s['n'], s['R'], s['b']; G = C.G0 * s['G']; dx = cell(s)
    key = (n, R, s['fgas'], s['ml'], s['G'])
    if key not in one.H: one.H[key] = tuple(C.halo_lens(n, R, s['ml'] * m / s['G'], rc, fgas=s['fgas'], G=G) for m, rc in zip(ML, (0.15, 0.10)))      # the light feels the extra pull too, so the mass is lower by it
    A, B = one.H[key]; MA, MB = A['Mc'] + A['Mg'], B['Mc'] + B['Mg']; M = MA + MB; e = max(R, 1.0); dist = 2 * e; d = math.hypot(dist, b); v0 = vf * math.sqrt(2 * G * M / d)
    ha = (A, (-dist * MB / M, -b * MB / M, 0.0), (v0 * MB / M, 0.0, 0.0)); hb = (B, (dist * MA / M, b * MA / M, 0.0), (-v0 * MA / M, 0.0, 0.0))
    half = max(dist * MA / M, dist * MB / M) + e + 0.3; box = (2 * half, 2 * (e + b * max(MA, MB) / M + 0.3), 2 * (e + 0.3))
    of = C.Sim._force
    def _force(self):
        self.star = C.deposit(C.corners(self.x[:self.ng], self.shape, self.dx), mx.full((self.ng,), s['m']), self.N, self.dx)
        self.rho_c = self.cold_rho(); self.g, self.phi = self.grav.acc(self.rho_c + self.gas.U[:self.N] + self.star); self.cor = C.corners(self.x, self.shape, self.dx); self.ap = C.interp(self.g, self.cor)
    C.Sim._force = _force
    try:
        S = C.Sim([ha, hb], box, dx, cold=s['cold'], G=G, npart=600000, nswarm=4); m0, _ = S.totals(); dmin = 9e9; tp = 0; last = None; top = 0
        while S.nstep < 4000 and S.t < 5:
            S.step(); x = np.array(S.x[:2]); v = np.array(S.v[:2]); sep = float(np.linalg.norm(x[1] - x[0])); w = float(np.dot(x[1] - x[0], v[1] - v[0]) / sep)
            if sep < dmin: dmin = sep; tp = S.t; top = 0; vp = float(np.linalg.norm(v[1] - v[0]))
            else: top = max(top, sep)
            if S.t > tp and sep > dmin + 0.05 and dmin < 0.6:
                if sep >= DIST: return dict(S=S, x=x, sep=sep, v=w, near=dmin, t=(S.t - tp) * C.GYR, kept=S.totals()[0] / m0, v0=v0, vp=vp, M=(A['Mc'], B['Mc']), dx=dx)
                if w < 0 and not s.get('patient'): return dict(S=None, top=top, near=dmin, v0=v0)                       # turned round before it got there
                if s.get('patient') and (sep < 0.5 * top or (S.t - tp) * C.GYR > 3): return dict(S=None, top=top, near=dmin, v0=v0)      # departure D8: galaxies may swing back towards their own cores and still get there
        return dict(S=None, top=top, near=dmin, v0=v0)
    finally: C.Sim._force = of
one.H = {}
def look(r, G=1.0):
    """the reading: mass at the galaxies and at their gas peaks, lens peaks, for maps smoothed by 0, 50 and 100 kpc"""
    import cxc1_core as C
    S, x, dx = r['S'], r['x'][:, :2], r['dx']; c, g, x2 = S.maps(); tot = G * (c + g + np.array(S.star).reshape(S.shape).sum(2) * dx)      # the mass that the light sees
    X, Y = np.meshgrid(*[(np.arange(k) + .5 - k / 2) * dx for k in S.shape[:2]], indexing='ij'); px = C.peaks(C.smooth(x2, dx, 0.03), dx); near = lambda P, p: min(P, key=lambda q: math.hypot(q[0] - p[0], q[1] - p[1]))[:2]
    gas = [near(px, p) for p in x]; out = dict(gal=x.tolist(), gas=[list(map(float, p)) for p in gas], s=[float(math.hypot(p[0] - q[0], p[1] - q[1])) for p, q in zip(x, gas)], maps={})
    e = (x[1] - x[0]) / np.linalg.norm(x[1] - x[0]); at = [x[0] + GASAT[0] * e, x[1] - GASAT[1] * e]                      # amendment A1, 5: where the Bullet's gas is
    out['m300'] = [float(tot[np.hypot(X - p[0], Y - p[1]) < 0.3].sum() * dx ** 2) for p in x]
    for sig in (0.0, 0.05, 0.1):
        t = C.smooth(tot, dx, sig) if sig else tot; v = []
        for p in (x[0], x[1], gas[0], gas[1], at[0], at[1]):
            w = sum((np.hypot(X + a * dx - p[0], Y + b * dx - p[1]) < 0.1) for a in (-.375, -.125, .125, .375) for b in (-.375, -.125, .125, .375)) / 16.0; v.append(float((t * w).sum() / w.sum()))
        pl = C.peaks(C.smooth(tot, dx, max(sig, 0.05)), dx); lens = [near(pl, p) for p in x]
        out['maps']['%d' % (1000 * sig)] = dict(k=v, d=[float(math.hypot(p[0] - q[0], p[1] - q[1])) for p, q in zip(x, lens)], npeaks=len(pl))
    out['npeaks_gas'] = len(px); return out, tot, x2
def do(name, s):
    import mlx.core as mx; mx.set_cache_limit(1 << 30); t0 = time.time(); want = s['v'] / 1000.0; tried = []; lo, hi = None, None; vf = (1.0 if want < 3.5 else 1.4) * (2.5 if s['n'] >= 1.5 and s['cold'] != 'bodies' else 1.0); best = None
    if s['R'] and s['R'] < 0.5: vf = 3.2 if s['cold'] != 'bodies' else 2.2        # small halos need a faster start (departure D1)
    near = [o for o in load().values() if o['scene'] and all(o['set'][q] == s[q] for q in ('n', 'R', 'v', 'cold'))]        # first guess: the start speed of a finished neighbour, to save tries
    if near: vf = min(near, key=lambda o: abs(o['set']['b'] - s['b']) + abs(o['set']['m'] - s['m']))['vf']                 # vf: start speed in units of free fall
    for it in range(12):                                          # v^2 at the scene against vf^2: first step with the slope of free fall, then the line through the two nearest tries
        r = one(s, vf); v = r['v'] if r['S'] else -1.0; tried.append((vf, v if r['S'] else -r['top'])); print('   try %d of %s: start x%.2f -> %s, %.0f s' % (it + 1, name, vf, '%.0f km/s' % (1000 * v) if r['S'] else 'turns round at %.0f kpc' % (1000 * r['top']), time.time() - t0), flush=True); vff2 = (r['v0'] / vf) ** 2
        if r['S'] and abs(v / want - 1) <= TOL: best = r; break
        if v < want: lo = vf if lo is None else max(lo, vf)
        else: hi = vf if hi is None else min(hi, vf)
        if lo is not None and lo >= VFMAX: break
        if hi is not None and hi <= 0.23: break                   # departure D5: too fast although it started nearly from rest
        good = sorted((p for p in tried if p[1] > 0), key=lambda p: abs(p[1] - want))[:2]
        if v < 0 and not good: new = 1.35 * vf
        elif len(good) == 1: new = math.sqrt(max(0.05, good[0][0] ** 2 + (want ** 2 - good[0][1] ** 2) / vff2))
        else: (a, va), (b, vb) = good; new = math.sqrt(max(0.05, a * a + (want ** 2 - va ** 2) * (b * b - a * a) / (vb ** 2 - va ** 2))) if abs(vb - va) > 1e-3 else 1.1 * a
        if lo is not None and hi is not None and not lo < new < hi: new = 0.5 * (lo + hi)
        elif lo is not None and hi is None and new <= lo: new = 1.2 * lo
        elif hi is not None and lo is None and new >= hi: new = 0.8 * hi
        vf = min(new, VFMAX)
    o = dict(name=name, set=s, tried=tried, scene=bool(best), cell=1000 * cell(s))
    if best:
        q, tot, x2 = look(best, s['G']); o.update(vf=tried[-1][0], v=1000 * best['v'], sep=1000 * best['sep'], t=best['t'], near=1000 * best['near'], kept=best['kept'], v_start=1000 * best['v0'], v_pass=1000 * best['vp'], M=best['M'], **q); os.makedirs(OUT, exist_ok=True)
        np.savez_compressed(os.path.join(OUT, name + '.npz'), mass=tot.astype(np.float32), xray=x2.astype(np.float32), gal=np.array(q['gal']), gas=np.array(q['gas']), dx=best['dx'])
    o['seconds'] = round(time.time() - t0, 1); os.makedirs(OUT, exist_ok=True); json.dump(o, open(os.path.join(OUT, name + '.json'), 'w'), indent=0); print(line(o), flush=True)

def score(o, sig='50', ef=EF, place=False):
    """chi2 of the four numbers and the word; place: gas read where the Bullet's is, not at the model's gas peaks"""
    if not o['scene'] or min(o['s']) < GASLAG: return None
    q = o['maps'][sig]; k = q['k']; h = 4 if place else 2; s = GASAT if place else o['s']; f = [d / x for d, x in zip(q['d'], s)]
    m = min(sum((max(0.0, a - (k[i] - k[i + h]) / u) / e) ** 2 for i, (a, e) in enumerate(KM)) for u in UNIT.values()); p = sum((x / ef) ** 2 for x in f); c = m + p
    return dict(c=c, mass=m, peaks=p, f=f, word='SHUT' if c >= L5 and m >= M3 else 'WINDOW' if c < L3 and m < M3 else 'CANNOT TELL')
def line(o):
    s = o['set']; h = '%-34s' % o['name']
    if not o['scene']: return '%s NO SCENE (tried %s)' % (h, ' '.join('%.2f:%.2f' % tuple(t) for t in o['tried']))
    r = score(o); k = o['maps']['50']['k']; u = UNIT['3.1e9']
    if not r: return '%s no reading: gas lags only %.0f %.0f kpc' % (h, 1000 * o['s'][0], 1000 * o['s'][1])
    return '%s chi2 %6.1f (mass %5.1f peaks %5.1f) %-11s | f %.2f %.2f | galaxies %.2f %.2f gas %.2f %.2f | gas lags %3.0f %3.0f | lens peaks %d, gas peaks %d | inside 300 kpc %.1f %.1f | %.0f kpc, %.0f km/s, %.2f Gyr after, nearest %.0f at %.0f km/s, start x%.2f%s, kept %.3f, %d tries %.0f s' % (
        h, r['c'], r['mass'], r['peaks'], r['word'], *r['f'], k[0] / u, k[1] / u, k[2] / u, k[3] / u, 1000 * o['s'][0], 1000 * o['s'][1], o['maps']['50']['npeaks'], o['npeaks_gas'], o['m300'][0], o['m300'][1], o['sep'], o['v'], o['t'], o['near'], o['v_pass'], o['vf'], ' (ABOVE 2)' if o['vf'] > 2 else '', o['kept'], len(o['tried']), o['seconds'])
def load(): return {f[:-5]: json.load(open(os.path.join(OUT, f))) for f in sorted(os.listdir(OUT)) if f.endswith('.json')} if os.path.isdir(OUT) else {}
def kindest(D, n):
    v = [(k, score(o)) for k, o in D.items() if o['set']['vote'] and o['set']['n'] == n]; v = [z for z in v if z[1]]; return min(v, key=lambda z: z[1]['c']) if v else None

if __name__ == '__main__':
    SP = spec(); cmd = sys.argv[1]
    if cmd == 'list': print('\n'.join(k for k in SP if len(sys.argv) < 3 or k.startswith(sys.argv[2])))
    if cmd == 'do':
        for k in sys.argv[2:]:
            s = dict(SP[k])
            if s['R'] is None:
                b = load()[kindest(load(), 1.0)[0]]['set']; s.update(R=b['R'], b=b['b'], v=b['v'], m=b['m'] if s['m'] is None else s['m'])
            do(k, s)
    if cmd == 'grade':
        D = load(); MUT = 'MUTATE' in sys.argv; print('scene: galaxies 721 kpc apart, moving apart at 2700 or 4740 km/s. SHUT from %.1f, WINDOW below %.1f (four measured numbers)\n' % (L5, L3))
        for k in SP: print(line(D[k]) if k in D else '%-34s not run' % k)
        for k in [k for k in D if k.startswith('patient_')]:      # departure D8: where the early stop hid a scene, the mended run takes the place of the case
            c = k.replace('patient_', 'clock_') + '_m1.5'
            if D[k]['scene'] and not D[c]['scene']: D[c] = dict(D[k], name=c); print('departure D8: %s has a scene after all; read from %s' % (c, k))
        up = [(k, o) for k, o in D.items() if len([1 for q in o['tried'] if q[1] > 0]) > 1]; down = [k for k, o in up if any(b[1] < a[1] - 0.02 for a, b in zip(sorted(q for q in o['tried'] if q[1] > 0), sorted(q for q in o['tried'] if q[1] > 0)[1:]))]
        print('\nspeed in the scene rises with the start speed: %d of %d cases with two or more tries%s' % (len(up) - len(down), len(up), '; NOT in ' + ' '.join(down) if down else ''))
        W, foot = {}, {}
        for n in (1.0, 3.0, 0.5, 1.5, 2.0):
            C_ = [k for k, s in SP.items() if s['vote'] and s['n'] == n]; miss = [k for k in C_ if k not in D]; read = [k for k in C_ if k in D and score(D[k])]
            tw = lambda R, v: [score(D[k]) if k in D else None for k in ('twin_n%g_R%g_b%d_v%d_m0' % (n, R, b, v) for b in (300, 0))]; Rs = sorted({SP[k]['R'] for k in C_}); good = [R for R in Rs if all(t and t['word'] == 'WINDOW' for t in tw(R, 2700))]
            j = kindest(D, n)
            if MUT and n == 1.0: k = min((k for k in D if k.startswith('twin_n1_') and score(D[k])), key=lambda k: score(D[k])['c']); j = (k, score(D[k]))       # sabotage
            ok = good and not miss and j and 2 * len(read) >= len(C_); pick = lambda ks, **a: min((score(D[k], **a)['word'] for k in ks), key=ORD.index) if ks else 'no case'; w = (j[1]['word'] if MUT and n == 1.0 else pick(read)) if ok else 'NOT EVALUABLE'; W[n] = w
            print('\nn %.1f: %s   control at 2700 km/s %s; %d of %d cases have a reading%s' % (n, w, 'OK at R ' + ' '.join('%g' % g for g in good) if good else 'FAILS', len(read), len(C_), ', MISSING %d' % len(miss) if miss else ''))
            if not j: continue
            slow = [k for k in read if D[k]['vf'] <= 2]; print('   kindest: %s chi2 %.1f (mass %.1f, peaks %.1f)' % (j[0], j[1]['c'], j[1]['mass'], j[1]['peaks'])); print('   without starts above 2 times free fall: %s (%d cases%s); at 2700 km/s only: %s; peak error 0.125: %s' % (pick(slow), len(slow), ', smallest chi2 %.1f' % min(score(D[k])['c'] for k in slow) if slow else '', pick([k for k in read if SP[k]['v'] == 2700]), pick(read, ef=0.125)))
            for R in Rs:
                a = [score(D[k]) for k in read if SP[k]['R'] == R]; b = [t for v in SPEEDS for t in tw(R, v) if t]; g = lambda z, q: '%.0f to %.0f' % (min(x[q] for x in z), max(x[q] for x in z)) if z else 'none'
                print('   R %.2f: clocks chi2 %s, mass part %s | bodies chi2 %s, mass part %s   %s' % (R, g(a, 'c'), g(a, 'mass'), g(b, 'c'), g(b, 'mass'), 'good twin' if R in good else 'twin fails at 2700: too broad or too dense, passing or not'))
            if n == 3.0 and 'n3_finer' in D: z = score(D['n3_finer']); print('   no vote: n3_finer, the R 0.5, b 300, 4740 km/s case on cells 1.5 times finer: %s' % ('no scene' if not z else 'chi2 %.1f (mass %.1f, peaks %.1f) %s, start x%.2f' % (z['c'], z['mass'], z['peaks'], z['word'], D['n3_finer']['vf'])))
            if n == 1.0:
                frag = []
                for f in LAW:
                    q = D.get('law_' + f); q = q if q and all(q['set'][x] == D[j[0]]['set'][x] for x in ('R', 'b', 'v', 'm')) else None; z = score(q) if q else None; foot[f] = w if not z else min((w, z['word']), key=lambda y: ORD.index(y) if y in ORD else -1); print('   %s: with the law\'s pull %s -> %s' % (f, 'chi2 %.1f' % z['c'] if z else 'not run' if not q else 'no scene', foot[f]))
                def row(lab, z): frag.append(lab) if not z or z['word'] != j[1]['word'] else None; print('   check %-34s %s%s' % (lab, 'chi2 %.1f (mass %.1f) %s' % (z['c'], z['mass'], z['word']) if z else 'no scene', '' if z and z['word'] == j[1]['word'] else '  <- FRAGILE'))
                for sig in ('0', '100'): row('map smoothed by %s kpc' % sig, score(D[j[0]], sig))
                row('gas where the Bullet\'s is', score(D[j[0]], place=True))
                for k in SP:
                    if k.startswith('check_'): row(k[6:], score(D[k])) if k in D and all(D[k]['set'][x] == D[j[0]]['set'][x] for x in ('R', 'b', 'v')) else print('   check %s not run at the kindest case' % k[6:])
                print('   all cases with the gas where the Bullet\'s is: %s (smallest chi2 %.1f, smallest mass part %.1f)' % (pick(read, place=True), min(score(D[k], place=True)['c'] for k in read), min(score(D[k], place=True)['mass'] for k in read)))
                for k in SP:
                    if k[:4] in ('r05_', 'wide'): z = score(D[k]) if k in D else None; print('   no vote: %-22s %s' % (k, 'not run' if k not in D else 'no scene' if not z else 'chi2 %.1f (mass %.1f, peaks %.1f) %s' % (z['c'], z['mass'], z['peaks'], z['word'])))
                print('   %s' % ('FRAGILE: ' + ', '.join(frag) if frag else 'not FRAGILE'))
        fam = 'WINDOW' if 'WINDOW' in W.values() else 'NOT EVALUABLE' if 'NOT EVALUABLE' in W.values() else 'SHUT' if set(W.values()) == {'SHUT'} else 'CANNOT TELL'
        print('\nform B\'s clock, n = 1: canonical %s, alt %s\nthe family 0.5 to 3: %s' % (foot.get('canonical', W[1.0]), foot.get('alt', W[1.0]), fam))
        if MUT: print('MUTATE: bodies graded as a clock read %s' % W[1.0]); sys.exit(1 if W[1.0] == 'WINDOW' else 0)
