# SWD1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""SWD1: every number, from the stored outputs alone (FROZEN_CRITERIA.md says what is read and which word it makes).
   python3 -B grade.py          everything
   python3 -B grade.py table    the one table of RESULT.md
   python3 -B grade.py parts    from the moments kept every half billion years: stars and halo each around their own middle, and how far the halo is drawn out
A run that was stopped by the clock has no result file; then its log is read (single outputs every half billion years), and the line says so."""
import os, re, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(HERE, '..', '..', '_external_data', 'swd1', 'runs')
SIX = ['ursa_minor_1', 'tucana_2', 'bootes_1', 'fornax_1', 'draco_1', 'segue_1']; LO, HI, SPEED = -.035, .045, .05
def load(n):
    f = os.path.join(R, n + '.json'); f = f if os.path.exists(f) else os.path.join(R, n + '_N5000.json')      # segue_1 with 5,000 cold bits, if the clock asked for it
    return json.loads(open(f).read().replace(' nan', ' NaN')) if os.path.exists(f) else fromlog(n)
def fromlog(n):
    """a run without a result file: masses in its log are given against its start; the start is the same for both runs of a pair, and is taken from the one that ended (if none did, it is set to one: only their ratio is used)"""
    f = os.path.join(R, n + '.log'); p = n.split('_d'); pair = ('ord' if n.startswith('ord') else 'calm') + '_way1_' + p[0].split('_way')[1][2:] + '_d' + p[1][0] + '_%s.json'
    if not os.path.exists(f): return None
    j = [os.path.join(R, pair % w) for w in ('alone', 'host')]; j = [z for z in j if os.path.exists(z)]; a = json.loads(open(j[0]).read().replace(' nan', ' NaN'))['out'][0]['all'] if j else [1.] * 5; out = []; num = lambda k, l: float(re.search(r'(?:^|[ |])' + re.escape(k) + r' *([-+]?[0-9.]+)', l).group(1))
    for l in open(f):
        if not l.startswith('t ') or ' dens ' not in l or 'points' not in l: continue
        out.append(dict(t=num('t', l), R=num('R', l), all=[a[i] * 10 ** num(k, l) for i, k in enumerate(['in', '3Rh', 'edge', 'Rh', '2edge'])], sig=num('star speed', l), share=[num('G', l), num('C', l), num('X', l)], noway=num('noway', l), dens=num('dens', l), allmid=num('all', l), letgo=int(num('let go', l)), sigcold=num('cold', l)))
    import runs as Q; ri = [float(z[3:]) for m, q in Q.queue() + [z for z in Q.first()] if m == n for z in q if z.startswith('ri=')]
    return dict(out=out, ord=int(n.startswith('ord')), rmin=min(z['R'] for z in out), ri=ri[0] if ri else 0, sec=0, log=True) if out else None
def name(kind, sat, where, big=4, w=5, d=1, way=1, extra=''): return '_'.join([kind, 'way%d' % way, sat, 'R%g' % big, 'w%g' % w, 'd%d' % d, where] + ([extra] if extra else []))
def last(o, t): return [z for z in o['out'] if t - .45 < z['t'] < t + .05]      # five outputs up to t; t = 5 but for a run that was cut
def compare(h, a, t_=None):
    """host over alone: three masses (dex), star speeds; then the host run by itself"""
    if not h or not a: return None
    five = lambda o: last(o, t_ or min(h['out'][-1]['t'], a['out'][-1]['t']))
    m = lambda o, k: np.mean([z['all'][k] for z in five(o)]); s = lambda o: np.mean([z['sig'] for z in five(o)]); c = 2 if h['ord'] else 0
    t = lambda o: np.array([z['all'][0] for z in five(o)])
    return dict(in43=np.log10(m(h, 0) / m(a, 0)), in3=np.log10(m(h, 1) / m(a, 1)), edge=np.log10(m(h, 2) / m(a, 2)), sig=s(h) / s(a), share=np.mean([z['share'][c] for z in five(h)]), noway=max(z['noway'] for z in h['out']), letgo=h['out'][-1]['letgo'],
                dens=max(z['dens'] for z in h['out']), allmid=max(z['allmid'] for z in h['out']), rmin=h['rmin'], ri=h['ri'], log=h.get('log', False) or a.get('log', False), noise=np.hypot(t(h).std() / t(h).mean(), t(a).std() / t(a).mean()) / np.sqrt(5) / np.log(10), t=min(h['out'][-1]['t'], a['out'][-1]['t']), sec=h['sec'] + a['sec'])
def bytime(h, a):
    """host over alone inside 4/3 Rh, five outputs at a time, over all times: least and most; the same for the star speeds"""
    if not h or not a or h.get('log') or a.get('log') or len(h['out']) != len(a['out']): return None
    f = lambda o, g: np.convolve([g(z) for z in o['out']], np.ones(5) / 5, 'valid'); m = np.log10(f(h, lambda z: z['all'][0]) / f(a, lambda z: z['all'][0])); s = f(h, lambda z: z['sig']) / f(a, lambda z: z['sig']); return m.min(), m.max(), s.min(), s.max()
def inside(c): return LO <= c['in43'] <= HI and abs(c['sig'] - 1) <= SPEED and c['dens'] <= 1
def line(lab, c, note=''):
    if c['t'] < 4.95: note += ' to %.1f billion years only' % c['t'] + (', single outputs of the log' if c['log'] else '')
    print('| %s | %+.3f | %+.3f | %+.3f | %.3f | %.4f | %.4f | %d | %.2f | %.2f | %.2f of %.2f | %s |' % (lab, c['in43'], c['in3'], c['edge'], c['sig'], c['share'], c['noway'], c['letgo'], c['dens'], c['allmid'], c['rmin'], c['ri'], note))
def head(t): print('\n%s\n\n| | inside 4/3 Rh, dex | inside 3 Rh | inside the edge | star speeds, host over alone | share %s | largest share without a way | let go | densest place, farthest, Rh | middle of all mass, farthest, Rh | nearest, kpc | |\n|---|---|---|---|---|---|---|---|---|---|---|---|' % (t, 'calm' if 'ordinary' not in t.lower() else 'kept (all bits)'))
def known(draws=(1, 2)):
    print('\nKNOWN ANSWER K2, lone runs: inside 4/3 Rh, last five outputs over the first five (dex, 0.02 allowed); farthest densest place (Rh, 0.25 allowed); star speeds last five over first; cold bits km/s at the start and at the end'); bad = []
    for d in draws:
        for big, w in ((4, 5), (4, 10), (3, 5)):
            for s in SIX:
                a = load(name('calm', s, 'alone', big, w, d))
                if not a or a.get('log'): continue
                o = a['out']; m = lambda q: np.mean([z['all'][0] for z in q]); x = np.log10(m(o[-5:]) / m(o[:5])); de = max(z['dens'] for z in o); all_ = [np.log10(z['all'][0] / m(o[:5])) for z in o]; ok = abs(x) <= .02 and de <= .25; bad += [] if ok else [name('calm', s, 'alone', big, w, d)]
                print('  %-13s Rh to %g, edge %2g Rh, draw %d: %+.4f (single outputs %+.3f to %+.3f)  densest %.2f  star speeds %.3f  cold bits %.2f to %.2f  let go %d  %s' % (s, big, w, d, x, min(all_), max(all_), de, np.mean([z['sig'] for z in o[-5:]]) / o[0]['sig'], o[0]['sigcold'], o[-1]['sigcold'], o[-1]['letgo'], 'met' if ok else 'MISSED'))
    return bad
def main():
    res = {}; bt = {}; bad = known()
    for d in (1, 2):
        for kind, t in (('calm', 'The law, rule 8 on, draw %d' % d), ('ord', 'The same as an ORDINARY halo (gravity only), draw %d' % d)):
            rows = []
            for s in SIX:
                c = compare(load(name(kind, s, 'host', d=d)), load(name(kind, s, 'alone', d=d)))
                if c: rows.append((s, c)); res[kind, s, d] = c; bt[kind, s, d] = bytime(load(name(kind, s, 'host', d=d)), load(name(kind, s, 'alone', d=d)))
            for s in ('ursa_minor_1', 'bootes_1'):
                c = compare(load(name(kind, s, 'host', w=10, d=d)), load(name(kind, s, 'alone', w=10, d=d)))
                if c: rows.append((s + ', halo 10 Rh', c)); res[kind, s + ' wide', d] = c; bt[kind, s + ' wide', d] = bytime(load(name(kind, s, 'host', w=10, d=d)), load(name(kind, s, 'alone', w=10, d=d)))
            if rows:
                head(t)
                for s, c in rows: line(s, c, ('inside' if inside(c) else 'OUTSIDE') + ', noise %.3f' % c['noise'])
    print('\nAt any time (means over five outputs in a row), host over alone inside 4/3 Rh, dex, and star speeds: ' + '; '.join('%s %s, draw %d: %+.3f to %+.3f, %.3f to %.3f' % ('law,' if k == 'calm' else 'ordinary,', s, d, *v) for (k, s, d), v in bt.items() if v))
    a = load(name('calm', 'ursa_minor_1', 'alone')); rows = []; marks = {}
    for lab, n, al in (('sabotage: push shared with the host', name('sab3', 'ursa_minor_1', 'host'), a), ('tearing: inner radius a quarter', name('tear', 'ursa_minor_1', 'host'), a), ('tearing, ORDINARY halo', name('ord', 'ursa_minor_1', 'host', extra='tear'), load(name('ord', 'ursa_minor_1', 'alone')))):
        c = compare(load(n), al)
        if c: rows.append((lab, c)); marks[lab.split(':')[0]] = c
    if rows:
        head('Sabotage and tearing, ursa_minor_1, draw 1')
        for s, c in rows: line(s, c)
    sb, te = marks.get('sabotage'), marks.get('tearing'); ms = sb and (sb['dens'] > 1 or abs(sb['in43']) > .1); mt = te and (te['in43'] < -.035 or te['edge'] < -.05)
    print('\nMARKS: sabotage %s; tearing %s' % ('leaves one' if ms else 'none' if sb else 'not run', 'leaves one' if mt else 'none' if te else 'not run'))
    rows = []
    for s, w in (('ursa_minor_1', 5), ('ursa_minor_1', 10), ('bootes_1', 10)):
        c = compare(load(name('calm', s, 'host', w=w, way=0)), load(name('calm', s, 'alone', w=w)))
        if c:
            rows.append(('%s, edge %g Rh' % (s, w), c)); q = lambda way: np.frombuffer(open(os.path.join(R, name('calm', s, 'host', w=w, way=way) + '.json.snap005'), 'rb').read()[64:], np.float32).reshape(-1, 7)[:, :3].astype(float)
            try: z = np.sqrt(((q(0) - q(1)) ** 2).sum(1)); print('\nRule 8 off against on, %s, edge %g Rh, the same bits after half a billion years: half of them within %.2g kpc, 99 in 100 within %.2g, all within %.2g (enlarged lengths)' % (s, w, np.median(z), np.percentile(z, 99), z.max()))
            except FileNotFoundError: pass
    if rows:
        head('Rule 8 off, draw 1 (the lone run is the one with rule 8 on: alone nothing is let go)')
        for s, c in rows: line(s, c, 'inside' if inside(c) else 'OUTSIDE')
    c3 = compare(load(name('calm', 'ursa_minor_1', 'host', big=3)), load(name('calm', 'ursa_minor_1', 'alone', big=3))); c4 = compare(load(name('calm', 'ursa_minor_1', 'host')), a, c3['t'] if c3 else None)
    if c3 and c4: head('Two enlargements, ursa_minor_1, draw 1'); line('Rh to 4 kpc', c4, 'outputs up to %.1f billion years' % c3['t']); line('Rh to 3 kpc', c3); print('\nK6: %+.4f dex apart (0.02 allowed), star speeds %+.4f (0.02 allowed): %s' % (c3['in43'] - c4['in43'], c3['sig'] - c4['sig'], 'met' if abs(c3['in43'] - c4['in43']) <= .02 and abs(c3['sig'] - c4['sig']) <= .02 else 'MISSED'))
    print('\nK3, nearest point of the stars\' middle against the asked radius, ordinary runs: ' + ', '.join('%s %+.2f per cent' % (s, 100 * (res['ord', s, 1]['rmin'] / res['ord', s, 1]['ri'] - 1)) for s in SIX if ('ord', s, 1) in res))
    for kind in ('calm', 'ord'):
        out = []; miss = []
        for s in SIX:
            cs = [res[kind, s, d] for d in (1, 2) if (kind, s, d) in res]
            if not cs: miss.append(s); continue
            m = dict(in43=np.mean([c['in43'] for c in cs]), sig=np.mean([c['sig'] for c in cs]), dens=max(c['dens'] for c in cs)); out.append((s, inside(m), m, len({inside(c) for c in cs}) > 1))
        print('\n%s: ' % ('WORD, the law' if kind == 'calm' else 'ordinary halo') + ('all that ran are inside' if all(o[1] for o in out) else 'outside: ' + ', '.join(o[0] for o in out if not o[1])) + ('; not run: ' + ', '.join(miss) if miss else '') + ('; different in the two draws: ' + ', '.join(o[0] for o in out if o[3]) if any(o[3] for o in out) else ''))
        for s, i, m, _ in out: print('   %-13s %+.3f dex, star speeds %.3f, densest place %.2f Rh, draws %d  %s' % (s, m['in43'], m['sig'], m['dens'], sum((kind, s, d) in res for d in (1, 2)), 'inside' if i else 'OUTSIDE'))
    print('\nKnown answer K2 missed by: ' + (', '.join(bad) or 'none'))
    left = [l.split()[0] for l in os.popen('python3 -B %s list' % os.path.join(HERE, 'runs.py')).read().splitlines() if l and not os.path.exists(os.path.join(R, l.split()[0] + '.json'))]
    print('\nNot there (cut off or still running): ' + (', '.join(left) or 'none'))
def table():
    """the one table of RESULT.md: the law beside the ordinary halo"""
    import bodies as B; h = B.host()
    def tide(s, w):
        q = B.profile(s, 1., w); o = q['o']; e = w * o['Rh']; return 2 * np.interp(o['near'], h['r'], h['M']) * e ** 3 / o['near'] ** 3 / (np.interp(e, q['r'], q['ms']) + q['tot'])
    print('| satellite, draw | tide over own pull at the edge | inside 4/3 Rh, dex | inside 3 Rh, dex | inside the edge, dex | star speeds, host over alone | share calm | let go | densest place, farthest, Rh | ordinary halo: inside 4/3 Rh, dex | inside the edge, dex | star speeds | densest place, Rh |\n|---|---|---|---|---|---|---|---|---|---|---|---|---|')
    def row(lab, t, c, o):       # o False: no such run was planned
        lab += ' (to %.1f billion years%s)' % (c['t'], ', from the log' if c['log'] else '') if c and c['t'] < 4.95 else ''; no = lambda z, n: ['not run' if z is None else '-'] + [''] * (n - 1)
        x = ['%+.3f' % c['in43'], '%+.3f' % c['in3'], '%+.3f' % c['edge'], '%.3f' % c['sig'], '%.4f' % c['share'], '%d' % c['letgo'], '%.2f' % c['dens']] if c else no(c, 7); y = ['%+.3f' % o['in43'], '%+.3f' % o['edge'], '%.3f' % o['sig'], '%.2f' % o['dens']] if o else no(o, 4)
        print('| ' + ' | '.join([lab, '%.2f' % t] + x + y) + ' |')
    P = lambda k, s, d=1, w=5, big=4, way=1, x='', al=None: compare(load(name(k, s, 'host', big, w, d, way, x)), load(name(al or k, s, 'alone', big, w, d)))      # alone nothing is let go: one lone run for rule 8 on and off
    for s in SIX:
        for d in (1, 2):
            c, o = P('calm', s, d), P('ord', s, d)
            if d == 1 or c: row('%s, %d' % (s, d), tide(s, 5), c, o)
    for s in ('ursa_minor_1', 'bootes_1'): row(s + ', halo twice as wide, 1', tide(s, 10), P('calm', s, w=10), P('ord', s, w=10))
    u = 'ursa_minor_1'; row('ursa_minor_1, sabotage (push shared with the host), 1', tide(u, 5), P('sab3', u, al='calm'), False); row('ursa_minor_1, tearing (nearest 11.75 kpc), 1', tide(u, 5) * 64 * np.interp(11.75, h['r'], h['M']) / np.interp(47, h['r'], h['M']), P('tear', u, al='calm'), P('ord', u, x='tear'))
    row('ursa_minor_1, rule 8 off, 1', tide(u, 5), P('calm', u, way=0), False) if P('calm', u, way=0) else None
    for s in ('ursa_minor_1', 'bootes_1'): row(s + ', twice as wide, rule 8 off, 1', tide(s, 10), P('calm', s, w=10, way=0), False) if P('calm', s, w=10, way=0) else None
    row('ursa_minor_1, enlarged to Rh = 3 kpc, 1', tide(u, 5), P('calm', u, big=3), False) if P('calm', u, big=3) else None
def parts():
    """stars and cold bits each around their own middle (found by shrinking balls); shape: shortest over longest axis of all cold bits and of the outermost fifth"""
    import glob, runs as Q
    def mid(q):
        m = np.median(q[:, :3], 0)
        for b in (60, 40, 30, 20, 15, 10, 7, 5, 4):
            for _ in range(15): k = ((q[:, :3] - m) ** 2).sum(1) < b * b; m = q[k, :3].mean(0) if k.sum() > 20 else m
        return m
    def axes(x): x = x - x.mean(0); e = np.linalg.eigvalsh(x.T @ x / len(x)); return np.sqrt(e[0] / e[2])
    for n in [m for m, _ in Q.queue()] + [name('calm', 'segue_1', w) for w in ('alone', 'host')]:
        fs = sorted(glob.glob(os.path.join(R, n + '.json.snap*'))) or sorted(glob.glob(os.path.join(R, n + '_N5000.json.snap*')))
        if not fs: continue
        big, w = float(n.split('_R')[1].split('_')[0]), float(n.split('_w')[2 if n.count('_w') > 1 else 1].split('_')[0]); o = load(n); print(n)
        for f in fs:
            t = int(f[-3:]) / 10; a = np.frombuffer(open(f, 'rb').read()[64:], np.float32).reshape(-1, 7).astype(float); s, c = a[:8000], a[8000:]; ms, mc = mid(s), mid(c); rs, rc = [np.sqrt(((q[:, :3] - m) ** 2).sum(1)) for q, m in ((s, ms), (c, mc))]; z = [q for q in o['out'] if abs(q['t'] - t) < .02] if o else []
            print('   %.1f billion years%s: half the stars within %.2f Rh of their middle, %.3f of them beyond the edge; cold bits within the edge of the halo\'s own middle %.4f; stars to halo %.2f Rh; shape of the halo %.3f, outermost fifth %.3f' % (t, ', %.0f kpc out' % z[0]['R'] if z and 'alone' not in n else '', np.median(rs) / big, (rs > w * big).mean(), (rc < 1.01 * w * big).mean(), np.linalg.norm(ms - mc) / big, axes(c[:, :3]), axes(c[rc > np.percentile(rc, 80), :3])))
if __name__ == '__main__':
    import sys; table() if sys.argv[1:] == ['table'] else parts() if sys.argv[1:] == ['parts'] else main()
