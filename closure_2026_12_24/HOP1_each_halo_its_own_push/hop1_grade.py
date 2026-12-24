"""HOP1: the word per footing by FROZEN_CRITERIA.md section 5, rows and tables. python3 -B hop1_grade.py -> hop1_grade.out. Information only; adopts nothing"""
import json, os, re
H = os.path.dirname(os.path.abspath(__file__)); E = H + '/../../_external_data/hop1'; L = []; MS, FT = ('1e9', '1e10', '1e11', '3e11'), ('canonical', 'alt')
def say(s): print(s); L.append(s)
def gal(tag):
    R = {}
    if os.path.exists(E + '/gal_%s.txt' % tag):
        for s in open(E + '/gal_%s.txt' % tag):
            t, f, m, i, o = s.rstrip('\n').split('|'); R.setdefault((f, m), {})[int(i)] = dict(re.findall(r'(\S+?)=(\S+)', o)) if o.startswith('RUN') else None
    return R
on = lambda d: bool(d) and d['OK'] == '1'
def sat(f, n):
    p = E + '/sat_%s_%s.jsonl' % (f, n); return {json.loads(l)['name']: json.loads(l) for l in open(p)} if os.path.exists(p) else {}
def out(f): return sorted({n for k in (1, 2) for n, x in sat(f, 'empty%d' % k).items() if x['broken']})   # DEPARTURES D8: falls apart with nothing around it, so the program cannot judge it
def sword(q, f):
    if len(q) < 26: return 'NOT RUN'
    b = [n for n in q if q[n]['broken'] and n not in out(f)]; n = len(b); return 'BREAK' if n >= 5 and n >= (26 - len(out(f))) / 4 else 'STRAIN' if n >= 2 else 'ALLOW'
def gword(bad): return 'GALAXIES HOLD' if not bad else 'ALL BUT ONE (%s Msun)' % bad[0] if len(bad) == 1 else 'GALAXIES FAIL (%s)' % ', '.join(bad)
def word(bad, s): return 'NOT EVALUABLE YET' if s == 'NOT RUN' else 'NO REPAIR' if s == 'BREAK' or len(bad) > 1 else 'REPAIRS THEM, BUT GALAXIES PAY (%s Msun)' % bad[0] if bad else 'EACH HALO ITS OWN PUSH REPAIRS THE SATELLITES'
V = {**gal('vote'), **gal('small')}; W = {}; sg = lambda d, k: '%+.3f' % float(d[k])
for f in FT:
    say('== %s ==' % f); bad = []
    for m in MS:
        v = V.get((f, m), {}); a, c = sum(on(d) for d in v.values()), sum(on(v.get(i)) for i in range(6)); ok = a >= 10 and c >= 5; bad += [] if ok else [m]; g = [d for d in v.values() if d]
        if not g: continue
        w = max(g, key=lambda d: abs(float(d['worst'])))
        say('  %-5s Msun: %d of %d on the law, %d of 6 at X 20: %s; worst %s dex at %s kpc of R %s; at R by history: %s; strangers inside R over ordinary matter, middle %.2f, most %.2f' % (m, a, len(v), c, 'holds' if ok else 'DOES NOT HOLD', sg(w, 'worst'), w['at'], w['R'], ' '.join(sg(v[i], 'edge') if v.get(i) else 'STOP' if i in v else '-' for i in range(12)), sorted(float(d['loose']) for d in g)[len(g) // 2], max(float(d['loose']) for d in g)))
        say('        at R/2: ' + ' '.join(sg(v[i], 'half') if v.get(i) else '-' for i in range(12)))
    q = sat(f, 'main'); s = sword(q, f); say('  control, nothing around them: %d and %d of 26 run, fall apart by themselves and are left out: %s' % (len(sat(f, 'empty1')), len(sat(f, 'empty2')), ', '.join(out(f)) or 'none')); W[f] = (bad, s); say('  satellites: %d of 26 run, broken %d: SATELLITES %s; %s' % (len(q), sum(x['broken'] for x in q.values()), s, ', '.join(n for n in q if q[n]['broken'])))
    for n, x in sorted(q.items(), key=lambda t: t[1].get('over', 0)):
        if 'size' in x: say('    %-17s size %.2f, spread %.2f of the start, own charge left %.2f, gone over %.2f, met %.1f in %.2f Gyr %s' % (n, x['size'], x['sig'] / x['start'], x['own'], x['over'], x['met'], x['gyr'], 'BROKEN' if x['broken'] else ''))
    say('  THE WORD, %s: %s; %s' % (f, gword(bad), 'SATELLITES ' + s)); say('  -> ' + word(bad, s))
SUB = (1, 2, 4, 5, 7, 8, 10, 11)
for tag, name in (('all', '(a) all strangers'), ('quarter', '(b) a quarter strangers'), ('alone', '(c) strangers pay alone'), ('seed2', '(d) another seed'), ('fine', '(e) twice the shells'), ('half', 'beside: half the warmth each, pays alone'), ('x60', 'beside: X 60'), ('none', 'beside: no strangers')):
    R = gal(tag)
    for f in FT:
        P = []; bad = list(x for x in W[f][0] if x not in ('1e11', '3e11')); full = True
        for m in ('1e11', '3e11'):
            v = R.get((f, m), {}); n = sum(on(d) for d in v.values()); full &= len(v) >= 8; bad += [] if n >= 7 else [m]; P.append('%s: %d of %d (at R %s)' % (m, n, len(v), ' '.join(sg(v[i], 'edge') if v[i] else 'STOP' for i in sorted(v))))
        if any(R.get((f, m)) for m in ('1e11', '3e11')): w = word(bad, W[f][1]); say('row %-42s %-9s %s%s' % (name, f, '; '.join(P), '' if name[0] != '(' else '  (not all run)' if not full else '  -> %s%s' % (w, '  <- TURNS' if w != word(*W[f]) else '')))
for n, name in (('f_Mb8', '(f) Galaxy 8e10'), ('g_half', '(g) half the size at the start'), ('h_light', "(h) the theory's own body"), ('i_K333', '(i) K 333'), ('main2000', 'beside: 2,000 charges'), ('fine', 'beside: more charges, half the step'), ('keep', 'beside: inside its own push none goes over'), ('poorhost', "beside: the host's charge has no purse")):
    for f in FT:
        q = sat(f, n)
        if q: s = sword(q, f); w = word(W[f][0], s); say('row %-42s %-9s %d of 26 run, broken %d: %s%s' % (name, f, len(q), sum(x['broken'] for x in q.values()), s, '' if name[0] != '(' else '  <- TURNS' if len(q) == 26 and w != word(*W[f]) else ''))
say('HOP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); open(H + '/hop1_grade.out', 'w').write('\n'.join(L) + '\n')
