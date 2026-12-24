"""GWP18B: the word per footing, its rows, the place, and what is left of the trend. python3 -B word.py -> word.out
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from model import *; LG = []
def P(s=''): print(s, flush=True); LG.append(s)
A, B, C = (json.load(open(os.path.join(HERE, 'read_%s.json' % x))) for x in 'ABC'); X = json.load(open(os.path.join(HERE, 'read_more.json'))) if os.path.exists(os.path.join(HERE, 'read_more.json')) else {}
assert all('ALL PASS' in open(os.path.join(HERE, 'known_%s.out' % x)).read() for x in ('discs', 'light')) and 'FAIL' not in open(os.path.join(HERE, 'read_A.out')).read() + open(os.path.join(HERE, 'read_B.out')).read(), 'NOT EVALUABLE'
tab = lambda d, k='z': np.array([[d['%g,%g' % (e, l)][k] for l in LAM] for e in ETA])
def tabs(ft, v): return [tab(A['all|%s|%s' % (ft, v)]), tab(B[ft + '|' + v]), tab(C[ft + '|' + v], 'zs'), tab(C[ft + '|' + v], 'zh')], [tab(A['%s|%s|%s' % (h, ft, v)]) for h in ('low', 'high')]
BASE = dict(canonical=(-.0625, -.0448), alt=(-.0646, -.0508)); num = lambda z: ' '.join('%+.2f' % x for x in z); OUT = {}
def tell(n, w): P('   %-36s %s; least lam at any eta %s; nearest allowed point eta %.2f lam %.2f: errors A, B, shape, height %s, so the line would have to be %.2f' % (n, w['word'], 'none' if w['least'] is None else '%.2f' % w['least'], *w['at'], num(w['z']), w['worst']))
for ft in FT:
    Z, D = tabs(ft, ''); w = word(Z, D); P('\n[%s]' % ft); tell('as frozen', w); b = w['best']; P('   %s point with the smallest sum of squares: eta %.2f, lam %.2f, errors %s; halves of A below and above 10^10.25: %s; window of eta that pass at any lam %s' % ('passing' if w['least'] is not None else 'no point passes;', b['eta'], b['lam'], num(b['z']), num(b['D']), w['window'])); ch = []
    for v in list(VAR)[1:]: x = word(*tabs(ft, v)); tell(v, x); ch += [v + ' (' + x['word'] + ')'] * (x['word'] != w['word'])
    x = word(Z, D, .67); tell('ceiling 0.67', x); ch += ['ceiling 0.67 (' + x['word'] + ')'] * (x['word'] != w['word'])
    P('   THE WORD [%s]: %s%s' % (ft, w['word'], ' [FRAGILE: %s]' % '; '.join(ch) if ch else ', no row changes it')); OUT[ft] = dict(word=w, fragile=ch)
    P('   errors from zero at lam 0 and 0.47: A | B | light shape | light height | A below | A above 10^10.25 || slope of A, of B, and the share of the law\'s own trend that is left')
    for e in ETA: i = ETA.index(e); q = [tab(A['all|%s|' % ft], 'beta')[i], tab(B[ft + '|'], 'b')[i]]; P('      eta %-4g' % e + ' | '.join('%+.2f %+.2f' % (z[i][0], z[i][3]) for z in Z + D) + ' || A %+.4f %+.4f, left %.0f and %.0f per cent; B %+.4f %+.4f, left %.0f and %.0f per cent' % (q[0][0], q[0][3], *(100 * q[0][k] / BASE[ft][0] for k in (0, 3)), q[1][0], q[1][3], *(100 * q[1][k] / BASE[ft][1] for k in (0, 3))))
    P('   AFTER THE FACT, no vote')
    for n, T in (('without B', [Z[0]] + Z[2:]), ('without A', Z[1:]), ('without the height of the light', Z[:3]), ('discs alone', Z[:2]), ('light alone', Z[2:])): tell(n, word(T))
    for lim in (1.5, 1.75, 2.25, 2.5, 3.): tell('line at %g errors' % lim, word(Z, D, lim=lim))
    f = [fine(z) for z in Z]; mx = np.abs(f).max(0); P('   least line that lets a point through, by ceiling: ' + ', '.join('%g: %.2f' % (c, mx[:, FL <= c + 1e-9].min()) for c in LAM))
    for k in [k for k in X if k.startswith(ft + '|')]: T = [np.array(q) for q in X[k]]; tell(k.split('|')[1], word(T))
json.dump(OUT, open(os.path.join(HERE, 'word.json'), 'w'), indent=1, default=float); P('GWP18B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); open(os.path.join(HERE, 'word.out'), 'w').write('\n'.join(LG) + '\n')
