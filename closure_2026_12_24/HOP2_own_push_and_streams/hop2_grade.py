"""HOP2: the word per footing by FROZEN_CRITERIA.md section 3, the rows, what is printed beside. python3 -B hop2_grade.py -> hop2_grade.out. Information only; adopts nothing"""
import os, re
H = os.path.dirname(os.path.abspath(__file__)); D = H + '/../../_external_data'; L = []; MS, FT, HI = ('1e9', '1e10', '1e11', '3e11'), ('canonical', 'alt'), (1, 2, 4, 5, 7, 8, 10, 11)
def say(s): print(s); L.append(s)
def gal(tag, lane='hop2'):
    R = {}; p = D + '/%s/gal_%s.txt' % (lane, tag)
    for s in open(p) if os.path.exists(p) else ():
        t, f, m, i, o = s.rstrip('\n').split('|')
        if int(i) in HI: R.setdefault((f, m), {})[int(i)] = dict(re.findall(r'(\S+?)=(\S+)', o)) if o.startswith('RUN') else None
    return R
on = lambda d: bool(d) and d['OK'] == '1'; e = lambda d, k: '%+.3f' % float(d[k]) if d else 'STOP'
def word(bad): return 'NOT EVALUABLE' if bad is None else 'GALAXIES HOLD' if not bad else 'ALL BUT ONE (%s Msun)' % bad[0] if len(bad) == 1 else 'GALAXIES FAIL (%s)' % ', '.join(bad)
V, O = gal('vote'), gal('vote', 'hop1'); W = {}; known = os.path.exists(H + '/hop2_check.out') and 'ALL PASS' in open(H + '/hop2_check.out').read()
for f in FT:
    say('== %s ==' % f); bad, full = [], known
    for m in MS:
        v = V.get((f, m), {}); w = O.get((f, m), {}); full &= len(v) == 8; n = sum(on(d) for d in v.values()); bad += [] if n >= 7 else [m]; g = [d for d in v.values() if d]
        if not g: say('  %-5s Msun: not run' % m); continue
        x = max(g, key=lambda d: abs(float(d['worst']))); mid = lambda k: sorted(float(d[k]) for d in g)[len(g) // 2]
        say('  %-5s Msun: %d of %d on the law: %s; worst %s dex at %s kpc of R %s; at R %s; at R/2 %s' % (m, n, len(v), 'holds' if n >= 7 else 'not all run yet' if len(v) < 8 else 'DOES NOT HOLD', e(x, 'worst'), x['at'], x['R'], ' '.join(e(v[i], 'edge') for i in sorted(v)), ' '.join(e(v[i], 'half') for i in sorted(v))))
        say('        strangers over ordinary matter, middle run: inside R %.3f, R/2 %.3f, R/10 %.4f. HOP1 without the clause, beside: %d of %d on the law; at R %s' % (mid('loose'), mid('looseh'), mid('loosec'), sum(on(d) for d in w.values()), len(w), ' '.join(e(w[i], 'edge') for i in sorted(w))))
    W[f] = bad if full else None; say('  THE WORD, %s: %s' % (f, word(W[f])))
for tag, name in (('all', '(a) all strangers'), ('quarter', '(b) a quarter strangers'), ('twelfth', '(c) at rest below a twelfth'), ('third', '(d) at rest below a third'), ('seed2', '(e) another seed'), ('none', 'beside: no strangers'), ('both0', 'beside, D2: spreading shells may meet')):
    R = gal(tag)
    for f in FT:
        P = []; bad = [m for m in W[f] or () if m not in ('1e11', '3e11')]; full = True
        for m in ('1e11', '3e11'): v = R.get((f, m), {}); n = sum(on(d) for d in v.values()); full &= len(v) == 8; bad += [] if n >= 7 else [m]; P.append('%s: %d of %d (at R %s)' % (m, n, len(v), ' '.join(e(v[i], 'edge') for i in sorted(v))))
        if any(R.get((f, m)) for m in ('1e11', '3e11')): say('row %-30s %-9s %s%s' % (name, f, '; '.join(P), '' if name[0] != '(' else '  (not all run)' if not full or W[f] is None else '  -> %s%s' % (word(bad), '  <- TURNS' if word(bad) != word(W[f]) else '')))
say('HOP2; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); open(H + '/hop2_grade.out', 'w').write('\n'.join(L) + '\n')
