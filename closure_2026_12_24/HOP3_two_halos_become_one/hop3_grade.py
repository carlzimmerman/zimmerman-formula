"""HOP3: the word per footing by FROZEN_CRITERIA.md section 3, the rows, what is printed beside. python3 -B hop3_grade.py -> hop3_grade.out. Information only; adopts nothing"""
import os, re
H = os.path.dirname(os.path.abspath(__file__)); D = H + '/../../_external_data'; L = []; MS, FT, HI = ('1e9', '1e10', '1e11', '3e11'), ('canonical', 'alt'), (1, 2, 4, 5, 7, 8, 10, 11)
def say(s): print(s); L.append(s)
def gal(tag, lane='hop3'):
    R = {}; p = D + '/%s/gal_%s.txt' % (lane, tag)
    for s in open(p) if os.path.exists(p) else ():
        t, f, m, i, o = s.rstrip('\n').split('|')
        if int(i) in HI: R.setdefault((f, m), {})[int(i)] = dict(re.findall(r'(\S+?)=(\S+)', o)) if o.startswith('RUN') else None
    return R
on = lambda d: bool(d) and d['OK'] == '1'; e = lambda d, k: '%+.3f' % float(d[k]) if d else 'STOP'
def word(bad): return 'NOT EVALUABLE' if bad is None else 'THE TWO BECOME ONE' if not bad else 'ALL BUT ONE (%s Msun)' % bad[0] if len(bad) == 1 else 'THEY DO NOT (%s)' % ', '.join(bad)
V, O = gal('vote'), gal('none', 'hop2'); W = {}; known = os.path.exists(H + '/hop3_check.out') and 'ALL PASS' in open(H + '/hop3_check.out').read()
def show(f, m, v):
    g = [d for d in v.values() if d]; n = sum(on(d) for d in v.values()); x = max(g, key=lambda d: abs(float(d['worst']))) if g else None; mid = lambda k: sorted(float(d[k]) for d in g)[len(g) // 2]
    say('  %-5s Msun: %d of %d on the law%s: %s' % (m, n, len(v), ', %d did not end' % sum(d is None for d in v.values()) if None in v.values() else '', 'holds' if n >= 7 else 'not all run yet' if len(v) < 8 else 'DOES NOT HOLD') + ('; worst %s dex at %s kpc of R %s; at R %s; at R/2 %s; at 2 kpc %s' % (e(x, 'worst'), x['at'], x['R'], ' '.join(e(v[i], 'edge') for i in sorted(v)), ' '.join(e(v[i], 'half') for i in sorted(v)), ' '.join('%+.3f' % float(v[i]['lm'].split(',')[0]) if v[i] else 'STOP' for i in sorted(v))) if g else ''))
    if g: say('        lesser mark over ordinary matter, middle run: inside R %.3f, R/2 %.3f, R/10 %.4f; share of the calm charge inside R by billion years, history %d: %s' % (mid('minor'), mid('minorh'), mid('minorc'), min(i for i in v if v[i]), v[min(i for i in v if v[i])]['mhist']))
    return n
for f in FT:
    say('== %s ==' % f); bad, full = [], known
    for m in MS: v = V.get((f, m), {}); full &= len(v) == 8; bad += [] if v and show(f, m, v) >= 7 else [m]
    W[f] = bad if full else None; say('  THE WORD, %s: %s' % (f, word(W[f])))
for vt, ct, head, lead in (('kick', 'kick1', 'addendum A, the merger brings its energy', 'WITH THE ENERGY OF A MERGER '), ('own', 'own1', "addendum B, OWH1's rule with that energy", "UNDER OWH1'S RULE ")):
    KV, C = gal(vt), gal(ct)
    if not KV: continue
    for f in FT:
        say('== %s, %s ==' % (head, f)); n = {m: show(f, m, KV[f, m]) for m in MS if (f, m) in KV}; full = all(len(KV.get((f, m), {})) == 8 for m in MS); ck = [sum(on(d) for d in C.get((f, m), {}).values()) for m in ('1e10', '1e11')]; cf = all(len(C.get((f, m), {})) == 8 for m in ('1e10', '1e11')); bad = [m for m in MS if n.get(m, 0) < 7]
        say('  control %d and %d of 8 on the law; THE WORD OF THE ADDENDUM, %s: %s' % (ck[0], ck[1], f, 'not all run yet' if not ((full or (vt == 'own' and all(len(KV.get((f, m), {})) == 8 and n.get(m, 0) < 7 for m in ('1e10', '1e11')))) and cf) else 'NO WORD, the control fails' if min(ck) < 7 else lead + word([m for m in bad if (f, m) in KV])))
for tag, name in (('quarter', '(a) one to three'), ('late', '(b) merger at 10 Gyr'), ('seed2', '(c) another seed'), ('mixed', '(d) mixed from the beginning'), ('rub', 'beside: without the clause'), ('kickhalf', 'addendum A, half the kick'), ('kick2', 'addendum A, twice the 0.29 part'), ('kick1', 'addendum A, CONTROL: kick, one mark'), ('own2', 'addendum B, row a: moving charge touches across'), ('ownq', 'addendum B, row b: one to three'), ('own0', 'addendum B, no kick, beside'), ('own1', 'addendum B, CONTROL: kick, one mark'), ('ownnj', 'addendum B, SABOTAGE: joining off'), ('help', 'beside, D6: the partner helps to pay'), ('helprub', 'beside, D6: the same without the clause')):
    R = gal(tag)
    for f in FT:
        P = []; bad = [m for m in W[f] or () if m not in ('1e10', '1e11')]; full = True
        for m in ('1e10', '1e11'): v = R.get((f, m), {}); n = sum(on(d) for d in v.values()); full &= len(v) == 8; bad += [] if n >= 7 else [m]; P.append('%s: %d of %d (at R %s)' % (m, n, len(v), ' '.join(e(v[i], 'edge') for i in sorted(v))))
        if any(R.get((f, m)) for m in ('1e10', '1e11')): say('row %-30s %-9s %s%s' % (name, f, '; '.join(P), '' if name[0] != '(' else '  (not all run)' if not full or W[f] is None else '  -> %s%s' % (word(bad), '  <- TURNS' if word(bad) != word(W[f]) else '')))
say('HOP3; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); open(H + '/hop3_grade.out', 'w').write('\n'.join(L) + '\n')
