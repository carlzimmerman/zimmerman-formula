"""HOP4 addendum A: the word per footing by FROZEN_CRITERIA.md section 3, rows, what is printed beside. python3 -B hop4a_grade.py -> hop4a_grade.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, re
H = os.path.dirname(os.path.abspath(__file__)); E = H + '/../../_external_data/hop4'; OUT = []; MS = ('1e10', '1e11', '3e11'); KEYS = [(r, h) for r in ('equal', 'three') for h in ('4', '10')]
def say(s): print(s); OUT.append(s)
def load(s):
    d = {}
    if os.path.exists(E + '/runa_%s.txt' % s):
        for l in open(E + '/runa_%s.txt' % s):
            f, m, r, h, o = l.rstrip('\n').split('|', 4); d[f, m, r, h] = dict(re.findall(r'(\S+?)=(\S+)', o)) if o.startswith('RUN') else None
    return d
def on(x): return bool(x) and x['OK'] == '1'
def line(x): return 'STOP' if not x else '%+.3f at %s' % (float(x['worst']), x['at'])
def show(D, f, m, keys=KEYS):
    v = [D[f, m, r, h] for r, h in keys if (f, m, r, h) in D]; n = sum(on(x) for x in v)
    if v: say('  %-5s %d of %d on the law; worst by collision (%s): %s' % (m, n, len(v), ', '.join('%s %s' % (r, h) for r, h in keys if (f, m, r, h) in D), '; '.join(map(line, v))))
    for x in v:
        if x: say('        at R/2 %s, at R %s; lesser mark at the end %s, by half billion years %s; books %s; free %s; joins %s (at rest %s); overdrawn/paid %.4f; left the grid %s' % (x['half'], x['edge'], x['lesser'], x['hist'], x['stray'], x['free'], x['joins'], x['rested'], float(x['overdrawn']) / max(float(x['paid']), 1), x['out']))
    return n, len(v)
V, C = load('vote'), load('control'); chk = H + '/hop4a_check.out'; known = os.path.exists(chk) and 'ALL PASS' in open(chk).read()
for f in ('canonical', 'alt'):
    say('== %s: OWH2\'s rule ==' % f); n = {m: show(V, f, m) for m in MS}; say('== %s: control, the law on record ==' % f); c = {m: show(C, f, m) for m in MS}
    blind = [m for m in MS if c[m] != (4, 4)]; full = all(n[m][1] == 4 and c[m][1] == 4 for m in MS); bad = [m for m in MS if m not in blind and n[m][0] < 4]; good = [m for m in MS if m not in blind and n[m][0] == 4]
    w = 'not all run yet' if not full else 'NO WORD, a known answer fails' if not known else 'NO WORD, the control fails at ' + ', '.join(blind) if len(blind) > 1 else 'IT DOES NOT (%s)' % ', '.join(bad) if len(bad) > 1 else 'ALL BUT ONE (%s)' % bad[0] if len(bad) == 1 else 'A REAL COLLISION MAKES THEM ONE'
    say('  THE WORD, %s: %s%s%s' % (f, w, '; no word at ' + blind[0] if full and len(blind) == 1 else '', '; by a hair less at ' + ', '.join(m for m in bad if n[m][0] == 3) if full and any(n[m][0] == 3 for m in bad) else ''))
for s, name in (('nogo', 'SABOTAGE, nobody may go over'), ('a_stream', 'row (a), moves against its own stream'), ('b_whole', 'row (b), moves against the whole'), ('c_twelfth', 'row (c), line of rest a twelfth'), ('c_third', 'row (c), a third'), ('d_rest', 'row (d), let go from rest'), ('d_rest_control', 'the law on record, let go from rest (D28)'), ('d_1000', 'beside, 0.88 of the speed (D29)'), ('d_500', 'beside, 0.75 of the speed (D29)'), ('e_fine', 'row (e), grid twice as fine'), ('f_seed', 'row (f), another seed'), ('f_seed_control', 'the law on record, another seed (D28)'), ('g_twice', 'row (g), twice the charges'), ('cold', 'beside, no warmth at the start'), ('alone', "beside, HOP3's law: who goes over pays alone")):
    D = load(s)
    for f in ('canonical', 'alt'):
        if any(k[0] == f for k in D): say('%s, %s' % (name, f)); show(D, f, '1e11')
for s in ('more', 'more_control'):
    D = load(s)
    for f in ('canonical', 'alt'):
        if any(k[0] == f for k in D): say('beside, %s, histories 1 and 7, %s' % ('the rule' if s == 'more' else 'the control', f)); show(D, f, '1e11', [('equal', '1'), ('equal', '7')])
say('HOP4; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); open(H + '/hop4a_grade.out', 'w').write('\n'.join(OUT) + '\n')
