"""CLB1's word (FROZEN_CRITERIA.md section 3, books by HOP4's D18 to D20). python3 -B clb1_grade.py -> clb1_grade.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, re, sys
from clb1_build import E, H
from clb1_run import read, SETS
from clb1_build import HAL
OUT = []; KEYS = [(r, h) for r in ('equal', 'three') for h in (4, 10)]; MS = ('1e10', '1e11', '3e11')
def say(s): print(s); OUT.append(s)
def early(p):
    """share of the calm charge broken at the last time the books are inside 3 per cent"""
    t = open(p).read(); d, _ = read(p); L = re.findall(r't (\S+) middles.*?stray (\S+) joins.*?broken (\d+)', t); big = max(abs(float(x[1])) for x in L); e = big / max(abs(float(d['stray'])), 1e-9); q = [x for x in L if abs(float(x[1])) / e <= .03][-1]; return float(q[0]), float(d['free']) * float(q[2]) / max(float(L[-1][2]), 1)
V = {tuple(l.split('|')[:4]): dict(re.findall(r'(\S+?)=(\S+)', l.split('|', 4)[4])) for l in open(HAL + '/runa_vote.txt')}
def judge(s, k):
    why = ''; d = V[k[0], k[1], k[2], str(k[3])]
    if d['broken'] == '0': return d['OK'] == '1', '%+.3f at %s kpc, HOP4\'s run (no meeting at w_b)' % (float(d['worst']), d['at']), None
    for x in (s, s + '_finer', s + '_finest'):
        p = '%s/%s/%s_%s_%s_%d.txt' % (E, x, *k)
        if not os.path.exists(p): break
        d, _ = read(p)
        if not d: why += 'under way; '; break
        w = '%+.3f at %s kpc, %.1f per cent broken' % (float(d['worst']), d['at'], 100 * float(d['free']))
        if abs(float(d['stray'])) <= .03: return d['OK'] == '1', why + w + ', books %.3f' % abs(float(d['stray'])), d
        t, b = early(p); why += 'books %.3f (%s; %.0f per cent broken at %.2f billion years while they were good); ' % (abs(float(d['stray'])), w, 100 * b, t)
        if b > .1: return False, why, d
    return None, why or 'not run', None
known = 'ALL PASS' in (open(H + '/clb1_check.out').read().replace('NOT ALL PASS', '') if os.path.exists(H + '/clb1_check.out') else '')
for law, sh, sl in (("6'' (addendum A): two halos never break each other", 'own', 'own_light'), ("6' (the page): settled charge does not break", 'heavy', 'light')):
  say('#### ' + law)
  for f in ('canonical', 'alt'):
    say('== %s ==' % f); res = {}
    for m in MS:
        j = [judge(sh if m == '3e11' else sl, (f, m, r, h)) for r, h in KEYS]; res[m] = [x[0] for x in j]; say('  %-5s %d of 4%s' % (m, res[m].count(True), ', %d without a reading' % res[m].count(None) if None in res[m] else ''))
        for (r, h), x in zip(KEYS, j): say('        %-5s history %-2d %s: %s%s' % (r, h, {True: 'ON ', False: 'OFF', None: '-- '}[x[0]], x[1], '; settled bits spared %s, broken in meetings %s' % (x[2]['spared'], x[2]['broken']) if x[2] else ''))
    bad = [m for m in MS if False in res[m]]; blind = [m for m in MS if None in res[m] and m not in bad]
    w = 'NO WORD' if not known or len(blind) > 1 else 'THEY DO NOT (%s)' % ', '.join(bad) if len(bad) > 1 else 'ALL BUT ONE (%s)' % bad[0] if bad else 'NO WORD (%s open)' % blind[0] if blind else 'THE TWO REPAIRS HOLD TOGETHER'
    say('  THE WORD, %s: %s; at 3e11 Msun %d of 4 against 1 of 4 without the second repair' % (f, w, res['3e11'].count(True)))
for f in ('canonical', 'alt'):
    for s, t in (('ceiling', 'nothing ever breaks'), ('row_half', 'line for breaking at half the flat speed'), ('own_seed', "6'', another seed")):
        j = [judge(s, (f, '3e11', r, h)) for r, h in KEYS]
        if any(x[1] != 'not run' for x in j): say('beside, %s, 3e11, %s: %d of 4, %d open' % (f, t, [x[0] for x in j].count(True), [x[0] for x in j].count(None))); [say('        %-5s history %-2d %s: %s' % (r, h, {True: 'ON ', False: 'OFF', None: '-- '}[x[0]], x[1])) for (r, h), x in zip(KEYS, j)]
say('CLB1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); open(H + '/clb1_grade.out', 'w').write('\n'.join(OUT) + '\n')
