"""SZE2: known answers and word (FROZEN_CRITERIA.md sections 3 and 4). python3 -B sze2_grade.py -> sze2_grade.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import json, os, re, subprocess, sys
from sze2_build import halo, E, H, HAL
from sze2_run import SETS, A0, path, read, good as ok_
from sze2_knots import look
sys.path.insert(0, H + '/../RTG1_at_rest_together'); import rtg1_run as R1
OUT = []; known = True; KEYS = [(r, h) for r in ('equal', 'three') for h in (4, 10)]; MS = ('1e10', '1e11', '3e11'); T = {True: 'ON ', False: 'OFF', None: '-- '}
def say(s): print(s); OUT.append(s)
def know(g, s):
    global known
    known &= bool(g); say(('PASS ' if g else 'FAIL ') + s)
def last(pt, rd, s, j):
    d = None
    for k in range(4 if rd is read else 3):   # D11: this lane has four tries, RTG1 three
        x = rd(pt(s, j, k))
        if x: d = x
        if x and (ok_(x, k) if 'pays' in x else abs(float(x['stray'])) <= .03): return x, True
    return d, False
KN = {}
def knot(s, j):
    """D12: the look for knots in the places of the fall that counts; None: no places kept yet"""
    if (s, j) not in KN:
        K = [k for k in range(4) if read(path(s, j, k)) and ok_(read(path(s, j, k)), k)]; KN[s, j] = look(path(s, j, K[0]), float(A0[j[0]][3:])) if K else None
    return KN[s, j]
def judge(s, j):
    d, good = last(path, read, s, j)
    if not d: return None, 'not run'
    if not good: return None, 'books %.3f, heat paid %.3f, no reading' % (abs(float(d['stray'])), d['pays'])
    q = [abs(float(x.split('@')[0])) for x in d['reads'].split(',') if '@' in x]; n = len(q)
    while n and q[n - 1] <= .1: n -= 1
    return d['OK'] == '1', '%+.3f at %s kpc; left behind %.2f per cent, broken %.2f; %s of %s went at rest; breakings not paid for %s; on the law for good %s; books %+.3f, heat paid %.3f' % (float(d['worst']), d['at'], 100 * float(d['lesser']), 100 * float(d['free']), d['rested'], d['joins'], d['held'], 'after %d' % (n + 1) if n < len(q) else 'never', float(d['stray']), d['pays'])
def old(name): return {tuple(l.split('|')[:4]): l.rstrip('\n').split('|', 4)[4] for l in open(HAL + '/runa_%s.txt' % name)}
def ctrl(kind, f, m, r, h):
    if kind == 'fast': return 'OK=1' in old('control')[f, m, r, str(h)]
    if m == '1e11': return 'OK=1' in old('d_rest_control')[f, m, r, str(h)]
    d, good = last(R1.path, R1.read, 'control', (f, m, r, h)) if m == '1e10' else last(path, read, 'control3', (f, m, r, h)); return None if not d or not good else d['OK'] == '1'
j = SETS['known'][0][0]; d = read(path('known', j)); R0 = old('d_rest'); same = bool(d) and d['line'] == R0[j[0], j[1], j[2], str(j[3])]; know(same, '(1) the rule off, %s %s %s history %d, gentle: HOP4\'s line comes back %s' % (*j, 'in every digit' if same else 'DIFFERENT or not run'))
def box(f, x): return subprocess.run([E + '/sze2', A0[f], 'm1=3e10', 'm2=3e10', 'f1=' + halo(f, '5e10', 1), 'f2=' + halo(f, '5e10', 1)] + x, capture_output=True, text=True).stdout
for f in A0:
    for v, y, w in ((0, .999, 10), (0, 1.001, 0), (86, .5, 0)):
        o = box(f, ['test=12', 'boxv=%d' % v, 'boxy=%g' % y]); n, b, a, k = [float(q) for q in re.search(r': (\d+) of 10 go to the greater halo, (\d+) of 30 the other way; warmth over .*? push\) (\S+); books (\S+) of', o).groups()]; know(n == w and b == 0 and abs(a - 1) < 1e-9 and abs(k) < 1e-9, '(2) box, %s, %d km/s, the push takes %.3f of the gain: %d of 10 go, %d the other way; warmth over energy set free %.9f' % (f, v, y, n, b, a))
for v, w in ((1700, 0), (1720, 1)): o = box('canonical', ['test=13', 'boxv=%d' % v, 'boxn=1.2e12']); q, n, b, k = [float(x) for x in re.search(r'from (\S+) km/s on: (\d+) broke, (\d+) held; books off by (\S+) of', o).groups()]; know((n > 0 and b == 0) == bool(w) and k < 1e-12, '(3) box, canonical, calm mass 1.2e12 Msun, pairs at %d km/s (can pay from %.0f on): %d break, %d cannot pay; books off by %.0e' % (v, q, n, b, k))
for f in A0: d = read(path('zero', (f, '1e11', 'equal', 4))); know(d and d['OK'] == '0', '(4) SABOTAGE, alpha 0, %s: %s' % (f, 'worst %s at %s kpc: %s' % (d['worst'], d['at'], 'refused' if d['OK'] == '0' else 'ON THE LAW') if d else 'not run'))
RES = {}
say('KNOWN ANSWERS: ' + ('ALL PASS' if known else 'NOT ALL PASS')); RANK = ('IT DOES NOT', 'NO WORD', 'ALL BUT ONE', 'ONE HALO')
def holds(v): on, off, no = v.count(True), v.count(False), v.count(None); return 'off' if off > 1 else 'holds' if on + off >= 6 and no == 0 or (on + off >= 6 and off + no <= 1) else 'open'
def words(res):
    off = [m for m in MS if res[m] == 'off']; op = [m for m in MS if res[m] == 'open']
    return 'NO WORD' if not known or len(op) > 1 else 'IT DOES NOT (%s)' % ', '.join(off) if len(off) > 1 else 'ALL BUT ONE (%s)' % off[0] if off and not op else 'NO WORD (%s open)' % op[0] if op else 'ONE HALO, FAST AND GENTLE'
for f in A0:
    say('== %s ==' % f); res, res2, gone, blank = {}, {}, [], []
    for m in MS:
        A = [(k, r, h, *judge('%s_%s' % (k, m), (f, m, r, h)), ctrl(k, f, m, r, h)) for k in ('fast', 'gentle') for r, h in KEYS]; v = [x[3] if x[5] else None for x in A]; on, off, no = v.count(True), v.count(False), v.count(None); res[m] = holds(v)
        say('  %-5s %s: %d on, %d off, %d without a reading (by the stricter line, 8 of 8: %s)' % (m, res[m].upper(), on, off, no, 'holds' if on == 8 else 'does not' if off else 'open')); w2 = []
        for (k, r, h, g, tx, c), y in zip(A, v):
            q = knot('%s_%s' % (k, m), (f, m, r, h)) if g is not None else None; bad = bool(q and q['forbidden']); w2.append(None if bad else y); gone += ['%s %s %s %d' % (m, k, r, h)] * (bad and y is not None); blank += ['%s %s %s %d' % (m, k, r, h)] * (g is not None and q is None)
            say('        %-6s %-5s history %-2d %s: %s%s%s' % (k, r, h, T[g], tx, '; charge in knots %.3f, strongest %.1f a0%s' % (q['share'], q['top'], ' KNOTS' if bad else '') if q else '', '' if c else '; CONTROL %s' % ('MISSES, no reading' if c is False else 'not run')))
        res2[m] = holds(w2)
    frag = []
    for n in ('alpha1.5', 'alpha6', 'stream', 'seed'):
        x = [(k, h, *judge('row_%s_%s' % (n, k), (f, '1e11', 'equal', h))) for k in ('gentle', 'fast') for h in (4, 10)]; say('  row %-9s %s' % (n, ' | '.join('%s %d %s: %s' % (k, h, T[g], tx.split(';')[0]) for k, h, g, tx in x))); bad = [y[2] for y in x].count(False); frag += [n] * (bad > 1 and res['1e11'] == 'holds')
    say('  beside, 3e11 Msun at 0.7 of the fast speed: ' + ' | '.join('history %d %s: %s' % (h, T[y[0]], y[1]) for h in (4, 10) for y in [judge('real_3e11', (f, '3e11', 'equal', h))]))
    w, w2 = words(res), words(res2); rank = lambda x: [i for i, r in enumerate(RANK) if x.startswith(r)][0]; low = w if rank(w) <= rank(w2) else w2; RES[f] = low; fr = '; FRAGILE at 1e11 (%s)' % ', '.join(frag) if frag else ''
    say('  by the letter of the page, %s: %s%s' % (f, w, fr)); say('  with knots counted (D12): %s; readings taken away: %s%s' % (w2, ', '.join(gone) or 'none', '; NO PLACES YET for ' + ', '.join(blank) if blank else ''))
    say('  THE WORD, %s, the weaker of the two: %s%s' % (f, low, fr))
say('SZE2; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); open(H + '/sze2_grade.out', 'w').write('\n'.join(OUT) + '\n')
