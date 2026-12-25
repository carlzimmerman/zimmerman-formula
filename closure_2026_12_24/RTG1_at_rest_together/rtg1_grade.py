"""RTG1: known answers and word (FROZEN_CRITERIA.md sections 3 and 4). python3 -B rtg1_grade.py -> rtg1_grade.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import re, subprocess
from rtg1_build import halo, E, H, HAL
from rtg1_run import SETS, A0, path, read
OUT = []; known = True; KEYS = [(r, h) for r in ('equal', 'three') for h in (4, 10)]; MS = ('1e10', '1e11', '3e11')
def say(s): print(s); OUT.append(s)
def know(g, s):
    global known
    known &= bool(g); say(('PASS ' if g else 'FAIL ') + s)
def last(s, j):
    """the first run with good books; the last there is if none"""
    d = None
    for k in range(3):
        x = read(path(s, j, k))
        if x: d = x
        if x and abs(float(x['stray'])) <= .03: return x, True
    return d, False
def since(d, T):
    """from which billion years on every reading (one each) is inside the line"""
    q = [abs(float(x.split('@')[0])) for x in d.get('reads', '').split(',') if '@' in x]; n = len(q)
    while n and q[n - 1] <= .1: n -= 1
    return n + 1 if n < len(q) else None
def judge(s, j):
    d, good = last(s, j)
    if not d: return None, 'not run', None
    if not good: return None, 'books %.3f, no reading' % abs(float(d['stray'])), d
    t = since(d, 0); return d['OK'] == '1', '%+.3f at %s kpc; left behind %.2f per cent, broken %.2f; by rule 4\' %s of %s; on the law for good %s; warmth %s' % (float(d['worst']), d['at'], 100 * float(d['lesser']), 100 * float(d['free']), d['together'], d['joins'], 'after %d' % t if t else 'never', d['warmth']), d
def old(name):
    return {tuple(l.split('|')[:4]): l.rstrip('\n').split('|', 4)[4] for l in open(HAL + '/runa_%s.txt' % name)}
R0 = old('d_rest'); j = SETS['known'][0][0]; d = read(path('known', j)); know(d and d['line'] == R0[j[0], j[1], j[2], str(j[3])], '(1) both changes off, %s %s %s history %d, gentle: HOP4\'s line comes back %s' % (*j, 'in every digit' if d and d['line'] == R0[j[0], j[1], j[2], str(j[3])] else 'DIFFERENT or not run'))
for f in A0:
    for v in (86, 0):
        for rd in (1, 2):
            o = subprocess.run([E + '/rtg1', A0[f], 'm1=3e10', 'm2=3e10', 'f1=' + halo(f, '5e10', 1), 'f2=' + halo(f, '5e10', 1), 'join=1', 'read=%d' % rd, 'boxv=%d' % v, 'test=11'], capture_output=True, text=True).stdout; n, a, b, p = [float(x) for x in re.search(r': (\d+) of 4 go over; warmth (\S+) to (\S+), price paid (\S+)', o).groups()]
            know(n == (0 if v else 3) and abs(a - b - p) < 1e-9, '(2) box, %s, halos moving at %d km/s against each other, reading %d: %d of 4 go over, warmth lost %.9f, price %.9f' % (f, v, rd, n, a - b, p))
for f in A0: d = read(path('nogo', (f, '1e11', 'equal', 4))); know(d and d['OK'] == '0', '(3) SABOTAGE, nobody may go over, %s: %s' % (f, 'worst %s at %s kpc: %s' % (d['worst'], d['at'], 'refused' if d['OK'] == '0' else 'ON THE LAW') if d else 'not run'))
say('KNOWN ANSWERS: ' + ('ALL PASS' if known else 'NOT ALL PASS')); hc = {n: old(n) for n in ('control', 'd_rest_control')}; T = {True: 'ON ', False: 'OFF', None: '-- '}
for f in ('canonical', 'alt'):
    say('== %s ==' % f); res = {}
    for m in MS:
        A = {'fast': [judge('fast3' if m == '3e11' else 'fast', (f, m, r, h)) for r, h in KEYS], 'gentle': [judge('gentle3' if m == '3e11' else 'gentle', (f, m, r, h)) for r, h in KEYS]}
        cf = sum('OK=1' in hc['control'][f, m, r, str(h)] for r, h in KEYS); cg = sum('OK=1' in hc['d_rest_control'][f, m, r, str(h)] for r, h in KEYS) if m == '1e11' else sum(judge('control3' if m == '3e11' else 'control', (f, m, r, h))[0] is True for r, h in KEYS)
        v = [x[0] for k in A for x in A[k]]; res[m] = 'open' if cf < 4 or cg < 4 or (None in v and False not in v) else 'off' if False in v else 'holds'
        say('  %-5s %s: fast %d of 4, gentle %d of 4%s; control fast %d, gentle %d of 4' % (m, res[m].upper(), [x[0] for x in A['fast']].count(True), [x[0] for x in A['gentle']].count(True), ', %d without a reading' % v.count(None) if None in v else '', cf, cg))
        for k in A:
            for (r, h), x in zip(KEYS, A[k]): say('        %-6s %-5s history %-2d %s: %s' % (k, r, h, T[x[0]], x[1]))
    off = [m for m in MS if res[m] == 'off']; op = [m for m in MS if res[m] == 'open']
    rows = []
    for n in sorted(s for s in SETS if s.startswith('row_')):
        x = [judge(n, (f, '1e11', 'equal', h)) for h in (4, 10)]; rows.append((n, [y[0] for y in x])); say('  row %-24s %s' % (n[4:], ' | '.join('history %d %s: %s' % (h, T[y[0]], y[1]) for h, y in zip((4, 10), x))))
    def pair(n): return [v for q, vs in rows if q.startswith('row_' + n) for v in vs]
    frag = [n for n in ('stream', 'third', 'half_place', 'twice_place', 'seed') if False in pair(n)] if res['1e11'] == 'holds' else []
    w = 'NO WORD' if not known or len(op) > 1 else 'IT DOES NOT (%s)' % ', '.join(off) if len(off) > 1 else 'ALL BUT ONE (%s)' % off[0] if off else 'NO WORD (%s open)' % op[0] if op else 'ONE HALO, FAST AND GENTLE'
    say('  THE WORD, %s: %s%s' % (f, w, '; FRAGILE at 1e11 (%s)' % ', '.join(frag) if frag else ''))
say('RTG1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); open(H + '/rtg1_grade.out', 'w').write('\n'.join(OUT) + '\n')
