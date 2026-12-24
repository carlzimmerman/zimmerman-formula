"""HOP4 addendum A, the final word: the vote by the page, with D18 and D19 for falls whose books stray by more than 3 per cent. python3 -B hop4a_final.py -> hop4a_final.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, re
H = os.path.dirname(os.path.abspath(__file__)); E = H + '/../../_external_data/hop4'; OUT = []; MS = ('1e10', '1e11', '3e11'); KEYS = [(r, h) for r in ('equal', 'three') for h in ('4', '10')]
def say(s): print(s); OUT.append(s)
fields = lambda o: dict(re.findall(r'(\S+?)=(\S+)', o))
def load(s): return {tuple(l.split('|')[:4]): fields(l.split('|', 4)[4]) for l in open(E + '/runa_%s.txt' % s)}
def held(t):
    """share of the calm charge broken at the last time the books are inside 3 per cent"""
    d = fields([l for l in t.split('\n') if l.startswith('RUN')][0]); L = re.findall(r't (\S+) middles.*?stray (\S+) joins.*?broken (\d+)', t); e = max(abs(float(x[1])) for x in L) / abs(float(d['stray'])); q = [x for x in L if abs(float(x[1])) / e <= .03][-1]
    return float(q[0]), float(d['free']) * float(q[2]) / max(float(L[-1][2]), 1)
def judge(k, d):
    """on (True), off (False) or None: no reading; and why"""
    if abs(float(d['stray'])) <= .03: return d['OK'] == '1', '%+.3f at %s kpc' % (float(d['worst']), d['at'])
    why = 'books %.3f; ' % abs(float(d['stray'])); names = {q: '%s/again_%s_%s_%s_%s_%s.txt' % (E, *k, q) for q in ('half', 'quarter')}; got = {q: open(p).read() for q, p in names.items() if os.path.exists(p) and 'RUN' in open(p).read()}
    if 'half' in got:
        g = fields([l for l in got['half'].split('\n') if l.startswith('RUN')][0])
        if abs(float(g['stray'])) <= .03: return g['OK'] == '1', why + 'half the step: %+.3f at %s kpc, books %.3f' % (float(g['worst']), g['at'], abs(float(g['stray'])))
        why += 'half the step: books %.3f; ' % abs(float(g['stray']))
    if 'quarter' in got:
        t, x = held(got['quarter']); g = fields([l for l in got['quarter'].split('\n') if l.startswith('RUN')][0])
        return (False if x > .1 else None), why + 'a quarter of the step: %.0f per cent of the calm charge broken at %.2f billion years, books then inside 3 per cent; state at 3: %+.3f at %s kpc' % (100 * x, t, float(g['worst']), g['at'])
    return None, why + 'repeat not in'
V, C = load('vote'), load('control'); known = 'ALL PASS' in open(H + '/hop4a_check.out').read()
for f in ('canonical', 'alt'):
    say('== %s ==' % f); res = {}; con = {}
    for m in MS:
        con[m] = sum(C[f, m, r, h]['OK'] == '1' and abs(float(C[f, m, r, h]['stray'])) <= .03 for r, h in KEYS); j = [judge((f, m, r, h), V[f, m, r, h]) for r, h in KEYS]; res[m] = [x[0] for x in j]
        say('  %-5s control %d of 4; the rule %d of 4%s' % (m, con[m], res[m].count(True), ', %d without a reading' % res[m].count(None) if None in res[m] else ''))
        for (r, h), x in zip(KEYS, j): say('        %-5s history %-2s %s: %s' % (r, h, {True: 'ON ', False: 'OFF', None: '-- '}[x[0]], x[1]))
    blind = [m for m in MS if con[m] < 4 or (None in res[m] and False not in res[m])]; bad = [m for m in MS if m not in blind and False in res[m]]
    w = 'NO WORD' if not known or len(blind) > 1 else 'IT DOES NOT (%s)' % ', '.join(bad) if len(bad) > 1 else 'ALL BUT ONE (%s)' % bad[0] if len(bad) == 1 else 'A REAL COLLISION MAKES THEM ONE'
    say('  THE WORD, %s: %s%s%s' % (f, w, '; no word at ' + blind[0] if len(blind) == 1 else '', '; by a hair less at ' + ', '.join(m for m in bad if res[m].count(True) == 3) if any(res[m].count(True) == 3 for m in bad) else ''))
say('HOP4 addendum A; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled'); open(H + '/hop4a_final.out', 'w').write('\n'.join(OUT) + '\n')
