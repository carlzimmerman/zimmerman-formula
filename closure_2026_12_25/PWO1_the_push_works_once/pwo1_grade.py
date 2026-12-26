"""PWO1: the page's word per footing (FROZEN_CRITERIA.md section 4) from the five tests, the sabotages and the rows. Run pwo1_grade1.py, pwo1_cl.py grade, pwo1_mw.py grade, pwo1_sat.py grade (with PWO1_MEND=1) and pwo1_members.py before it.
python3 -B pwo1_grade.py -> pwo1_grade.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import json, os, re
import numpy as np
import pwo1_gal as g, pwo1_grade1 as g1, pwo1_mw as mw
E, OUT = g.E, []; say = lambda x='': (print(x), OUT.append(x)); js = lambda p: json.load(open(E + '/' + p)) if os.path.exists(E + '/' + p) else {}
CL, SAT, MEM, MR = js('cl/words.json'), js('sat/words_mended.json'), js('members.json'), mw.done(); GT = {0: 3.75, 1: 4.75, 3: 7.25}
near = lambda t: {1.65: (2.65,), 2.65: (2.65,), 3.75: (2.65, 4.75), 4.75: (4.75,), 7.25: (4.75, 8.25), 8.25: (8.25,), 10.: (8.25,)}[t]
def both(v): v = list(v); return None if any(x is None for x in v) else all(v)
def t2(f, d, s): return both(CL.get('%s|T%g_s%g' % (f, x, s)) for t in ((d[1],) if d[0] == 'T' else g.GD[d[1]]) for x in near(t))
def t3(f, d, s):
    t = d[1] if d[0] == 'T' else GT[d[1]]; t = min(t, 7.25); w = []
    for r, a in (mw.GR if t < 7 else [(20, .5), (20, 1.)]):      # DEPARTURES.md, D20
        l = MR.get(mw.key(mw.J(f, r, a, t, s)))
        if l is None: return None, 'not run'
        w.append(mw.fit(mw.cold(l))['word'])
    b = min(w, key=lambda x: ('ONE MILKY WAY DOES IT', 'STRAINED', 'FAILS').index(x)); return b != 'FAILS', b
t4 = lambda f, d: SAT.get(f + '|G') if d[0] == 'G' else SAT.get('%s|T%g' % (f, d[1])); t5 = lambda f, d: True if d[0] == 'G' else MEM.get('%s|%g' % (f, d[1]))
yn = lambda x: 'not run' if x is None else 'PASS' if x else 'no'
if __name__ == '__main__':
    say('PWO1: the word per footing. Tests: 1 galaxies, 2 clusters and groups, 3 the Milky Way, 4 satellites (the mended program, DEPARTURES.md, D19), 5 cluster galaxies'); WORD = {}
    for f in ('canonical', 'alt'):
        say('\n==== %s ====' % f); full, sup, supM = [], [], []
        for s in (1., .7, .5):
            for d in g1.dials():
                if s < 1 and d not in (('G', 0), ('G', 1), ('T', 2.65), ('T', 4.75)): continue
                q = g1.look(f, d, s=s)
                if not q: continue
                c = g1.count(q); a = [g1.passes(c), t2(f, d, s), t3(f, d, s) if s == 1 or g1.supplyM(c) else (None, 'not run: test 1 fails'), t4(f, d), t5(f, d)]; ok = [a[1], a[2][0], a[3], a[4]]
                say('  push %-3g of a0, %-28s 1 %s (%s of 12; supply 20 %s) | 2 %s | 3 %s | 4 %s | 5 %s' % (s, g1.name(d), yn(a[0]), '/'.join('%d' % c[M][0] for M in g.MM), yn(g1.supply20(c)), yn(a[1]), a[2][1], yn(a[3]), yn(a[4])))
                for L, p in ((full, a[0]), (sup, g1.supply20(c)), (supM, g1.supplyM(c))):
                    if p and all(ok): L.append((s, d, a[2][1]))
        w = 'A PATH' if any(x[0] == 1 for x in full) else 'A PATH WITH ONE MORE NUMBER' if full else 'ONLY WITH THE RIGHT SUPPLY' if sup else 'NO PATH'; WORD[f] = w; say('  -> %s: %s%s' % (f, w, ' (STRAINED by the Milky Way)' if full and all(x[2] == 'STRAINED' for x in full) else '')); say('     beside, the kinder reading of the supply line (each mass may take 20 or 60): %s' % ('it would be met at ' + ', '.join('%s, %g' % (g1.name(x[1]), x[0]) for x in supM) if supM else 'not met either'))
        b = g1.best(f); say('  best dial value for the rows: %s' % (g1.name(b) if b else 'none'))
        if b:
            R = [(M, i) for M in (1e10, 1e11) for i in range(12)]; base = {(M, i): g1.get(f, M, i, g1.at(b, i)) for M, i in R}; worst = lambda x: float(abs(np.array(x['lm'])).max()); inn = lambda x: float(abs(np.array(x['lm'][:10])).max())
            row = lambda **o: {k: g1.get(f, k[0], k[1], g1.at(b, k[1]), **o) for k in R}
            say('  rows: histories on the law, of 12, at 1e10 and 1e11 | middle of the worst miss, dex | push over need'); show = lambda n, q: say('    %-46s %2d %2d | %.3f %.3f | %.2f %.2f' % (n, *[sum(g1.on([q[k] for k in R if k[0] == M])) for M in (1e10, 1e11)], *[np.median([worst(q[k]) for k in R if k[0] == M]) for M in (1e10, 1e11)], *[g1.energy([q[k] for k in R if k[0] == M]) for M in (1e10, 1e11)])) if all(q.values()) else say('    %-46s not run' % n)
            show('as voted', base)
            for n, o in (('(a) another seed', dict(seed=2)), ('(b) twice the shells, half the steps', dict(fine=1)), ('(c) motion sideways only', dict(mode=3)), ('(d) the same energy shared by depth', dict(mode=4)), ("(e) without the threshold's share taken off", dict(mode=5)), ("(f) alt's own larger a0 at the hand-over", dict(a0t=1))): show(n, row(**o)) if f == 'alt' or n[1] != 'f' else None
            for e in (.75, 1.25, 1.5, 2., 3.): show('beside: %g times the energy' % e, row(ef=e))
            for m, n in ((1, '(i) the energy thrown away'), (2, '(ii) all motion along the radius')):
                x = [g1.get(f, 1e11, i, g1.at(b, i), mode=m) for i in range(12)]; y = [base[1e11, i] for i in range(12)]; z = [g1.get(f, 1e11, i, g1.at(b, i), mode=5) for i in range(12)]; zz = [g1.get(f, 1e11, i, g1.at(b, i), mode=m + 6) for i in range(12)]
                if all(x): say('  sabotage %s: inside R/2 farther off than the rule by %+.3f dex in the middle of twelve (line 0.05): %s' % (n, np.median([inn(p) - inn(q) for p, q in zip(x, y)]), 'SEEN' if np.median([inn(p) - inn(q) for p, q in zip(x, y)]) >= .05 else 'NOT SEEN'))
                if all(x) and all(z) and (m == 1 or all(zz)): t = x if m == 1 else zz; say('      against row (e), where the push leaves a good part of what orbits need (DEPARTURES.md, D2): %+.3f dex: %s' % (np.median([inn(p) - inn(q) for p, q in zip(t, z)]), 'SEEN' if np.median([inn(p) - inn(q) for p, q in zip(t, z)]) >= .05 else 'NOT SEEN'))
        for e in (1., 1.5):
            for d in g1.dials():
                q = g1.look(f, d, mode=6, ef=e)
                if q: c = g1.count(q); say('  beside, no vote: motion given by decree, %g of round orbits\' energy, %-28s on the law %s of 12; supply 20 %s of 6' % (e, g1.name(d), '/'.join('%d' % c[M][0] for M in g.MM), '/'.join('%d' % c[M][1] for M in g.MM)))
    json.dump(WORD, open(E + '/words.json', 'w')); say('PWO1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); open(g.H + '/pwo1_grade.out', 'w').write('\n'.join(OUT) + '\n')
