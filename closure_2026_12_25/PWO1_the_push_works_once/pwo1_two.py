"""PWO1, beside: the two programs side by side, history by history (test 1). python3 -B pwo1_two.py; needs both run files in _external_data (not in git)
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, re, numpy as np
import pwo1_gal as g, pwo1_grade1 as g1
B = {}
for l in open(g.E + '/../pwo1b/runs.txt'):
    k = l.split('\t')[0]; m = re.match(r'FREE\|(canonical|alt)_(\S+?)_(\d+)_s([.\d]+)_n(\d+)_r1\|([.\d]+)\|m0\|r1$', k)
    if m and (m[5] == '6000' or m[2] == '3e11'): B[m[1], float(m[2]), int(m[3]), float(m[4]), float(m[6])] = [float(x) for x in re.search(r' lm=(\S+)', l)[1].split(',')]
OUT = []; say = lambda x='': (print(x), OUT.append(x)); say('PWO1, beside: first program less second, blind program; same histories, misses in dex; the same eleven radii')
for f in g.A0:
    for s in (1., .7, .5):
        D, on = [], [0, 0, 0]
        for M in g.MM:
            for i in range(12):
                for T in g.TT if hasattr(g, 'TT') else (1.65, 2.65, 3.75, 4.75, 7.25, 8.25, 10.):
                    a, b = g1.get(f, M, i, T, s=s), B.get((f, M, i, s, T))
                    if a and b: d = np.array(a['lm']) - np.array(b); D.append(d); p, q = abs(np.array(a['lm'])).max() <= .1, abs(np.array(b)).max() <= .1; on[0] += p; on[1] += q; on[2] += p and q
        if D: D = np.array(D); say('  %-9s push %.1f of a0, %3d runs in both: middle size of the difference %.3f at 2 kpc, %.3f from R/8 to R/2, %.3f at R; middle difference %+.3f, %+.3f, %+.3f; on the law here %d, there %d, in both %d' % (f, s, len(D), np.median(abs(D[:, 0])), np.median(abs(D[:, 5:10])), np.median(abs(D[:, 10])), np.median(D[:, 0]), np.median(D[:, 5:10]), np.median(D[:, 10]), *on))
big, mean = (lambda v: abs(np.array(v['lm'][:-1])).max()), (lambda v: abs(np.array(v['lm'][:-1])).mean()); say('the sabotages by two measures of being farther off the law inside R/2, 1e11 Msun, hand-over at 10, middle of twelve histories, dex (line 0.05): the largest miss (the law\'s own line) and the mean size of the miss')
for f in g.A0:
    for n, m in (('the energy thrown away', 1), ('all motion along the radius', 2)): r = [(g1.get(f, 1e11, i, 10.), g1.get(f, 1e11, i, 10., mode=m)) for i in range(12)]; say('  %-9s %-28s largest %+.3f, mean size %+.3f' % (f, n, *(np.median([q(y) - q(x) for x, y in r]) for q in (big, mean))))
say('PWO1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); open(g.H + '/pwo1_two.out', 'w').write('\n'.join(OUT) + '\n')
