"""PWO1B test 1: counts and misses from _external_data/pwo1b/runs.txt. python3 -B grade.py -> galaxies.out
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, re, statistics as st, sys
H = os.path.dirname(os.path.abspath(__file__)); LOG = H + '/../../_external_data/pwo1b/runs.txt'; MS = ('1e9', '1e10', '1e11', '3e11'); R, G = {}, {}
for l in open(LOG):
    k, o = l.rstrip('\n').split('\t'); d = dict(re.findall(r'(\S+?)=(\S+)', o)); p = k.split('|'); q = p[1].split('_'); f, M, i, s, n, r = q[0], q[1], int(q[2]), float(q[3][1:]), int(q[4][1:]), q[5] + ('c' if len(q) > 6 else '')
    if 'lm' in d: d['lm'] = [float(z) for z in d['lm'].split(',')]
    if p[0] == 'STAGE': G[f, M, i, s, n, r] = d
    else: R[f, M, i, s, n, r, p[3], p[5] if len(p) > 5 else '', float(p[2])] = d
N0 = {'1e9': 6000, '1e10': 6000, '1e11': 6000, '3e11': 10000}; TT = (1.65, 2.65, 3.75, 4.75, 7.25, 8.25, 10.)
DIAL = [('T %g' % T, (T,) * 3) for T in TT] + [('G 0', (1.65, 3.75, 7.25)), ('G 1', (2.65, 4.75, 8.25)), ('G 3', (4.75, 7.25, 10.))]
def get(f, M, i, T, s=1., m='m0', n=0, r='r1', ex=''): return R.get((f, M, i, s, n or N0[M], r, m, ex, T))
def ok(d, tol=.1): return max(abs(x) for x in d['lm']) <= tol
def row(f, M, ts, **k): return [get(f, M, i, ts[i % 3], **k) for i in range(12)]
def md(v): return '%+.2f' % st.median(v) if v else '  -  '
def cnt(v, t=ok): return '%2d/%-2d %d/%d' % (sum(t(d) for d in v if d), sum(d is not None for d in v), sum(t(d) for d in v[:6] if d), sum(d is not None for d in v[:6]))
IDX = (0, 5, 7, 9, 10)  # 2 kpc, near R/8 (0.14 R), near R/4 (0.22 R), R/2, R: replaced by interpolation in log radius below
import math
def at5(d):
    RR = float(d['R']); x = [2 * (RR / 4) ** (k / 9) for k in range(10)] + [RR]; o = []
    for q in (2, RR / 8, RR / 4, RR / 2, RR):
        q = max(q, 2.); k = max(j for j in range(11) if x[j] <= q * (1 + 1e-3)); o.append(d['lm'][k] if k == 10 or q <= x[k] * 1.001 else d['lm'][k] + (d['lm'][k + 1] - d['lm'][k]) * math.log(q / x[k]) / math.log(x[k + 1] / x[k]))
    return o
if __name__ == '__main__':
    out = open(H + '/galaxies.out', 'w')
    def say(x=''): print(x); out.write(x + '\n')
    for f in ('canonical', 'alt'):
        say('==== %s ====' % f); say('later than today (no hand-over): on the law ' + '; '.join('%s: %d of %d' % (M, sum(ok(G[k]) for k in G if k[:2] == (f, M) and k[3:] == (1., N0[M], 'r1')), sum(k[:2] == (f, M) and k[3:] == (1., N0[M], 'r1') for k in G)) for M in MS))
        for s in (1., .7, .5):
            say('-- strength s = %g: on the law, all / supply 20 | inside only (to R/2)' % s)
            for nm, ts in DIAL:
                v = {M: row(f, M, ts, s=s) for M in MS}
                if any(any(x) for x in v.values()): say('%-7s ' % nm + ' | '.join('%s %s' % (M, cnt(v[M])) for M in MS) + '  ||  ' + ' | '.join(cnt(v[M], lambda d: max(abs(x) for x in d['lm'][:10]) <= .1) for M in MS))
            say('   middle miss, dex, at 2 kpc, R/8, R/4, R/2, R: supply 20 ; supply 60  [push energy over that of round orbits inside R/2 ; inside R, supply 20 and 60 together; motion already there]')
            for nm, ts in DIAL:
                for M in MS:
                    v = row(f, M, ts, s=s)
                    if any(v): a, b = [at5(d) for d in v[:6] if d], [at5(d) for d in v[6:] if d]; w = [d for d in v if d]; say('%-7s %-5s ' % (nm, M) + ' '.join(md([x[k] for x in a]) for k in range(5)) + ' ; ' + ' '.join(md([x[k] for x in b]) for k in range(5)) + '  [%.2f ; %.2f ; %.2f]' % tuple(st.median(float(d[k]) for d in w) for k in ('ratio', 'ratioR', 'motion')))
        say('-- sabotage and rows, 1e11 (and 1e10): middle over the twelve of the mean size of the miss at the ten radii to R/2, and of the largest')
        A = lambda d: sum(abs(x) for x in d['lm'][:10]) / 10; B = lambda d: max(abs(x) for x in d['lm'][:10])
        for M in ('1e11', '1e10'):
            for nm, ts in DIAL:
                t = []
                for lab, k in (('rule', {}), ('no energy', dict(m='m1')), ('along the radius', dict(m='m2')), ('sideways', dict(m='m3')), ('by depth', dict(m='m4')), ('full W', dict(m='m5')), ('seed 2', dict(r='r2')), ('fine', dict(n=12000, r='r1c', ex='dt=5e-4'))):
                    v = [d for d in row(f, M, ts, **k) if d]
                    if v: t.append('%s %.3f %.3f (%d of %d on the law)' % (lab, st.median(map(A, v)), st.median(map(B, v)), sum(map(ok, v)), len(v)))
                if len(t) > 1: say('%-5s %-7s ' % (M, nm) + '; '.join(t))
        say('-- sabotage, history by history: middle of (its miss minus the rule\'s): mean size, largest size; middle over histories of the mean distance between its pull and the rule\'s; same for supply 20 alone')
        for nm, ts in DIAL:
            for lab, m in (('no energy', 'm1'), ('along the radius', 'm2')):
                p = [(a, b, i) for i, (a, b) in enumerate(zip(row(f, '1e11', ts), row(f, '1e11', ts, m=m))) if a and b]
                if len(p) == 12:
                    z = lambda q: '%+.3f %+.3f %.3f' % (st.median(A(b) - A(a) for a, b, i in q), st.median(B(b) - B(a) for a, b, i in q), st.median(sum(abs(x - y) for x, y in zip(a['lm'][:10], b['lm'][:10])) / 10 for a, b, i in q)); say('%-7s %-17s %s ; supply 20: %s' % (nm, lab, z(p), z([q for q in p if q[2] < 6])))
        say('-- checks, form G delay 1, supply 20: on the law of 6; middle miss at 2 kpc, R/8, R/4, R/2, R; largest change of a history\'s miss at any radius')
        for s in (1., .5):
            for M in ('1e10', '1e11'):
                a = row(f, M, (2.65, 4.75, 8.25), s=s)[:6]
                for lab, k in (('as graded', {}), ('twice the shells, half the steps', dict(n=12000, r='r1c', ex='dt=5e-4')), ('seed 2', dict(r='r2'))):
                    v = [(x, y) for x, y in zip(a, row(f, M, (2.65, 4.75, 8.25), s=s, **k)[:6]) if y]
                    if k.get('r') == 'r2': v = [(x, y) for x, y in zip(a, [get(f, M, i, (2.65, 4.75, 8.25)[i % 3], s=s, r='r2') for i in range(6)]) if y]
                    if v: say('s %g %s %-33s %d of %d  ' % (s, M, lab, sum(ok(y) for x, y in v), len(v)) + ' '.join(md([at5(y)[j] for x, y in v]) for j in range(5)) + '  %.3f ; largest miss by history ' % max(abs(p - q) for x, y in v for p, q in zip(x['lm'], y['lm'])) + ' '.join('%.3f' % max(map(abs, y['lm'])) for x, y in v))
