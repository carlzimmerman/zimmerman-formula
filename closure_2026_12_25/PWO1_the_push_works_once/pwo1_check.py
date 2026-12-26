"""PWO1: known answers 1 to 4 (FROZEN_CRITERIA.md section 5), before the vote. python3 -B pwo1_check.py -> pwo1_check.out, exit 1 if one fails. Long runs of the record's program are kept in _external_data/pwo1/ka.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import math, os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
import pwo1_gal as g
K = g.E + '/ka'; os.makedirs(K, exist_ok=True); OUT, BAD = [], []
def say(x): print(x, flush=True); OUT.append(x)
def ok(n, c, t): BAD.extend([] if c else [n]); say('%s known answer %s: %s' % ('PASS' if c else 'FAIL', n, t))
sh = lambda a, **e: subprocess.run(['nice', '-n', '10'] + a, capture_output=True, text=True, env=dict(os.environ, **e)).stdout
lm = lambda t: [float(q) for q in re.findall(r' lm=([-+0-9.,e]+)', t)[-1].split(',')]
F = ['loose=0', 'own=2', 'q=.15', 'wb=900', 'aa=.5', 'tg=3', 'tau=1.5']
FREE = [('canonical', 1e11, 20, 6000), ('canonical', 1e11, 60, 12000), ('alt', 1e9, 20, 6000)]; DRAW = [('canonical', 1e11, 60, n) for n in (11400, 11700, 12300)]      # other draws where few shells lie near the centre: a free run draws nothing at random, so another number of shells
def whole(a):
    f, M, r, n = a; p = K + '/whole_%s_%g_%d_%d.out' % a
    if not os.path.exists(p): o = sh([g.E + '/halo', 'n=%d' % n, 'rat=%d' % r, 'mb=%g' % M, 'a0=%g' % g.A0[f], 'k=0', 'free=1'] + F); open(p, 'w').write(o)
    return lm(open(p).read())
def cut(a):
    f, M, r, n = a; q = K + '/cut_%s_%g_%d_%d' % a
    if not os.path.exists(q + '_3.txt'): sh([g.E + '/halo', 'n=%d' % n, 'rat=%d' % r, 'mb=%g' % M, 'a0=%g' % g.A0[f], 'k=0', 'free=1'] + F, PWO1_T='3', PWO1_OUT=q, PWO1_STOP='1')
    return lm(sh([g.E + '/orbits', 'in=' + q + '_3.txt', 'mb=%g' % M, 'a0=%g' % g.A0[f], 'mode=-1']))
def law(a):
    f, M, r, n = a; p = K + '/law_%s_%g_%d_%d.out' % a
    if not os.path.exists(p): o = sh([g.E + '/halo', 'n=%d' % n, 'rat=%d' % r, 'mb=%g' % M, 'a0=%g' % g.A0[f], 'k=500'] + F); open(p, 'w').write(o)
    return lm(open(p).read())
def ball(a): return sh([g.E + '/orbits', 'ball=1', 'n=4000', 't=3'] + a)
if __name__ == '__main__':
    with ThreadPoolExecutor(8) as p:
        B = [['mb=1e9', 'a0=1.1312e-10'], ['mb=1e10'], ['mb=1e11'], ['mb=3e11', 'a0=1.1312e-10']]; b = [p.submit(ball, x) for x in B]; h = [p.submit(sh, [g.E + '/orbits', 'ball=1', 'mb=1e11', 'rh=-1', 'n=16000', 'nod0=1', 'rmax=%g' % R, 'win=20', 'eps=.001', 'probe=400']) for R in (60, 1500)]
        w, c, w2, c2, l = ([p.submit(fn, x) for x in L] for fn, L in ((whole, FREE), (cut, FREE), (whole, DRAW), (cut, DRAW), (law, [('canonical', 1e11, 20, 6000), ('alt', 1e10, 60, 12000)])))
        for x, q in zip(B, b):
            m = re.search(r'before (\S+) \(motion \S+ push (\S+)\) after (\S+) off (\S+); drift in \S+ Gyr (\S+) of', q.result()); ok('1', abs(float(m[4])) < .01 and abs(float(m[5])) < .01, 'books, %s: before less after %.5f, then drift in 3 billion years %.5f, of the push\'s energy' % (' '.join(x), float(m[4]), float(m[5])))
        P = [tuple(map(float, q)) for z in h for q in re.findall(r'x (\S+) ratio (\S+)', z.result())]; r = [(x, y / ((math.log(1 + x) - x / (1 + x)) * (2 + x) / x**2)) for x, y in P if .02 < x < 2.5]; ok('2', max(abs(y - 1) for x, y in r) < .02, 'energy by hand for a point mass, %d places from x = 0.02 to 2.5: program over hand %.3f to %.3f' % (len(r), min(y for x, y in r), max(y for x, y in r)))
        for a, x, y in zip(FREE, w, c): x, y = x.result(), y.result(); d = max(abs(i - j) for i, j in zip(x, y)); ok('3', d <= .02, 'free from the start, %s %g Msun, supply %d, %d shells, cut at 3 billion years: largest difference %.3f dex | record %s | here %s' % (*a, d, ' '.join('%+.3f' % i for i in x), ' '.join('%+.3f' % i for i in y)))
        X, Y = [[q.result() for q in z] for z in ([w[1]] + w2, [c[1]] + c2)]; m = [sum(y[k] - x[k] for x, y in zip(X, Y)) / 4 for k in range(11)]; sd = [max(x[k] for x in X) - min(x[k] for x in X) for k in range(11)]
        say('     the second of these with four draws: here less record, middle of the four, %s | the record against itself, widest minus narrowest, %s' % (' '.join('%+.3f' % i for i in m), ' '.join('%.3f' % i for i in sd))); ok('3, four draws', max(map(abs, m)) <= .02, 'largest %.3f dex' % max(map(abs, m)))
        for a, x in zip([('canonical', 1e11, 20), ('alt', 1e10, 60)], l): x = x.result(); ok('4', max(map(abs, x)) <= .1, 'no hand-over before today, %s %g Msun, supply %d: on the law, worst %.3f dex' % (*a, max(map(abs, x))))
    say('known answers 1 to 4: ' + ('ALL PASS' if not BAD else 'FAIL ' + ' '.join(BAD))); say('PWO1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled'); open(g.H + '/pwo1_check.out', 'w').write('\n'.join(OUT) + '\n'); sys.exit(1 if BAD else 0)
