"""Works the paper's tables out again from gfl2n_readings.json with its own law and compares every number of tables 1 to 3 and the numbers in the text that rest on them. Exit 0 only if all hold.  python3 -B gfl2n_check.py [other.tex]"""
import json, os, re, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); TX = open(sys.argv[1] if len(sys.argv) > 1 else H + '/galaxy_from_lumps_2026.tex').read(); J = json.load(open(H + '/gfl2n_readings.json')); V, RS = J['runs'], {k: np.array(v) for k, v in J['r_kpc'].items()}
G, SUN, KPC = 6.674e-11, 1.98847e30, 3.0856775814913673e19; A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); AH = 8 * (2 ** .5 - 1); bad = []; n = [0]
def ok(c, s):
    n[0] += 1
    if not c: bad.append(s); print('WRONG ', s)
pull_b = lambda r: G * 1e11 * SUN / ((r + AH) * KPC) ** 2                          # the ball of ordinary matter, half its mass inside 8 kpc
def law(g, a): return .5 * (g + np.sqrt(g * g + 4 * g * a))                       # equation (1) solved for g
def ds(run, f): i = [0, 1, 2, 3, 4, 5, 6] + ([8, 10] if f == 'canonical' else [7, 9]); r = RS[run.split()[0]][i]; c = np.array(V[run]['cold'])[:, i]; q = lambda m: np.log10((pull_b(r) + G * m * SUN / (r * KPC) ** 2) / law(pull_b(r), A0[f])); return q(c.mean(0)), q(c), i
D = lambda run, f: ds(run, f)[0]
for f in A0:
    for R in RS.values(): r = R[[8, 10] if f == 'canonical' else [7, 9]]; ok(abs(law(pull_b(r[1]), A0[f]) / A0[f] - .08) < 1e-4 and abs(r[1] / r[0] - 2) < 1e-4, 'edge ' + f)
num = lambda t: float(t.replace('$', '').replace('{,}', '').strip()); worst = lambda d: d[abs(d).argmax()]; near = lambda a, b, e=.0006: abs(a - b) <= e
tab = lambda label: re.search(r'\\begin\{tabular\}(.*?)\\end\{tabular\}.*?\\label\{' + label + r'\}', TX[:TX.index('\\label{' + label + '}') + len(label) + 8].rsplit('\\begin{table}', 1)[1], re.S).group(1)
# table 1
f = pr = None; seen = 0; M = {}
for l in tab('tab:d').split('\\\\'):
    h = re.search(r'textit\{(canonical|alt), (first|second)', l)
    if h: f, pr = h.groups(); continue
    c = [x.strip() for x in l.split('&')]
    if f and len(c) == 12: d = D('%s %s %s main' % (pr, c[1], f), f); M.setdefault((pr, f), []).append(d); seen += 9; [ok(near(num(x), y), 'table 1 %s %s %s: %s, readings %+.4f' % (pr, f, c[1], x, y)) for x, y in zip(c[2:11], d)]; ok((c[11] == 'on') == bool((abs(d) <= .1).all()), 'table 1 word ' + l)
ok(seen == 108, 'table 1 has %d numbers' % seen)
for f in A0: ok(round(float(abs(np.mean(M['first', f], 0) - np.mean(M['second', f], 0)).max()), 3) <= .020, 'means of the programs ' + f); [ok((abs(np.mean(M[p, f], 0)) <= .1).all(), 'mean of three ' + p + f) for p in ('first', 'second')]
C = {(p, f): np.array([D('%s %d control main' % (p, s), f) for s in q]) for f in A0 for p, q in (('first', (23, 30, 31)), ('second', (1008, 1017, 1022)))}; cap = re.search(r'The controls of the same starts.*?both footings', TX, re.S).group(0); g = [num(x) for x in re.findall(r'\+0\.\d\d', cap)]; w = [z for f in A0 for p in ('first', 'second') for z in (C[p, f].min(), C[p, f].max())]; ok(len(g) == 8 and all(near(a, b, .0051) for a, b in zip(g, w)), 'controls %s, readings %s' % (g, np.round(w, 3))); ok(all((abs(x).max(1) > .1).all() for x in C.values()), 'controls off')
ok(near(min(w), .12, .0051) and near(max(w), .45, .0051) and '0.12 to 0.45' in TX, 'range of the controls in the plain words')
half = max(abs(D('%s %d control half' % (p, s), f) - D('%s %d control main' % (p, s), f)).max() for f in A0 for p, q in (('first', (23, 30, 31)), ('second', (1008, 1017, 1022))) for s in q); ok(near(half, .029) and 'controls move by 0.029 at most' in TX, 'finer controls %.4f' % half)
# table 2
rows = {'the vote': 'main', 'another draw': 'draw', 'half the weight': 'half', 'stand-in push': 'standin', 'softening 3\\,kpc': 'soft3'}; seen = 0; F = {}; LAST = {}
for l in tab('tab:rows').split('\\\\'):
    c = [x.strip() for x in l.replace('\\midrule', '').split('&')]
    if c[0] in rows:
        for x, (p, s, f) in zip(c[1:], (('first', 23, 'canonical'), ('first', 23, 'alt'), ('second', 1008, 'canonical'), ('second', 1008, 'alt'))): k = '%s %d %s %s' % (p, s, f, rows[c[0]]); d, e, _ = ds(k, f); F[p, f, rows[c[0]]] = (abs(e) <= .1).all(1).mean(); LAST[k] = worst(e[-1]); t = x.replace('\\textbf{', '').replace('}', '').split(' ', 1); seen += 1; ok(near(num(t[0]), worst(d)), 'table 2 %s: %s, readings %+.4f' % (k, x, worst(d))); ok((t[1] == 'on') == bool((abs(d) <= .1).all()) and (t[1] == 'on' or t[1] == 'too ' + ('heavy' if worst(d) > 0 else 'light')), 'table 2 word ' + k)
ok(seen == 20, 'table 2 has %d numbers' % seen); print('share of the single readings inside the line:', ', '.join('%s %.2f' % (' '.join(k), v) for k, v in F.items()))
# table 3
RUN = {('law', '1.5', 'as'): 'second 1008 %s main', ('law', '3', 'as'): 'second 1008 %s soft3', ('law', '3', 'flux'): 'second A %s', ('law', '1.5', 'flux'): 'second D %s', ('round', '3', 'as'): 'second C1 %s', ('round', '3', 'flux'): 'second C2 %s'}; part = 'law'; seen = 0; Z = {}
for l in tab('tab:switch').split('\\\\'):
    if 'textit{round' in l: part = 'round'; continue
    c = [x.strip() for x in l.replace('\\midrule', '').split('&')]; h = re.match(r'([\d.]+)\\,kpc, (as|flux)', c[0])
    if h and len(c) == 5:
        for f, x, b in (('canonical', c[1], c[2]), ('alt', c[3], c[4])):
            k = RUN[(part,) + h.groups()] % f; d, e, i = ds(k, f); t = x.replace('\\textbf{', '').replace('}', '').split(' ', 1); seen += 2
            if part == 'round': d = e.mean(0) - np.array(J['gwp14_d'][f])[i]; good = (abs(d[:8]) <= .06).all() and abs(d[8]) <= .1
            else: good = (abs(d) <= .1).all()
            Z[k] = (d, (abs(e) <= .1).all(1).mean()); ok(near(num(t[0]), worst(d)), 'table 3 %s: %s, readings %+.4f' % (k, x, worst(d))); ok((t[1] in ('on', 'passes')) == bool(good), 'table 3 word ' + k); ok(int(num(b)) == V[k]['broken'], 'table 3 broken %s: %s, readings %d' % (k, b, V[k]['broken']))
ok(seen == 24, 'table 3 has %d numbers' % seen)
say = lambda t, v, e=.0006: ok(t in TX and near(float(re.findall(r'\d+\.\d+', t)[0]), v, e), 'text "%s", readings %.4f' % (t, v))
say('only 0.008 inside the line', .1 - abs(Z['second A canonical'][0]).max()); say('with 0.67 of its single readings', Z['second A canonical'][1], .0051); say('on alt passes by 0.005', .06 - Z['second C2 alt'][0][:8].max()); say('within 0.006 (canonical)', abs(Z['second D canonical'][0] - Z['second 1008 canonical main'][0]).max()); say('0.047\\,dex (alt)', abs(Z['second D alt'][0] - Z['second 1008 alt main'][0]).max()); say('0.013 inside it at $R/2$', .1 - abs(D('second 1008 canonical main', 'canonical')).max())
ok('14{,}473 and 20{,}277' in TX and (V['second B canonical']['broken_by_3'], V['second B alt']['broken_by_3']) == (14473, 20277), 'B'); ok('pending' not in TX and 'TO DO' not in TX, 'an open marker')
on_ = [v for k, v in F.items() if v > 0]; low = [v for v in on_ if v < 1]; ok('In 6 of the 17 runs' in TX and 'only 0.57 to 0.86' in TX and (len(low), len(on_)) == (6, 17) and near(min(low), .57, .0051) and near(max(low), .86, .0051), 'runs on only in the mean: %d of %d, %.2f to %.2f' % (len(low), len(on_), min(low), max(low)))
out = sorted(k for k, v in LAST.items() if abs(v) > .1 and F[tuple(k.split()[i] for i in (0, 2, 3))] > 0); ok(out == ['first 23 alt soft3', 'first 23 alt standin', 'second 1008 alt standin'] and 'misses of $-0.11$ to $-0.13$' in TX and near(max(LAST[k] for k in out), -.11, .0051) and near(min(LAST[k] for k in out), -.13, .0051), 'outside at the last reading: %s' % [(k, round(LAST[k], 3)) for k in out])
print('%d comparisons, %d wrong' % (n[0], len(bad))); sys.exit(1 if bad else 0)
