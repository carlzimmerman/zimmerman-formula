"""FDS1N: checks the paper against the stored runs and the pages it quotes. Exit 0 if all pass. FDS1N_MUTATE=1 shifts one run and four quoted numbers: then it must fail.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import json, math, os, re, subprocess, sys
import numpy as np
import fds1n_fill as F
from fds1n_texts import texts
H, L, M = F.H, F.L, F.H + '/../MWF1_milky_way_with_free_ordinary_matter'; MU = os.environ.get('FDS1N_MUTATE') == '1'; bad = 0; e = .02 if MU else 0.
def ck(n, ok, x=''):
    global bad; bad += not ok; print('  %s  %s%s' % ('pass' if ok else 'FAIL', n, ': ' + x if x else ''))
R = F.runs(MU); s, left, v = F.fill(R, texts); tex = open(H + '/' + F.T + '.tex').read(); g = F.grade(); pdf = ' '.join(subprocess.run(['pdftotext', '-layout', H + '/' + F.T + '.pdf', '-'], capture_output=True, text=True).stdout.split())
ck('the paper is the template filled from the stored runs', s == tex and not left, '%d places' % len(v))
for f in F.FT:
    S = [d['share'] for d in F.pick(R, 'vote', f)]; A = [d['strength'] for d in F.pick(R, 'vote', f)]; ck('%s: four growths, the frozen rule says it lies down' % f, len(S) == 4 and sum(x >= .7 for x in S) >= 3 and 'WORD %s: IT LIES DOWN' % f in g, ' '.join('%.4f' % x for x in S))
    ck('%s: every share in the table is in the PDF' % f, all('%.3f' % d['share'] in pdf for d in F.pick(R, 'vote', f)))
    for t, n in (('grid', 2), ('bits', 2), ('third', 2), ('late', 2), ('step', 1), ('seed', 1), ('scan', 5), ('rest', 1), ('round', 2), ('nopush', 1), ('nomeet', 1), ('twin', 1)): ck('%s: %s runs all in' % (f, t), len(F.pick(R, t, f)) == n)
    ck('%s: no known answer failed' % f, 'FAIL' not in g.split('== %s ==' % f)[1].split('== ')[0])
ck('no run with few or no meetings has the long step (D13)', all(d['opt'].get('dt', 1) <= .00025 for d in R if d['opt'].get('k', 500) < 160))
ck('no step left unsolved in the vote, at most one in 40,000 elsewhere', all(d.get('unsolved', 0) <= (0 if d['tag'] in ('vote', 'grid', 'bits', 'third', 'late', 'rest', 'round') else 1) and d.get('worst', 0) < 2e-5 for d in R))
m = open(M + '/mwf1.out').read(); want = dict(canonical=(67.4, 43.8), alt=(65.5, 41.4))
for f, (a, b) in want.items(): ck('%s: chi-square flat and round are those of MWF1' % f, re.search(r'calm, %s\s+FAILS: chi-square %.1f ' % (f, a + e * 10), m) is not None and re.search(r'round, %s\s+[A-Z ]+: chi-square %.1f ' % (f, b), m) is not None)
ck('halo 39.4; shares 0.29 and 0.35 are those of MWF1', 'chi-square 39.4 for 45' in m and re.findall(r'within 4 of the best up to ([\d.]+)', m)[:2] == ['0.29', '0.35'])
rt = open(M + '/mwf1_redteam.out').read(); mt = re.sub(r'\s+', ' ', open(M + '/RESULT.md').read()); gp = [[float(x) for x in re.search(p, mt).groups()] for p in (r'5 per cent\*\* \| \*\*([\d.]+), [^|]*\| \*\*([\d.]+), [^|]*\| ([\d.]+) / ([\d.]+)', r'the same, 10 per cent \| ([\d.]+), [^|]*\| ([\d.]+), [^|]*\| ([\d.]+) / ([\d.]+)')]
for x, w in zip(gp, ((12.5, 14.2), (7.5, 9.3))): ck('gap to the round shape with a common error of the pulls: %.1f and %.1f' % w, abs(x[0] - x[2] - w[0] - 5 * e) < .051 and abs(x[1] - x[3] - w[1]) < .051 and '%.1f and %.1f' % w in tex)
c, H0, G = 299792458., 67.4e3 / 3.0856775814913673e22, 6.6743e-11; OM = .0224 * 6.41 / .674 ** 2; rc = 3 * H0 ** 2 / (8 * math.pi * G); a = [.5 * c * math.sqrt(G * rc * x) * 1e11 for x in (1 - OM, 1)]
ck('a0 is half of c sqrt(G rho), dark energy and critical', abs(a[0] - 9.36 - 5 * e) < .01 and abs(a[1] - 11.31) < .01, '%.3f %.3f' % tuple(a))
mb = 4 * math.pi * float(re.search(r'sum of the map ([\d.e+]+)', open(L + '/fds1_matter.out').read())[1]); ck('ordinary matter 5.7e10', abs(mb / 1e10 - 5.7 - 5 * e) < .05, '%.3e' % mb)
ck('threshold 0.074', abs(.08 / 1.08 - .074) < .0005)
D = json.load(open(H + '/FDS1N.zenodo.json'))['metadata']['description']; ck('the description quotes numbers of the paper only', all(x in tex or x in ('4', '2013') for x in re.findall(r'(?<![\w.])\d+\.\d+(?![\w])', D.replace('</p>', ' '))), ' '.join(sorted(set(re.findall(r'(?<![\w.])\d+\.\d+', D)))))
print('all checks pass' if not bad else '%d checks fail' % bad); sys.exit(1 if bad else 0)
