"""CLB1 known answers (FROZEN_CRITERIA.md section 6). python3 -B clb1_check.py -> clb1_check.out; needs clb1_run.py known,nogo first. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, re, subprocess
from clb1_build import halo, E, H, HAL
from clb1_run import SETS, A0, read
OUT = []; ok = True
def say(g, s):
    global ok
    ok &= bool(g); s = ('PASS ' if g else 'FAIL ') + s; print(s); OUT.append(s)
V = {tuple(l.split('|')[:4]): l.rstrip('\n').split('|', 4)[4] for l in open(HAL + '/runa_vote.txt')}
for j in SETS['known'][0]:
    p = '%s/known/%s_%s_%s_%d.txt' % (E, *j); d, l = read(p) if os.path.exists(p) else (None, '')
    say(l and l == V[j[0], j[1], j[2], str(j[3])], '(1) clause off, %s %s %s history %d: HOP4\'s line comes back %s' % (*j, 'in every digit (%d characters)' % len(l) if l == V[j[0], j[1], j[2], str(j[3])] else 'DIFFERENT or not run'))
for f in A0:
    b = {}
    for x in ('0', '.16666667'):
        o = subprocess.run([E + '/clb1', A0[f], 'm1=1.5e11', 'm2=1.5e11', 'f1=' + halo(f, '1.5e11', 1), 'f2=' + halo(f, '1.5e11', 1), 'wb=450', 'brest=' + x, 'test=9'], capture_output=True, text=True).stdout; b[x] = [float(q) for q in re.search(r'rest (\d+) moving (\d+) expected (\S+)', o).groups()]
    r0, m0, e0 = b['0']; r1, m1, e1 = b['.16666667']
    say(abs(r0 / e0 - 1) < .03 and abs(m0 / e0 - 1) < .03, '(2) box, clause off, %s: at rest %.4f, moving %.4f of the textbook number' % (f, r0 / e0, m0 / e0)); say(r1 == 0 and abs(m1 / e1 - 1) < .03, '(2) box, clause on, %s: at rest %d broken, moving %.4f of the textbook number' % (f, r1, m1 / e1))
    for x in ('1', '0'):
        o = subprocess.run([E + '/clb1', A0[f], 'm1=1.5e11', 'm2=1.5e11', 'f1=' + halo(f, '1.5e11', 1), 'f2=' + halo(f, '1.5e11', 1), 'wb=450', 'bx=' + x, 'test=10'], capture_output=True, text=True).stdout; r, m, e = [float(q) for q in re.search(r'rest (\d+) moving (\d+) expected (\S+)', o).groups()]
        say(r == m == 0 if x == '0' else abs(r / e - 1) < .03 and abs(m / e - 1) < .03, '(A) box of two halos, %s, %s: %.4f and %.4f of the textbook number' % ('they may break each other' if x == '1' else "6'': they may not", f, r / e, m / e))
    p = '%s/nogo/%s_3e11_equal_4.txt' % (E, f); d, l = read(p) if os.path.exists(p) else (None, '')
    say(d and d['OK'] == '0', '(3) SABOTAGE, nobody may go over, %s: %s' % (f, 'worst %s at %s kpc: %s' % (d['worst'], d['at'], 'refused' if d['OK'] == '0' else 'ON THE LAW') if d else 'not run'))
OUT.append('ALL PASS' if ok else 'NOT ALL PASS'); print(OUT[-1]); OUT.append('CLB1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled')
open(H + '/clb1_check.out', 'w').write('\n'.join(OUT) + '\n')
