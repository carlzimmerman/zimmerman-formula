"""HOP4 addendum A, known answers (FROZEN_CRITERIA.md section 4), on history 1, which does not vote. python3 -B hop4a_check.py [run PROCS] -> hop4a_check.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import os, re, subprocess, sys
from multiprocessing.pool import ThreadPool
from hop4_build import halo, E
H = os.path.dirname(os.path.abspath(__file__)); A0 = {'canonical': 'a0=9.3603e-11', 'alt': 'a0=1.1312e-10'}; OUT = []; ok = True
def say(g, s):
    global ok
    ok &= bool(g); s = ('PASS ' if g else 'FAIL ') + s; print(s); OUT.append(s)
def go(j):
    f, name = j; p = E + '/knowna_%s_%s.txt' % (f, name)
    if os.path.exists(p): return
    a = {'alone': ['m1=1e11', 'm2=0', 'f1=' + halo(f, '1e11', 1), 'one=1']}.get(name, ['m1=5e10', 'm2=5e10', 'f1=' + halo(f, '5e10', 1), 'f2=' + halo(f, '5e10', 1)]) + {'one': ['one=1'], 'nogo': ['nogo=1']}.get(name, [])
    if name == 'round': a = ['test=1', 'm1=1e11', 'm2=0', 'f1=' + halo(f, '1e11', 1), 'nc=400000', 'ns=200000']
    o = subprocess.run(['nice', '-n', '2', E + '/hop4a', A0[f], 'tr=1', 't=15', 'box=7', 'ctr=1', 'last=.2'] + a, capture_output=True, text=True, env={**os.environ, 'VECLIB_MAXIMUM_THREADS': '1'}).stdout; open(p, 'w').write(o)
J = [(f, n) for n in ('round', 'alone', 'rule', 'one', 'nogo') for f in A0]
if len(sys.argv) > 1:
    with ThreadPool(int(sys.argv[2])) as p: p.map(go, J, chunksize=1)
R = {}
for j in J:
    p = E + '/knowna_%s_%s.txt' % j
    if os.path.exists(p): t = open(p).read(); l = [x for x in t.split('\n') if x.startswith('RUN')]; R[j] = dict(re.findall(r'(\S+?)=(\S+)', l[0])) if l else t
for f in A0:
    if (f, 'round') in R:
        t = R[f, 'round']; h = float(re.search(r' h (\S+);', t)[1]); q = [tuple(map(float, x)) for x in re.findall(r'r (\S+) gravity (\S+) of round.*off (\S+) of gravity', t)]; q = [x for x in q if x[0] >= 3 * h * .99 and x[0] < 104 * h]
        say(max(max(abs(a - 1), abs(b)) for r, a, b in q) <= .03, '(1) round body, %s: from %.1f kpc to R gravity within %.4f of the round formula, push within %.4f of gravity' % (f, q[0][0], max(abs(a - 1) for r, a, b in q), max(abs(b) for r, a, b in q)))
    if (f, 'alone') in R: d = R[f, 'alone']; say(d['OK'] == '1' and abs(float(d['stray'])) < .03, '(2) one halo alone for 15 billion years, %s: worst %s at %s, books %s' % (f, d['worst'], d['at'], d['stray']))
    for n in ('rule', 'one'):
        if (f, n) in R: d = R[f, n]; say(abs(float(d['stray'])) < .03 and float(d['overdrawn']) <= .01 * max(float(d['paid']), 1), '(3) books in a collision, %s, %s: stray %s of the whole binding, overdrawn %.4f of what is paid' % ('the rule' if n == 'rule' else 'one push', f, d['stray'], float(d['overdrawn']) / max(float(d['paid']), 1)))
    if (f, 'nogo') in R: d = R[f, 'nogo']; say(d['OK'] == '0', '(4) SABOTAGE, nobody may go over, %s: worst %s at %s: %s' % (f, d['worst'], d['at'], 'refused' if d['OK'] == '0' else 'ON THE LAW'))
full = len(R) == len(J); OUT.append('ALL PASS' if ok and full else 'NOT ALL RUN' if ok else 'A KNOWN ANSWER FAILS'); print(OUT[-1]); OUT.append('HOP4; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled')
open(H + '/hop4a_check.out', 'w').write('\n'.join(OUT) + '\n')
