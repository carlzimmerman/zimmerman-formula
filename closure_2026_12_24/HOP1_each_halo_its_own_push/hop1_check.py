"""HOP1 part A, known answers (a) to (c) and the sabotage. python3 hop1_check.py [sabotage]. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED"""
import os, re, subprocess, sys
from multiprocessing.pool import ThreadPool
H = os.path.dirname(os.path.abspath(__file__)); E = os.path.join(H, '..', '..', '_external_data', 'hop1'); OLD = os.path.join(E, '..', 'gwp14b', 'gal_vote.txt'); from hop1_gal import SET
SAB = len(sys.argv) > 1; out, bad = [], 0
def say(ok, s):
    global bad; bad += not ok; out.append(('PASS  ' if ok else 'FAULT ') + s); print(out[-1], flush=True)
def sh(a): return subprocess.run(['nice', '-n', '10', E + '/gal'] + a.split(), capture_output=True, text=True).stdout
B = 'test=6 cm=1e12 rb=200 tend=8 n=3000 eps=2 ad=.03 k=500 q=.15 a0=%s loose=%s strict=%d %s'   # DEPARTURES D2
if SAB: J = [('9.3603e-11', '.3', 1, 'j=.9 nopay=1')]
else: J = [('9.3603e-11', '.3', 1, 'j=.9'), ('1.1312e-10', '.3', 1, 'j=.9'), ('9.3603e-11', '.3', 1, 'j=.9 wb=150'), ('1.1312e-10', '.3', 1, 'j=.9 wb=150'), ('9.3603e-11', '.3', 1, 'j=.9 tend=4 cap=2e-4 ad=.015 wid=.025 n=6000')]
def one(j): return j, sh(B % j)
def back(j):
    f, i = j; o = [s for s in open(OLD) if s.startswith('vote|%s|1e11|%d|' % (f, i))][0]; g = ['rat=20 aa=%s tg=%s tau=%s' % x for x in (('.5', '1.5', '.3'), ('.5', '3', '1.5'))][i]
    n = sh('mb=1e11 n=12000 %s %s loose=0' % (SET[f], g)); l = lambda s: [float(x) for x in re.search(r'lm=(\S+)', s)[1].split(',')]; return f, i, max(abs(a - b) for a, b in zip(l(o), l(n)))
with ThreadPool(5) as p:
    r1, r2 = p.map_async(one, J), p.map_async(back, [] if SAB else [(f, i) for f in SET for i in (0, 1)])
    for f, i, d in r2.get(): say(d < .01, f'(a) no strangers, {f}, way of growing {i}: farthest from GWP14B at any read radius {d:.4f} dex (0.01 allowed)')
    for j, s in r1.get():
        g = re.search(r'joins (\d+) paid (\S+) least purse over paid (\S+) stray (\S+) of', s); say(float(g[4]) < .01, f"(b) lone ball of 1e12 Msun, a0 {j[0]}, strangers {j[1]} {j[3]}: {g[1]} went over and paid {g[2]}; books stray {g[4]} (0.01 allowed)"); say(abs(min(0., float(g[3]))) < .01, f'(c) least purse {g[3]} of what was paid in all (-0.01 allowed)')
out.append('REFUSED' if SAB and bad else 'NOT REFUSED' if SAB else 'ALL PASS' if not bad else 'FAULT'); print(out[-1]); open(H + ('/check_SABOTAGE.out' if SAB else '/check.out'), 'w').write('\n'.join(out) + '\nHOP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled\n'); sys.exit(1 if bad else 0)
