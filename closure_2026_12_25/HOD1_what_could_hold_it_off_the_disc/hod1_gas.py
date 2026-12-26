"""HOD1, known answer 3: a uniform gas with one spread of speeds (100 km/s each way), warmth per time with a floor against the textbook integral, line 3 per cent; flat program, then round. python3 -B hod1_gas.py -> hod1_gas.out
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED"""
import os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
H = os.path.dirname(os.path.abspath(__file__)); E = H + '/../../_external_data/hod1/'
A = ['fv=0', 'fv=100', 'fv=200', 'fv=300', 'fv=400', 'fy=0.4 yc=100000', 'fs=2 yc=90000']
def go(q): p, a = q; return p, a, subprocess.run([E + p] + {'flat': ['gas=100'], 'round': 'test=9 s=100 k=500 wb=900 n=20000 cm=2e13 trials=1000'.split()}[p] + a.split(), capture_output=True, text=True).stdout.strip().split('\n')[-1]
L = []
with ThreadPoolExecutor(4) as x:
    for p, a, s in x.map(go, [(p, a) for p in ('flat', 'round') for a in A]):
        i = s.find('ratio '); r = float(s[i + 6:].split()[0]) if i >= 0 else 0; L.append('  3 %-5s %-17s warmth over the textbook %.4f (1, line 0.03)  %s' % (p, a, r, 'PASS' if abs(r - 1) <= .03 else 'FAIL')); print(L[-1], s[:90], flush=True)
open(H + '/hod1_gas.out', 'w').write('\n'.join(L) + '\n')
