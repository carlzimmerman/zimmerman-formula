"""Every number with 6 or more significant digits in REPORT.md must be the rounding of a number printed in some .out file (or listed here as closed form)."""
import re, glob, sys
from decimal import Decimal, ROUND_HALF_UP
txt = open('REPORT.md').read()
num = r'(?<![\w.])[+-]?\d+\.?\d*(?:e[+-]?\d+)?(?![\w])'
pool = set()
for f in glob.glob('*.out'):
    for s in re.findall(r'[+-]?\d+\.\d*(?:e[+-]?\d+)?', open(f).read()):
        try: pool.add(abs(float(s)))
        except: pass
import bisect
pool = sorted(pool); closed = {1.299038106, 1.8371173, 1.854074677, 25.990381057, 10.958385530, 31.326439649, 55.712812921}
bad = []
for m in re.finditer(r'[+-]?\d+\.\d+(?:e[+-]?\d+)?', txt):
    s = m.group(0); d = s.split('e')[0].replace('.', '').lstrip('+-0')
    if len(d) < 5: continue
    v = abs(float(s)); ex = len(s.split('e')[0].split('.')[1]); scale = 10.0**(int(s.split('e')[1]) if 'e' in s else 0); tol = 0.5000001*10.0**-ex*scale
    i = bisect.bisect_left(pool, v-tol); ok = i < len(pool) and pool[i] <= v+tol or any(abs(v-c) <= tol for c in closed)
    if not ok: bad.append((s, txt[max(0, m.start()-60):m.end()+10].replace('\n', ' ')))
print(len(bad), 'numbers not found'); 
for b in bad: print(b)
