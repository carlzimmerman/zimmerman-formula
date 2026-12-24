"""STO2's two new known answers, q 0.45, clause off (GWP14B's tests 7 and 8). python3 -B known2.py -> known2.out"""
import os, re, subprocess, sys
from model import EXT
out = open('known2.out', 'w'); bad = 0
def ok(c, x):
    global bad; bad += not c; x = ('PASS  ' if c else 'FAIL  ') + x; print(x); out.write(x + '\n')
sh = lambda a: subprocess.run([os.path.join(EXT, 'gal')] + a.split(), capture_output=True, text=True).stdout
s = sh('test=7 n=20000 k=500 cm=4e12 s=100 trials=8000 wb=1e27 fi=1 q=.45'); x = float(re.search(r'warmth (\S+) share', s)[1]); r = float(re.search(r'rate (\S+)', s)[1])
ok(abs(x - 1) < .03 and abs(r - 1) < .02, f'gas at rest, q 0.45: warmth per touch over 1.5 s^2 q(2-q) {x:.4f}; meetings over K rho 200 km/s h {r:.4f}')
s = sh('test=8 n=20000 k=500 cm=1e13 q=.45 trials=60'); x = float(re.search(r'exp\(-1/2\) (\S+)', s)[1]); ok(abs(x - 1) < .02, f'drag, q 0.45: speed kept by a cold stream over exp(-1/2) {x:.4f}')
out.write(f'KNOWN ANSWERS FOR STO2: {bad} FAIL\n'); print(bad, 'FAIL'); sys.exit(bad > 0)
