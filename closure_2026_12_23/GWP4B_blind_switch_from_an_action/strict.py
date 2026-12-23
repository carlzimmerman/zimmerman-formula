"""GWP4B known answer: switch at 1e7 against GWP3B's own sources, both in exact arithmetic (no -ffast-math, no fused operations). python3 strict.py -> strict.out"""
import subprocess
import model as M
from model import *
OLD = os.path.join(HERE, '..', 'GWP3B_blind_switch_at_own_speed'); out = open(os.path.join(HERE, 'strict.out'), 'w')
def say(x): print(x, flush=True); out.write(x + '\n')
FL = ['/usr/bin/clang', '-O2', '-ffp-contract=off']; R = {}
for t, d in (('old', OLD), ('new', HERE)):
    so, ga = os.path.join(EXT, f'strict_{t}.so'), os.path.join(EXT, f'strict_gal_{t}')
    subprocess.check_call(FL + ['-shared', '-o', so, os.path.join(d, 'shell.c')]); subprocess.check_call(FL + ['-o', ga, os.path.join(d, 'gal.c'), '-lm'])
    M.lib = C.CDLL(so); o = cluster('XCOP', 'canonical', 2., .35, .4, n=8000, no=2000, eta=.1, sc=1e7, fall=1)
    g = subprocess.run([ga] + 'mb=1e9 n=2500 rat=20 aa=1 tg=6 tau=2.5 tl=2 sc=1e7 fall=1 a0=9.3603e-11'.split(), capture_output=True, text=True).stdout.split(' M3=')[0].strip(); R[t] = (o, g)
a, b = R['old'], R['new']; e = max(np.abs(b[0][i] / a[0][i] - 1).max() for i in (0, 1)); ok = e <= 1e-9 and a[1] == b[1]
say(f'{"PASS" if ok else "FAIL"} switch at 1e7: cluster XCOP canonical 0.4, 8,000 + 2,000 shells: largest relative gap of K and b {e:.1e}; galaxy 1e9: printed lines {"the same" if a[1] == b[1] else "differ"}')
