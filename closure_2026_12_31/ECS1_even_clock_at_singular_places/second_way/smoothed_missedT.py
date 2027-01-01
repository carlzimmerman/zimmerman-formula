"""Smallest cores in smoothed_centre.out: T itself is missed by double precision.  Compare C with C_B at the T actually hit."""
import re
from q4_main import setup, solveB
cl = None
for L in open('smoothed_centre.out'):
    m = re.match(r'n=(\d) b=100 T-T_p=(\S+):', L)
    if m: n = int(m.group(1)); cl, Tp, Cp, _ = setup(n, 100.); print('n=%d T-T_p=%s'%(n, m.group(2))); continue
    m = re.search(r'\(([+-]\d+) e-folds.*C=(\S+)\s+C-C_B=(\S+)\s+T-T_p=(\S+)', L)
    if m and int(m.group(1)) >= 10:
        C, t = float(m.group(2)), float(m.group(4)); CB = solveB(cl, Tp+t)[1]['C']; print('   core %s e-folds inside: T-T_p hit %.8f, C - C_B(that T) = %+.1e (was %s at the wanted T)'%(m.group(1), t, C-CB, m.group(3)))
