"""Are there other windows of C, far from [C_A, C_B], whose slices end at p?  Same fate map, C out to 1e5 times the width of the window on both sides, and a dense scan across it."""
import numpy as np, sys
from planeTC import *
from q4_main import setup, solveA, solveB
n = int(sys.argv[1]); cl, Tp, Cp, _ = setup(n, 100.)
short = {'centre line before p (cone point)': 'c', 'to p, hugging later rays': 'P', 'singular line R=0, shell r>0': 's'}
def fate(T, C):
    try: s = line(cl, T, C, rtol=1e-10)
    except Exception as e: return '!'
    return 'v' if s is None else short.get(s['kind'], '?')
for dT in [float(x) for x in sys.argv[2:]]:
    T = Tp+dT; CA = solveA(cl, T)[1]['C']; q = solveB(cl, T); CB = q[1]['C'] if q else CMAX; w = CB-CA
    lo = ''.join(fate(T, CA-w*10.0**k) for k in np.arange(5, -4.1, -0.5)); md = ''.join(fate(T, CA+w*f) for f in np.linspace(0.005, 0.995, 41)); hi = ''.join(fate(T, CB+w*10.0**k) for k in np.arange(-4, 5.1, 0.5))
    print('n=%d T-T_p=%-5g  C<C_A (1e5 w .. 1e-4 w below): %s   inside: %s   C>C_B (1e-4 w .. 1e5 w above): %s'%(n, dT, lo, md, hi)); sys.stdout.flush()
print('c = cone point on the centre line before p, P = ends at p along a later ray, s = singular line of a shell r>0, v = R=0 in the vacuum part')
