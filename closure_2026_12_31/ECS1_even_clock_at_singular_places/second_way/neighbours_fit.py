"""n=3: are the regular slices just BELOW the threshold b=31.3264 and family B just ABOVE it one smooth function of b at fixed T?  Extrapolate from below with rising order."""
import numpy as np, sys
from neighbours import regC, BC
for T in (62., 66.):
    lo = [(b, regC(b, T)[1]) for b in (30.4, 30.6, 30.8, 31.0, 31.2)]
    for b in (31.4, 31.6):
        r0, C, t = BC(b, T); row = []
        for k in (2, 3, 4, 5):
            x = np.array([p[0] for p in lo[-k:]])-b; y = np.array([p[1] for p in lo[-k:]])
            row.append(np.polyfit(x, y, k-1)[-1]-C)
        print('T=%g b=%.1f: C_B=%.9f ; (extrapolation of the regular slices below the threshold) - C_B, orders 1..4: %s'%(T, b, C, ' '.join('%+.2e'%x for x in row))); sys.stdout.flush()
