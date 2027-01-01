import sys
import numpy as np
import planeTC as pt
from planeTC import *
cl = Cloud(1, 100.); q = regular(cl, 1e-15*cl.ts0, rtol=1e-13, hmax=0.1); Tp, Cp = q['T'], q['C']; T = Tp+1.; CA, CB = 4.85125797, 5.08571550
for rl in (1e-2, 3e-3, 2e-3):
    pt.RLOW = rl
    for f in (0.02, 0.14, 0.26, 0.38, 0.5): show(cl, T, 'f=%g'%f, CA+f*(CB-CA))
