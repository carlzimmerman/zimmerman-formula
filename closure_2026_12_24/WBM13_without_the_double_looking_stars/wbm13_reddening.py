#!/usr/bin/env python3
"""WBM13: how much redder than a single star of the same brightness are two stars seen as one, by mass ratio (made-up stars on our middle colour line).   python3 -B wbm13_reddening.py"""
from wbm13_model import *
sl = SL.track(); q = np.array([.2, .3, .4, .5, .6, .7, .8, .9, 1.]); print("mass ratio   ", q)
for M in np.arange(5, 10): print("MG %4.1f      " % M, redof(np.full(9, float(M)), q, sl).round(3))
