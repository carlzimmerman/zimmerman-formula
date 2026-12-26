"""asked slopes, saved. usage: ask.py tag part of"""
import sys, numpy as np
from core import *
tag, p, of = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
cl, st, _ = places()

if tag != 'all':
    cl = cl[cl.main]
cl = cl.iloc[p::of]
kw, lk = {}, {}
if tag == 'size+': kw = dict(fsize=10**.1)
if tag == 'size-': kw = dict(fsize=10**-.1)
if tag == 'mass+': kw = dict(fmass=10**.1)
if tag == 'mass-': kw = dict(fmass=10**-.1)
if tag == 'draw2': kw = dict(seed=77)
if tag == 'nospin': lk = dict(sel=lambda z: int(z['sp']) == 1)
if tag == 'corot': lk = dict(sel=lambda z: int(z['sp']) == 0)
if tag == 'slow': lk = dict(sel=lambda z: z['q'] < 1.15)
if tag == 'fast': lk = dict(sel=lambda z: z['q'] >= 1.15)
if tag == 'allstars': lk = dict(vis=.9)
if tag == 'shallow': kw = dict(deep=1.2)
A, H = asked(cl, Lib('law' if tag == 'law' else 'lib1', **lk), seed=kw.pop('seed', 1) * 10 + p, **kw)
np.savez(EXT + '/ask_%s_%d.npz' % (tag, p), id=cl.id.values, A=A, H=H)
