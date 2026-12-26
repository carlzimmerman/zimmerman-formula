"""known answers. usage: known.py kind seed   (kind: tide, round, law, stray)"""
import sys
from core import *
kind, seed = sys.argv[1], int(sys.argv[2])
cl, st, _ = places(); cl = cl[cl.main].reset_index(drop=True)
lib = None if kind == 'round' else Lib('law' if kind == 'law' else 'lib2')
Y, C = sky(cl, st, 'tide' if kind == 'stray' else kind, lib, 100*seed+len(kind), stray=.15 if kind == 'stray' else 0.)
np.savez(EXT+'/sky_%s_%d.npz' % (kind, seed), Y=Y, C=C)
