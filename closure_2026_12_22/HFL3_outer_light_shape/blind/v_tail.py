"""After the fact: how much of the predicted f comes from flattened light beyond X half-light radii (F = 1 inside). usage: as v_predict.py"""
import v_predict as V
b = V.cells('A', 'canonical', out=1.); m = lambda a, s: (V.W*a)[:, s].sum()/V.W[:, s].sum()
for X in (6., 10., 20.):
    c = V.cells('A', 'canonical', out=(0., X, X*1.001)); print('share of f from light beyond', X, 'half-light radii:', [(l, round(1-m(c, s)/m(b, s), 2)) for l, s in V.SEL])
