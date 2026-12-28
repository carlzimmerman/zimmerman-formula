"""Beside, no vote, written after the reading: reading two with the common shift of Virgo's discs taken off first (they turn a little faster than their like, which hides slow discs). python3 shift_off.py"""
import sys; sys.argv = ['x', 'none']
from discs import *
d = table(widths=True)
for f in A0:
    for col, how in (('W20', .2), ('W50', .5)):
        V, F = [q[(q[col] > 0).values].reset_index(drop=True) for q in sets(d, low=8.5)]; ev = miss(f, V, col, how); Q = miss(f, F, col, how)[like(V, F, 150)]; s = float(np.median(ev - np.median(Q, 1))); W_ = [ways(p, f, 'main', V, how) for p in ('one', 'two')]
        for n, e in (('as read', ev), (f'shift {s:+.3f} off', ev - s)): k = slow(e, Q); print(f'{f:9s} {col} {n:18s}: {k} slow; law {chance(Q).sum():.1f}; chance of so few under KIND {max(atmost(k, chance(Q, w["KIND"])) for w in W_):.1e}, PLAIN {max(atmost(k, chance(Q, w["PLAIN"])) for w in W_):.1e}')
