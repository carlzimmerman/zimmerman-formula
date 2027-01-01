#!/usr/bin/env python3
"""TOR1, KB2 for touches with the cluster's charge: the cluster's random speed is set to nil in the table, so that the partner stands still and w is the bit's own speed; then every price can be read off the bit.
A bit let go must come out with v' = v (1 + s)/2, s^2 = 1 - 4 max(-H, 0)/w^2; one that cannot pay must still be calm.   python3 -B checks_c.py"""
import ctypes, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import tor1 as T
L = T.lib(6, 256, 16); T.setup(L, "P", True); L.tb[6] = 0.; P = T.P_; n = 200000; rng = np.random.default_rng(9); L.seed(ctypes.c_uint64(5))
for name, fac in (("paid", 1.), ("nil", 0.), ("dear", 1000.)):
    v = rng.normal(0, 1, (n, 3)); v *= (rng.uniform(100, 3000, n)/np.linalg.norm(v, axis=1))[:, None]; v0 = v.copy(); H = np.ascontiguousarray(rng.uniform(-4e5, 5e4, n)); st = np.ones(n, np.int8); held = np.zeros(n, np.int8); fr = np.zeros(n, np.int8); tch = np.zeros(n, np.int8); lg = np.array(rng.random(n) < .5, np.int8)
    hc = np.full(n, 1e9); z = [np.zeros(n) for _ in range(3)]; vr = np.full(n, 1e-9); z3 = np.zeros((n, 3)); z4 = np.zeros((n, 3)); R = np.full(n, 500.); cnt = np.zeros(4, np.int64)
    C = T.Ctx(*[P(q) for q in (v, H, z[0], hc, z[1], z[2], vr, z3, z4, R, st, held, fr, held, held, lg)], 1, 0, 1., 1., 1, fac); L.meet(n, ctypes.byref(C), None, None, T.cd(.3), P(cnt), P(tch))
    w = np.linalg.norm(v0, axis=1); co = 4*fac*np.maximum(-H, 0); go = tch == 3; s = np.sqrt(np.maximum(w*w-co, 0))/w; e = np.abs(v-v0*(.5*(1+s))[:, None]).max(1)/w; hit = tch > 0; can = (lg == 1) & (w*w >= co)
    left = hit & can & ~go; other = left & (st == 1)   # could pay and is still calm: must be none (broken by rule 8 in the same touch is allowed: then it paid that price)
    print(f"{'PASS' if e[go].max() < 1e-12 and not other.any() and not (go & ~can).any() and not (go & (lg == 0)).any() else 'FAIL'} {name}: {cnt[2]} touches, {go.sum()} let go, speed afterwards off by at most {e[go].max():.1e}; could pay and is still calm {other.sum()}; let go without the means {(go & ~can).sum()}, without leave {(go & (lg == 0)).sum()}; broken by rule 8 instead {(left & (st == 3)).sum()}")
