"""LGR2B: LGR1B's program with the final law of meetings (GWP14) in place of GWP13's. See PLAN.md. Units: kpc, Gyr, 1e12 Msun."""
import os, sys, subprocess, ctypes as C
sys.dont_write_bytecode = True
TH_ = ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS')
for q in TH_: os.environ[q] = '1'
import numpy as np
with np.errstate(all="ignore"): np.ones((64, 64)) @ np.ones((64, 64))      # sets the thread count
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'closure_2026_12_23', 'LGR1B_blind_groups_from_galaxies'))
import lib, run as R1
from lib import *
HERE = os.path.dirname(os.path.abspath(__file__)); EXT = os.path.join(REPO, '_external_data', 'lgr2b')
for q in TH_: os.environ[q] = '1'
class Tree(lib.cKDTree):                           # one thread; the answers are the same
    def query(s, x, k=1, **kw): kw['workers'] = 1; return super().query(x, k, **kw)
lib.cKDTree = Tree
SO2 = os.path.join(EXT, 'touch.so'); CS2 = os.path.join(HERE, 'touch.c')
if not os.path.exists(SO2) or os.path.getmtime(SO2) < os.path.getmtime(CS2): _t = SO2 + str(os.getpid()); subprocess.check_call(['/usr/bin/clang', '-O2', '-shared', '-o', _t, CS2]); os.replace(_t, SO2)
CT = C.CDLL(SO2); K500, W900, QL = 500 / 200, 900 / 800, .15
class Final(lib.Run):
    """k, wb in units of GWP13's 200 cm^2/g and 800 km/s; q: share of w lost at a touch; still: take the spreading out of w"""
    q, still, slip = QL, True, 0
    def __init__(s, *a, k=K500, wb=W900, **kw):
        s.cnt = np.zeros((2, 3)); s.last = {}; super().__init__(*a, k=k, wb=wb, **kw)   # cnt, light and heavy: the odds drawn from, meetings drawn, the odds asked for by a count that knows nothing of the draw
    def meet(s, act, sync):
        """LGR1B's draw, line for line, with the count beside it"""
        full = sync and s.n % 5 == 0; act = act[act < s.nc]
        for hv in ((False, True) if full else (False,)):
            pool = np.where((s.heavy[:s.nc] == hv) & ~s.far[:s.nc] & (full | (s.rho > 1e-9)))[0]
            if len(pool) < 40: continue
            q = act[(s.heavy[act] == hv) & ~s.far[act]]
            if not full: q = q[s.rho[q] > 1e-9]
            if not full: q = q[s.rate * s.rho[q] * (s.t - s.tm[q]) > (.04 if sync else .1)]
            if not len(q): continue
            X = s.x[pool]; d, nb = lib.cKDTree(X).query(s.x[q], 33); m = s.m[pool[0]]; s.rho[q] = 31 * m / (4 / 3 * np.pi * d[:, 32] ** 3)
            if full and len(q) == len(pool):
                r = .5 * s.rate * s.rho[q].sum()
                if hv in s.last: s.cnt[int(hv), 2] += .5 * (r + s.last[hv][1]) * (s.t - s.last[hv][0])
                s.last[hv] = (s.t, r)
            od = .5 * s.rate * s.rho[q] * (s.t - s.tm[q]); s.tm[q] = s.t; k = od.astype(int); k += s.rng.random(len(q)) < od - k; I = np.repeat(np.arange(len(q)), k); s.cnt[int(hv), :2] += od.sum(), len(I)
            if not len(I): continue
            I = I[s.rng.permutation(len(I))]; J = pool[nb[I, 1 + s.rng.integers(0, 32, len(I))]]; I = q[I]; ok = s.calm[I] + s.calm[J] > 0; I, J = I[ok], J[ok]; s.collide(I, J)
    def collide(s, I, J):
        if not len(I): return
        Hz = H(s.z()) if s.cosmo and s.still else 0.; I, J = I.astype(np.int32), J.astype(np.int32); c0 = s.calm.copy(); s.kind = np.zeros(len(I), np.int32); p = lambda a, t: a.ctypes.data_as(C.POINTER(t)); D = C.c_double
        xc, vc = np.ascontiguousarray(s.x[:s.nc]), np.array(s.v[:s.nc], order='C')
        CT.touch(len(I), p(I, C.c_int), p(J, C.c_int), p(xc, D), p(vc, D), p(s.calm, C.c_ubyte), D(Hz), D(s.wb), D(s.q), int(s.slip), p(s.led, D), p(s.kind, C.c_int))
        s.v[:s.nc] = vc; g = np.where(c0 != s.calm)[0]; s.p[g] = 0
        if len(g): s.brk.append(np.c_[np.full(len(g), s.t), np.sqrt(((s.x[g] - s.cen) ** 2).sum(1))])
fold = R1.fn; fnew = lambda *a: os.path.join(EXT, '_'.join(str(q) for q in a) + '.npz')
END = 'LGR2B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 FITTED; footings never pooled'
def qratio(o, foot, key='body', last=41):
    a = o[key][-last:]; u = G / (A0[foot] * RAD ** 2); return (a[:, :2].sum(1) * u / Klaw(a[:, 2] * u)).mean(0)
