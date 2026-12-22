"""Question 3 again, forward, with stars drawn from equilibrium distribution functions (no Jeans equation anywhere).
Stars are drawn in each of the paper's distance bins, their velocity dispersions are measured, and the mass of the
family is refitted.  Then (b): a halo with free shape is tested by drawing stars in it."""
import sys, numpy as np
from scipy.optimize import minimize_scalar
from scipy.interpolate import CubicSpline
from mwlib import *
from dflib import DF
from s3_jeans_q3 import GR, V0
N = 120000
def particle_bins(dens, Phi, beta, seed, N=N):
    d = DF(dens, Phi, beta); out, err = {}, {}
    j = 0
    for key, E in BINS.items():
        for i, (a, b) in enumerate(E):
            j += 1; rng = np.random.default_rng(1000*seed+j)
            r, vr, v1, v2, w = d.draw(N, a, b, rng, nr=60, nv=400)
            out[(key, 'r', i)] = vr.std(); out[(key, 't', i)] = np.sqrt(0.5*(v1.var()+v2.var()))
    return out
def fit(obs, dens, beta, seed, grid):
    M50, Ms = [], []
    T = []
    for M in grid:
        mw = MW(M, v0=V0); T.append(particle_bins(dens, mw.Phi, beta, seed))
    keys = list(GR); L = np.log(grid)
    sp = {k: CubicSpline(L, [t[k] for t in T]) for k in keys}
    f = lambda l: sum(GR[k]*(sp[k](l)-obs[k])**2 for k in keys)
    r = minimize_scalar(f, bounds=(L[0], L[-1]), method='bounded', options=dict(xatol=1e-6)); return np.exp(r.x), r.fun
if __name__ == '__main__':
    part = int(sys.argv[1])
    combos = [(rd, b) for rd in (10., 15., 20.) for b in (0.6, 0.65, 0.7)]
    src = BPL(); mw0 = MW(5.41e11, v0=V0)
    for rd, b in combos[3*part:3*part+3]:
        obs = particle_bins(Formula(rd), mw0.Phi, b, seed=1)
        # self test: own density must return the input mass (different random stars)
        Ms, _ = fit(obs, Formula(rd), b, 2, np.array([4.6, 5.0, 5.4, 5.8, 6.3])*1e11)
        M1, chi = fit(obs, src, b, 3, np.array([5.6, 6.3, 7.0, 7.7, 8.4, 9.2])*1e11)
        a0, a1 = mw0, MW(M1, v0=V0); s0 = MW(Ms, v0=V0)
        print(f'rd={rd:.0f} beta={b:.2f}  own density gives back M50 {100*float(s0.M(50.)/a0.M(50.)-1):+.2f}%   source density: M200 {M1/1e11:.2f}e11, M50 {float(a1.M(50.))/1e11:.3f}e11  {100*float(a1.M(50.)/a0.M(50.)-1):+.1f}%  v_c(50) {float(a1.vc(50.)-a0.vc(50.)):+.1f} km/s', flush=True)
