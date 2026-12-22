"""a_compare.py : my program on the lane's own dense draws ('pack', DEPARTURES D14), key live over frozen, and the lowest lambda."""
import numpy as np
from a_layer import *
KAU=1000/206264.806
def pack(size, pull, count, seed, N, X=0.12, B=6000.):
    x = np.arange(N)*B/N; r = np.random.default_rng(seed); g = np.full(N, X); pr = lambda c: (x - c + B/2) % B - B/2
    for _ in range(count): c = r.uniform(0, B); g = g + pull*r.choice([-1, 1])*np.exp(-0.5*(pr(c)/size)**2)
    return g
def mix(count, pull, seed, N, X=0.12, B=6000.):
    x = np.arange(N)*B/N; r = np.random.default_rng(seed); g = np.full(N, X); pr = lambda c: (x - c + B/2) % B - B/2
    for _ in range(count): c, z, sg = r.uniform(0, B), 10*30**r.uniform(), r.choice([-1, 1]); g = g + pull*sg*np.exp(-0.5*(pr(c)/z)**2)
    return g
if __name__ == "__main__":
    lane = {(15,1.,1):1.1749,(15,1.,2):1.1131,(15,1.,3):0.9850,(30,1.,1):1.0438,(30,1.,2):1.0008,(30,1.,3):0.9993}
    for (sz,am,sd),ln in lane.items():
        for N in ((2400,4800) if sz==15 else (2400,)):
            s = Layer(pack(sz,am,20,sd,N), llo=6.978*KAU); s.prepare(); f = s.eig(False)[0][0]; l = s.eig(True)[0][0]; lo = s.eig(True,'SA',tol=1e-4)[0][0]
            print(f"pack {sz} pc {am} a0 draw {sd} N {N}: mine frozen {1+f:.4f} live {1+l:.4f} ratio {(1+l)/(1+f):.4f} | lane {ln:.4f} | lowest lambda {lo:+.4f}", flush=True)
