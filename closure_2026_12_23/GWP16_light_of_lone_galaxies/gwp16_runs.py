"""GWP16 runs: GWP14's galaxy program and law, unchanged; the cold charge that falls in is X times the ordinary mass. python3 -W ignore -B gwp16_runs.py N
Kept in _external_data/gwp16: where every shell of cold charge stands today. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, time; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "GWP14_drag_and_breaking"))
from concurrent.futures import ProcessPoolExecutor, as_completed
from gwp14_lib import *; HERE = os.path.dirname(os.path.abspath(__file__)); B16 = T.ROOT + "/_external_data/gwp16"; os.makedirs(B16, exist_ok=True)
XS, AS, MS, LAW = (5.41, 8., 12.5, 20., 30., 60.), (.5, 1.), (1e10, 1e11), dict(k=75., wb=900., graze=.15); N0 = len(Q.REAL); Q.REAL.extend((X, a, (3., 1.5)) for X in XS for a in AS); index = lambda X, a: N0 + 2 * XS.index(X) + AS.index(a)
name = lambda f, M, X, a: "%s/%s_%g_%g_%g.npz" % (B16, f, M, X, a); tell_ = P.tell
def job(z):
    f, M, X, a = z; p = name(*z); t = time.time()
    if os.path.exists(p): return z, None
    keep = {}
    def tell(x, r, m, Rs): keep.update(r=np.array(r), m=np.array(m)); return tell_(x, r, m, Rs)
    P.tell = tell; o = galaxy(f, M, index(X, a), equal=1, **LAW); np.savez(p + ".tmp.npz", r=keep["r"], m=keep["m"], rr=o["rr"], d=o["d"], g=o["g"], R=o["R"], worst=o["worst"], on=o["on"], nbrk=o["nbrk"], sec=time.time() - t); os.replace(p + ".tmp.npz", p); return z, o
if __name__ == "__main__":
    J = [(f, M, X, a) for M in MS[::-1] for X in XS for a in AS for f in FT]; t = time.time(); n = 0
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for z in as_completed([ex.submit(job, j) for j in J]):
            z, o = z.result(); n += 1
            if o: print("%2d of %d, %5.0f s | %s %g Msun, X %g, growth %g: worst %+.4f at %.0f of %.0f kpc; broken %.2e" % (n, len(J), time.time() - t, *z, o["worst"], o["at"], o["R"], o["nbrk"]), flush=True)
