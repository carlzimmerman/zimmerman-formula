"""GWP18 runs: GWP16's galaxy program unchanged, at more growth rates. python3 -W ignore -B gwp18_runs.py N   (64 runs that vote, then 8 beside with late ordinary matter) -> _external_data/gwp18
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, time; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_23", "GWP16_light_of_lone_galaxies"))
from concurrent.futures import ProcessPoolExecutor, as_completed
import gwp16_runs as R; from gwp16_runs import *; HERE = os.path.dirname(os.path.abspath(__file__)); B18 = T.ROOT + "/_external_data/gwp18"; os.makedirs(B18, exist_ok=True)
AN, XN, LATE = (.25, .7, 1.4, 2.8), (5.41, 8., 12.5, 20.), (6., 2.5); H = [(X, a, g) for X in XN for a in AN for g in ((3., 1.5), LATE)]; N1 = len(Q.REAL); Q.REAL.extend(H)
path = lambda f, M, X, a, g: "%s/%s_%g_%g_%g%s.npz" % (B18, f, M, X, a, "_late" if g == LATE else "")
def job(z):
    f, M, X, a, g = z; p = path(*z); t = time.time()
    if os.path.exists(p): return z, None
    keep = {}
    def tell(x, r, m, Rs): keep.update(r=np.array(r), m=np.array(m)); return tell_(x, r, m, Rs)
    P.tell = tell; o = galaxy(f, M, N1 + H.index((X, a, g)), equal=1, **LAW); np.savez(p + ".tmp.npz", r=keep["r"], m=keep["m"], rr=o["rr"], d=o["d"], g=o["g"], R=o["R"], worst=o["worst"], on=o["on"], nbrk=o["nbrk"], sec=time.time() - t); os.replace(p + ".tmp.npz", p); return z, o
if __name__ == "__main__":
    J = [(f, M, X, a, (3., 1.5)) for X in XN for a in AN for M in MS[::-1] for f in FT] + [(f, 1e10, X, a, LATE) for X in XN[:2] for a in (.7, 1.4) for f in FT]; t = time.time(); n = 0
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for z in as_completed([ex.submit(job, j) for j in J]):
            z, o = z.result(); n += 1
            if o: print("%2d of %d, %5.0f s | %s %g Msun, X %g, growth %g%s: worst %+.4f at %.0f of %.0f kpc" % (n, len(J), time.time() - t, *z[:4], ", late ordinary matter" if z[4] == LATE else "", o["worst"], o["at"], o["R"]), flush=True)
    print("done, %d files" % len(os.listdir(B18)))
