"""SRT1, the theory's own halos with rarer touches: GWP16's galaxy program and GWP14's law of meetings, unchanged but for the drag K q, taken 1, 1/10, 1/30, 1/100 of its value, and none at all. Plenty of charge (20 times the ordinary mass), middle growth.
Here a halo that has not come to rest in time can be seen directly, with no formula of ours. No measured speed is read.
python3 -W ignore -B srt1_halos.py N      -> _external_data/srt1       Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, time; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_23", "GWP16_light_of_lone_galaxies"))
from concurrent.futures import ProcessPoolExecutor, as_completed
from gwp16_runs import *; HERE = os.path.dirname(os.path.abspath(__file__)); BS = T.ROOT + "/_external_data/srt1"; os.makedirs(BS, exist_ok=True); X, A = 20., 1.
JOBS = [("canonical", M, n) for n in (30, 0, 10, 100, 1) for M in (1e10, 1e11, 1e9)] + [("alt", M, n) for n in (30, 0, 10, 100, 1) for M in (1e10, 1e11)]
path = lambda f, M, n: "%s/%s_%g_%s.npz" % (BS, f, M, "none" if n == 0 else "1over%g" % n)
def job(z):
    f, M, n = z; p = path(*z); t = time.time()
    if os.path.exists(p): return z, None
    keep = {}
    def tell(x, r, m, Rs): keep.update(r=np.array(r), m=np.array(m)); return tell_(x, r, m, Rs)
    P.tell = tell; o = galaxy(f, M, index(X, A), equal=1, **{**LAW, "k": 0. if n == 0 else LAW["k"] / n}); np.savez(p + ".tmp.npz", r=keep["r"], m=keep["m"], rr=o["rr"], d=o["d"], g=o["g"], R=o["R"], worst=o["worst"], on=o["on"], nbrk=o["nbrk"], sec=time.time() - t); os.replace(p + ".tmp.npz", p); return z, o
if __name__ == "__main__":
    t = time.time(); k = 0
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for z in as_completed([ex.submit(job, j) for j in JOBS]):
            z, o = z.result(); k += 1
            if o: print("%2d of %d, %5.0f s | %s %g Msun, touches %s: worst %+.4f at %.0f of %.0f kpc" % (k, len(JOBS), time.time() - t, z[0], z[1], "none" if z[2] == 0 else "1/%g as often" % z[2], o["worst"], o["at"], o["R"]), flush=True)
    print("done, %d files" % len(os.listdir(BS)))
