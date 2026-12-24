"""Step 3: the table of the forecast in x = Re/r_M, u = V/a0 and the breaking rate."""
from halolib import *
import sys, time
import pickle

XG = [0.12, 0.18, 0.27, 0.40, 0.60, 0.95]
UG = [0.034, 0.050, 0.075, 0.130]                   # kpc/(km/s)
GM_ = [0.25, 0.8, 1.6, 2.9]                         # 1/Gyr, main
GK_ = [0.10, 0.30, 0.66]                            # 1/Gyr, kind

if __name__ == "__main__":
    t = time.time()
    res = {}
    sets = [("main", 4, GM_), ("kind", 4, GK_), ("main", 1.5, [1.6, 2.9]), ("kind", 1.5, [0.3, 0.66])]
    for kind, n, gs in sets:
        js = []
        for a, x in enumerate(XG):
            for b, u in enumerate(UG):
                for c, gm in enumerate(gs):
                    js.append(job("%d_%d_%d" % (a, b, c), x, u, gm, main=(kind == "main"),
                                  T=(3.2, 5.3, 7.1) if kind == "main" else (3.2,)))
        o = run(js, n=n)
        nt = 3 if kind == "main" else 1
        F = np.empty((len(XG), len(UG), len(gs), nt, 2))
        for k, recs in o.items():
            a, b, c = map(int, k.split("_"))
            for d, r in enumerate(recs):
                F[a, b, c, d] = FS(r, n)
        res[(kind, n)] = dict(x=np.log(XG), u=np.log(UG), g=np.log(gs), F=F)
        pickle.dump(res, open(os.path.join(OUT, "grid.pkl"), "wb"))
        print("%s, index %g: %d runs, %.0f s" % (kind, n, len(js), time.time() - t))
        print("  F (whole, mean over the times) at the highest rate; rows x, columns u")
        for a, x in enumerate(XG):
            print("  %.2f  %s   | F_s %s" % (x, " ".join("%.3f" % v for v in F[a, :, -1, :, 0].mean(1)),
                                            " ".join("%.3f" % v for v in F[a, :, -1, :, 1].mean(1))), flush=True)
