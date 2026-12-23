"""Step 3a: pair tables of the simulated sky, 13 seeds, DESI's five rows, for each set of speeds. python3 b3_skies.py asis|fast|strip ROW. -> sim_<speeds>_<row>.npz; desi_<row>.npz. Skies OUT and HALF are the ASIS tables with pairs dropped or weighted (every orphan still counts as a third galaxy)."""
from b0 import *
DR = [{}, dict(zmax=.10), dict(third=.6), dict(W=1500.), dict(desi=True)]
def base(kind):
    g = M.simbase()
    if kind == "asis": return g
    z = np.load(BIG + "/gal.npz"); f = np.load(BIG + ("/ratio.npz" if kind == "fast" else "/strip.npz"))["f"]; V = g["V"].astype(float); o = z["orph"]; V[o] = z["Vh"][o] + f[o, None] * z["dv"][o]; return dict(g, V=V.astype("f4"))
if __name__ == "__main__":
    kind, r = sys.argv[1], int(sys.argv[2]); g = base(kind); M.simbase = lambda: g; o = DR[r]
    if kind == "asis" and not os.path.exists(BIG + f"/desi_{r}.npz"): D = M.desi(**o); np.savez(BIG + f"/desi_{r}.npz", **D)
    if r == 4: sys.exit()                                        # the simulated sky of the last row is the main row's
    T = {}
    for k in range(13):
        if k == 1: continue                                      # draws 0 and 1 share the simulated sky of seed 1, as in WGH1
        S = M.sim(seed=max(k, 1), **o)
        for c in ("R", "dv", "l1", "l2", "a", "b", "d"): T[f"{c}{k}"] = S[c]
    np.savez(BIG + f"/sim_{kind}_{r}.npz", W=S["W"], **T); print(kind, r, "done", len(S["R"]))
