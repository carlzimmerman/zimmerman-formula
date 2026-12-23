"""OFC2 step 2: what the count needs and what holds no verdict. python3 -B ofc2_model.py map | null <footing> <n>
map: the n = 1 clock equal to every other shape, in a galaxy and between galaxies. null: offset and spread of A for planted standing halos of the same n and P (OFC1's errors, 300 draws).
-> ofc2_model/*.npz. kappa = 1/2, 5.41 and L* FITTED; footings never pooled. information only; adopts nothing; changes no gate word"""
from ofc2_core import *; OUT = os.path.join(HERE, "ofc2_model"); os.makedirs(OUT, exist_ok=True)
if sys.argv[1] == "map":
    o = mapping(); z = {f"{f}|{n}|{k}": o[f, n, k] for f in FT for n in NS for k in ("half", "edge", "four", "outer")}
    for f in FT: z.update({f"raw|{f}|{k}": v for k, v in o[f, "raw"].items()})
    np.savez(OUT+"/map.npz", PG=PG, **z)
else:
    f, n = sys.argv[2], float(sys.argv[3]); N = null(load(), A0[f], n); np.savez(f"{OUT}/null_{f}_{n:g}.npz", off=N["off"], sd=N["sd"], ok=N["ok"], edge=N["edge"], clean=N["clean"], node_off=N["node_off"], node_sd=N["node_sd"], nodes=NODES[n])
    print(f, n, "usable halos", int(N["ok"].sum()), "of", N["ok"].size, "; largest A without errors", round(float(np.nanmax(N["clean"])), 4), flush=True)
