"""PKW1: total masses of QX8's baryon parts against the catalogue, every galaxy (1.33 M_HI for gas; 3.6 um light at U = 1 for stars, bulge x 1)."""
import sys, os, warnings; warnings.filterwarnings("ignore")
import numpy as np, sparc as S
from multiprocessing import Pool
def one(i):
    q = S.Q8.load_sparc()[i]; g = S.Q8.grid_for(q, S.Q8.GRID); comp, ed, M = S.gas_weights(q, g, S.Q8.Dep(g)); m = q["meta"]; y = np.sign(q["Vgas"]) * q["Vgas"] ** 2
    return q["name"], M.sum() / (1.33e9 * m["MHI"]), 2 * (comp["Md"].sum() + comp["Mb"].sum()) / (1e9 * m["L36"]), float(np.sqrt(np.mean((comp["v2"]["gas"] - y) ** 2)) / max(np.abs(y).max(), 1e-9)), len(y), float(y.min()), m["RHI"] / q["R"][-1]
if __name__ == "__main__":
    with Pool(2) as p: r = p.map(one, range(175))
    a = np.array([x[1] for x in r]); b = np.array([x[2] for x in r]); e = np.array([x[3] for x in r]); L = []
    L.append("gas mass / (1.33 M_HI): 5, 16, 50, 84, 95 per cent = " + ", ".join(f"{x:.3f}" for x in np.percentile(a, [5, 16, 50, 84, 95]))); L.append("stars (U = 1) / L[3.6]: 5, 16, 50, 84, 95 per cent = " + ", ".join(f"{x:.3f}" for x in np.percentile(b, [5, 16, 50, 84, 95])))
    L.append("galaxies with gas mass off by more than a factor 2, stars by more than 1.5, or a gas curve missed by more than 10 per cent of its peak:")
    L += [f"  {i:3d} {x[0]:<12} gas {x[1]:.4g}  stars {x[2]:.3f}  gas curve rms/peak {x[3]:.3g}  points {x[4]}  least V|V| {x[5]:.0f}" for i, x in enumerate(r) if not .5 < x[1] < 2 or not 1 / 1.5 < x[2] < 1.5 or x[3] > .1]
    L.append("smooth bounded fit (used in the grade for UGC02953 only; the others are a sensitivity run):")
    for i, x in enumerate(r):
        if x[0] in S.TWICE:
            q = S.Q8.load_sparc()[i]; gr = S.Q8.grid_for(q, S.Q8.GRID); dep = S.Q8.Dep(gr); c, ed, M, inf = S.smooth_gas(q, gr, dep, S.Q8.components(q, gr, dep)); L.append(f"  {x[0]:<12} gas {inf['ratio']:.3f} of 1.33 M_HI, curve rms/peak {inf['rms']:.3f}, penalty {inf['lam']:.0e}, highest ring {inf['maxS']:.1f} Msun/pc^2")
    print("\n".join(L)); open(os.path.join(S.HERE, "gas_check.out"), "w").write("\n".join(L) + "\n")
