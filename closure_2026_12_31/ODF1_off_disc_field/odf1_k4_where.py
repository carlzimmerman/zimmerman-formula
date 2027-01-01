"""ODF1, information after K4: where the largest change between the base grid and the grid twice as fine sits
(McMillan row, canonical). Recomputes both; writes odf1_k4_where.out. Moves no word."""
import sys, os; sys.dont_write_bytecode = True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, odf1_solver as S, odf1_table as T
lab, tag, rho = S.baryon_rows()[0]; a0 = S.A0["canonical"]; out = []
res = {}
for f in (1, 2):
    gr = S.SphGrid(f); _, _, _, _, FT = T.run_row(gr, rho, "canonical"); res[f] = FT(T.RG, T.ZG)
for c, name in ((0, "g_R"), (1, "g_z")):
    m = np.abs(res[1][c]) >= 0.05 * a0; d = np.where(m, np.abs(res[2][c] / res[1][c] - 1), 0)
    i, j = np.unravel_index(np.argmax(d), d.shape)
    out.append(f"{name}: max change {d[i, j]:.2e} at R {T.RT[i]:.1f}, z {T.ZT[j]:.1f} kpc; share of entries above 0.5 %: {(d > 0.005).mean():.3f}; median {np.median(d[m]):.1e}")
    for zz in (0.0, 0.1, 0.2, 0.5, 1.1, 2.0, 3.0):
        jj = int(np.argmin(np.abs(T.ZT - zz))); out.append(f"   z {zz}: max over R {d[:, jj].max():.2e}")
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "odf1_k4_where.out"), "w").write("\n".join(out) + "\n"); print("\n".join(out))
