"""ODF1, beside the table (shape word, condition b): negative cold cells on the WHOLE grid, all five rows, both footings,
and the cold density at the Sun. Writes odf1_positivity.out. Information only; kappa = 1/2, 5.41, L* FITTED; never pooled."""
import sys, os, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, odf1_solver as S, odf1_table as T
gr = S.SphGrid(1); out = []
for foot in S.FOOT:
    for lab, tag, rho in S.baryon_rows():
        M, sN, sT, FN, FT = T.run_row(gr, rho, foot); cm = T.cold_mass(gr, M, sT); cN = T.cold_mass(gr, M, sN)
        iR = np.argmin(np.abs(gr.rc - S.R0))
        out.append(f"{foot:9s} {lab:13s} negative cold cells {int((cm < 0).sum())} of {cm.size}; most negative / largest {min(cm.min(), 0) / cm.max():.1e}; "
                   f"cold mass r < 30 kpc {4 * math.pi * cm[gr.rc < 30].sum():.3e} Msun, baryons {4 * math.pi * M[gr.rc < 30].sum():.3e}; "
                   f"Newton-field residual {4 * math.pi * np.abs(cN).sum():.1e} Msun; cold density at R0 in the plane {cm[iR, 0] / gr.V[iR, 0] / 1e9:.4f} Msun/pc^3")
        print(out[-1], flush=True)
open(os.path.join(HERE, "odf1_positivity.out"), "w").write("\n".join(out) + "\n")
