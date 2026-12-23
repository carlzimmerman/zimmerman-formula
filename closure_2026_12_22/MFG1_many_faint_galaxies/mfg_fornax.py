#!/usr/bin/env python3
"""MFG1, information only, not blind: the six clusters of the Fornax dwarf, the galaxy where the sinking puzzle began (not in MFG1's sample). Masses and projected distances as commonly quoted
(Mackey & Gilmore 2003; de Boer & Fraser 2016; Shao et al. 2021): known for years, so no word is given. The Milky Way's own pull on Fornax is ignored.
  python3 -B mfg_fornax.py       chance that a cluster is still seen beyond its present place after 10 Gyr, by start size. kappa = 1/2 FITTED. Adopts nothing."""
import numpy as np
import mfg_compare as mc
CL = [("1", 3.7e4, 1.60), ("2", 1.82e5, 1.05), ("3", 3.63e5, 0.43), ("4", 1.32e5, 0.24), ("5", 1.78e5, 1.43), ("6", 2.9e4, 0.27)]
S = dict(galaxies={"Fornax": dict(logM=7.45, eM=0.2, Re=0.78, eR=0.05, D=0.147, th=-1)}, clusters=[dict(gal="Fornax", V=-7.0, m=m, R=R, src="F", half=1e6, name=n) for n, m, R in CL])
for foot in ("canonical", "alt"):
    t = mc.Test(S, foot, cs=(0,), rin=0.0); idx = t.bins(); print(f"\n{foot}: start sizes {t.SS} effective radii (0.78 kpc)")
    for w in mc.W:
        L = t.ll(w, idx[None])[0]; far = np.array([[t.full[w][j, i][idx[j]:].sum() / t.full[w][j, i].sum() for i in range(len(t.SS))] for j in range(t.n)]); print(f"  {w}: -2 ln L " + " ".join("%.1f" % x for x in L) + f" (best {L.min():.1f} at {t.SS[L.argmin()]:g})")
        for (n, m, R), f in zip(CL, far): print(f"     cluster {n} ({m:.0e} Msun, {R:.2f} kpc): " + " ".join("%.3f" % x for x in f))
