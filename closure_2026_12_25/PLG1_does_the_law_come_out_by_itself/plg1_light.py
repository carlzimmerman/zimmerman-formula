"""PLG1, step 1: the light round LSP1's lone star-forming galaxies, summed per survey, class of star mass, ring and patch of sky. Reads LSP1's stored, calibrated sums (read only); no fit, no speed.
Writes plg1_light.npz: S0 (weight times shear signal), S2 (weight), R0, R2 (the same towards random points), each [survey, class, ring, patch]; excess surface density = S0/S2 - R0/R2 in Msun/pc^2. Ring edges in kpc.
python3 -B -W ignore plg1_light.py      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys, numpy as np; sys.dont_write_bytecode = True
H = os.path.dirname(os.path.abspath(__file__)); L = os.path.join(H, "..", "..", "closure_2026_12_23", "LSP1_light_against_spin"); sys.path.insert(0, L); os.chdir(L)
import lsp1_grade as G
F = G.Lenses("field"); NC, NR, NP = 6, G.NR, 20; o = {k: np.zeros((2, NC, NR, NP)) for k in ("S0", "S1", "S2", "R0", "R2")}
for n, sk in enumerate(G.SKY):
    I, s, r = F.Q["main", sk]; c = F.cl[I]; ra = F.ra[I] if sk == "kids" else G.N.con(F.ra[I]); k0 = c >= 0; q = np.quantile(ra[k0], np.linspace(0, 1, NP + 1)[1:-1]); p = np.clip(np.searchsorted(q, ra), 0, NP - 1)
    for i in range(NC):
        for j in range(NP):
            k = (c == i) & (p == j); o["S0"][n, i, :, j], o["S1"][n, i, :, j], o["S2"][n, i, :, j] = s[k, 0].sum(0), s[k, 1].sum(0), s[k, 2].sum(0); o["R0"][n, i, :, j], o["R2"][n, i, :, j] = r[k, 0].sum(0), r[k, 2].sum(0)
x = [np.bincount(F.cl[F.cl >= 0], minlength=NC), np.array([np.mean(F.lm[F.cl == i]) for i in range(NC)]), np.array([np.mean(F.z[F.cl == i]) for i in range(NC)])]
np.savez(os.path.join(H, "plg1_light.npz"), ED=G.ED, RM=G.RM, EF=G.EF, n=x[0], lm=x[1], z=x[2], **o)
print("lenses per class", x[0], "mean log star mass", x[1].round(3), "mean redshift", x[2].round(3)); print("rings, kpc", G.ED)
