#!/usr/bin/env python3
"""EFT1 inventory: what uniform-field and tidal regressors exist on disk, for how many SPARC galaxies.
Forms NO residual (no g_obs is read: the SPARC master table only).  Regressor-only correlations are printed.
Usage (repo root): nice -n 17 python3 -B <this>  -> eft1_inventory.out"""
import os, sys, math
sys.dont_write_bytecode = True
import numpy as np
from scipy.stats import spearmanr
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import eft1_env as E

keys = ("T", "D", "eD", "fD", "Inc", "eInc", "L36", "eL36", "Reff", "SBeff", "Rdisk", "SBdisk", "MHI", "RHI", "Vflat", "eVflat", "Q")
meta = {}
for line in open(os.path.join(E.REPO, "real_research", "data", "SPARC_Lelli2016c.mrt")):
    tok = line.split()
    if len(tok) != 19: continue
    try: meta[tok[0]] = dict(zip(keys, [float(t) for t in tok[1:18]]))
    except ValueError: pass
rot = {f.replace("_rotmod.dat", "") for f in os.listdir(os.path.join(E.REPO, "real_research", "data", "sparc_data")) if f.endswith("_rotmod.dat")}
names = sorted(n for n in meta if n in rot)
L = []
def P(s=""): print(s); L.append(s)
P(f"SPARC master table rows {len(meta)}; with rotmod files {len(names)}")
C = E.chae(); ch = [n for n in names if n in C]
P(f"Chae+2021 Table 3 rows {len(C)}; matched to SPARC names {len(ch)}; unmatched {sorted(set(C) - set(names))}")
und = [n for n in ch if meta[n]['Q'] <= 2 and meta[n]['Inc'] >= 30]
P(f"  of these Q<=2 and i>=30: {len(und)}; Q=3: {sum(meta[n]['Q']==3 for n in ch)}; i<30: {sum(meta[n]['Inc']<30 for n in ch)}")
eps = E.perside()
ps = {n: eps[n] for n in names if n in eps}
P(f"per-side asymmetry on disk (vE11 signed / P16 unsigned) for SPARC galaxies: {len(ps)}; in Chae set: {sum(n in ps for n in ch)};"
  f" eps > 0.10 in Chae set: {sorted(n for n in ch if n in ps and ps[n][1] > 0.10)}")
K, H0 = E.kt_env(names, meta)
P(f"KT2017 proxy: H0 from catalogue groups {H0:.2f} km/s/Mpc; defined for {sum(K[n]['kt'] for n in names)} SPARC galaxies "
  f"(KT2017 match, flag OK, D <= {E.DMAX_SPARC} Mpc); members {sum(K[n]['member']==1 for n in names if K[n]['kt'])}")
both = [n for n in ch if K[n]["kt"]]
P(f"Chae AND KT proxy: {len(both)} (undisturbed cut: {sum(n in und for n in both)}); members among them {sum(K[n]['member']==1 for n in both)}")
a = lambda key, S, src: np.array([src[n][key] for n in S])
Um, Un, eUm = a("U_max", ch, C), a("U_no", ch, C), a("eU_max", ch, C)
P(f"log e_N maxclu: range {Um.min():.3f} .. {Um.max():.3f}, sd {Um.std():.3f}, median error {np.median(eUm):.3f} dex; "
  f"noclu - maxclu median {np.median(Un-Um):+.3f}, sd {np.std(Un-Um):.3f}; Spearman(maxclu, noclu) {spearmanr(Um, Un)[0]:.3f}")
P(f"  ratio of the table's spread to its own error: sd/median err = {Um.std()/np.median(eUm):.2f} "
  f"(reliability var_true/var_obs ~ {max(0, 1-np.mean(eUm**2)/Um.var()):.2f})")
if both:
    Ub = a("U_max", both, C); Uk = a("U_kt", both, K); Tk = a("T_kt", both, K); lD = np.log10([meta[n]["D"] for n in both])
    for lab, x, y in (("U_chae_max vs U_kt", Ub, Uk), ("U_chae_max vs T_kt", Ub, Tk), ("U_kt vs T_kt", Uk, Tk),
                      ("U_chae_max vs log D", Ub, lD), ("T_kt vs log D", Tk, lD)):
        P(f"  Spearman {lab}: {spearmanr(x, y)[0]:+.3f} (Pearson {np.corrcoef(x, y)[0,1]:+.3f})")
    r = np.corrcoef(Ub, Tk)[0, 1]; P(f"  VIF for (U_chae_max, T_kt) alone: {1/(1-r*r):.2f}")
    r = np.corrcoef(Uk, Tk)[0, 1]; P(f"  VIF for (U_kt, T_kt) alone: {1/(1-r*r):.2f}")
    P(f"  U_kt (log m/s^2) range {Uk.min():.2f} .. {Uk.max():.2f}; as log e_N in Chae units: {np.median(Uk-math.log10(E.A0_CHAE)):.2f} median; T_kt range {Tk.min():.2f} .. {Tk.max():.2f}")
open(os.path.join(HERE, "eft1_inventory.out"), "w").write("\n".join(L) + "\n")
