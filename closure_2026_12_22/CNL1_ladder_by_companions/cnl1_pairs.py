#!/usr/bin/env python3
"""CNL1 step 1: small companions round every lone lens of WFI7 (KiDS, DECADE) and round its simulated lone hosts. Counts only, no shear, no speed beyond the window. python3 -W ignore -B cnl1_pairs.py -> _external_data/cnl1/ (outside git), cnl1_pairs.out. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing"""
from cnl1_lib import *; import time; T0 = time.time(); O = []
def P(s): print(s, flush=True); O.append(s)
if __name__ == "__main__":
    c = cat(); lim = depth(c); P("depth, log star mass seen in 90 per cent: " + ", ".join(f"z {a:.3f} {b:.2f}" for a, b in list(zip(ZG, lim))[::3]))
    for nm in ("kids", "new"):
        L = lenses(nm); I, J, R, V = realpairs(c, L, lim); n = len(L["z"]); N, B = count(I, R, V, n); np.savez(os.path.join(XC, f"pairs_{nm}.npz"), I=I, J=J, R=R.astype("f4"), V=V.astype("f4"), lmj=c["lm"][J].astype("f4"), n=n); g = L["lm"] - np.interp(L["z"], ZG, lim)
        for k in range(NC): m = L["kl"] == k; P(f"{nm} class {k}: lenses {m.sum():,}, seen at least 0.15 / 0.5 / 1.0 dex below the host {np.mean(g[m] > .15):.2f} / {np.mean(g[m] > .5):.2f} / {np.mean(g[m] > 1):.2f}; companions per lens {N[m].mean():.2f}, background {B[m].mean():.2f}; share with 0, 1, 2, 3+: " + " ".join(f"{x:.2f}" for x in (np.mean(N[m] == 0), np.mean(N[m] == 1), np.mean(N[m] == 2), np.mean(N[m] > 2))) + f"; {time.time() - T0:.0f} s")
    g, h = base(); x = np.log10(g["obs_sm"].astype(float)); a = np.sort(x)[::-1]; sc = match(c, a); lm = tomass(x, sc).astype("f4"); P("star mass, simulation to DESI: " + ", ".join(f"{p:.2f} > {t:.2f}" for p, t in list(zip(*sc))[::8])); Pos, Vel = g["pos"][:, :3].astype(float), g["pos"][:, 3:].astype(float); F = np.load(os.path.join(STORE, "sim_2720.npz"))
    for i in range(NC):
        for ax in range(3): H = F[f"{i}{ax}_id"]; l2 = lm.copy(); l2[H] = F[f"{i}{ax}_lm"]; I, J, R, V = simpairs(Pos, Vel, l2, H, ax); np.savez(os.path.join(XC, f"simpairs_{i}{ax}.npz"), I=I, J=J, R=R, V=V, lmj=lm[J]); P(f"simulation class {i} axis {ax}: hosts {len(H):,}, partners {len(I):,}; {time.time() - T0:.0f} s; host star mass here less WFI7's {np.median(lm[H] - F[f'{i}{ax}_lm']):+.3f}")
    np.savez(os.path.join(XC, "scale.npz"), lim=lim, p=sc[0], t=sc[1]); open(os.path.join(HC, "cnl1_pairs.out"), "w").write("\n".join(O) + "\n")
