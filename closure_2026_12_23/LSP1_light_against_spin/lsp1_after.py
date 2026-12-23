"""LSP1 after the reading (no vote): is the repair applied; near and far sources by part; the simulated halos' own speed"""
from lsp1_grade import *
F = Lenses("field"); T = F.T["law canonical"]; I, O, R = F.raw["dec_"]; z, q = F.z[I], F.cl[I]
H_ = N.hidden(O, R, z, np.where(q == 0, 0, 1)); O2, E = N.repair(O, R, z, q, H_); print("H", H_.round(3)); print("factor, class 5, bins 1 to 4, rings 45 to 300:", *[E[5, b][2:7].round(3) for b in range(4)]); print("class 0:", *[E[0, b][2:7].round(3) for b in range(4)])
a, b = F.Q["main", "dec_"][1], F.Q["norep", "dec_"][1]; print("sums differ:", bool((a[:, 0] != b[:, 0]).any()), "DECADE main, no repair", *(f"{F.amp(T, skies=SKY[1:], tag=t, err=False):.4f}" for t in ("main", "norep")), "both skies", *(f"{F.amp(T, tag=t, err=False):.5f}" for t in ("main", "norep")))
for nm, cl in (("all", None), ("below 10.6", LOW), ("above 10.6", HIGH)):
    n, f = (F.amp(T, cl, skies=SKY[1:], tag=t) for t in ("near", "far")); d = f[0] - n[0]; print(f"DECADE near {n[0]:.2f} +- {n[1]:.2f}, far {f[0]:.2f} +- {f[1]:.2f}, near less far {-d:+.2f} +- {np.hypot(n[1], f[1]):.2f}")
x = [F.amp(T, skies=SKY[1:], tag=t, comp=1) for t in ("near", "far")]; print("cross shear near, far", *(f"{u:+.2f} +- {v:.2f}" for u, v in x))
