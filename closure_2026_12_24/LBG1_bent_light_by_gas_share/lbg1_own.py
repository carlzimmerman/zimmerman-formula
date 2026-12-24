"""LBG1 step 2b: LSP1's stored sums round discs with their own measured hydrogen, calibrated by LSP1's own class, put into one small file. Prints counts only."""
import sys, os; H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, "..", "..", "closure_2026_12_23", "LSP1_light_against_spin")); from lsp1_grade import *
F = Lenses("own"); D = F.d; k0 = F.ok & (D.kind == "radio").values & np.isfinite(D.x.values) & np.isfinite(D.mb.values); o = {}
for i, sk in enumerate(SKY): I, O, R = F.Q["main", sk]; k = k0[I]; o[f"I{i}"], o[f"O{i}"], o[f"R{i}"] = I[k], O[k], R[k]; print(sk, k.sum())
np.savez(os.path.join(E_, "lbg1", "own.npz"), z=D.z.values, ra=D.ra.values, lms=D.lms.values, lmhi=D.lmhi.values.astype(float), x=D.x.values.astype(float), M=D.mb.values, **o); print("x spread", D.x.values[k0].astype(float).std(), "mb", np.percentile(D.mb.values[k0], [5, 50, 95]), "z", np.median(D.z.values[k0]))
