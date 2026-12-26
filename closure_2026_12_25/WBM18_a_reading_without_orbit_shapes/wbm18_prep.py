"""WBM18: what one hidden star does. argv: set kind foot"""
from wbm18_known import *
s, k, f = sys.argv[1:4]; D = sample(s); (h, st), t = kicks(s, D, counts(), k, f); w = D["gN"] / W.A0[f] < 1; print(s, k, f, "added under a0 (Newton, law)", np.round(h[:, w].mean(1), 3), "rest", np.round(h[:, ~w].mean(1), 3), "| stays under the cut", np.round(st[:, w].mean(1), 3), np.round(st[:, ~w].mean(1), 3), "| in the tail", np.round(t[:, w].mean(1), 4), np.round(t[:, ~w].mean(1), 4), flush=True)
