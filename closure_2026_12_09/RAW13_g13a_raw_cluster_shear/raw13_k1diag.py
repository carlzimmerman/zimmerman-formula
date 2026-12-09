"""RAW13 post-result diagnostic of the K1 slope failure (not frozen; information only): (a) expected plant counts on the real
backgrounds at the 150 random positions, (b) Poisson plant on a flat background, (c) the real null stack per annulus."""
import importlib.util, sys, numpy as np, math
import os; spec = importlib.util.spec_from_file_location("f", os.path.join(os.path.dirname(os.path.abspath(__file__)), "raw13_fit.py")); F = importlib.util.module_from_spec(spec); spec.loader.exec_module(F)
PR = F.load(F.PROF); RN = [n for n in PR if n.startswith("RAND_")]
i = int(np.argmin(abs(F.SG - F.SREF)))
# (a) expected plant counts (no Poisson on the plant) on real backgrounds
it = F.prep_items(PR, RN)
tot = 0
for x in it:
    C = x["Cb"] + x["Kb"][i]; L, _ = F.ll_table(C, x["Xb"], x["Kb"]); tot = tot + L
j = np.unravel_index(np.argmax(tot), tot.shape); print("(a) expected plant on real bkg: s", F.SG[j[0]], "d", F.LG[j[1]])
# (b) Poisson plant on a smooth (flat) background equal to each position's mean
rng = np.random.default_rng(7); tot = 0
for x in it:
    B = x["Cb"][-1] / x["Xb"][-1]; C = rng.poisson(B * x["Xb"] + x["Kb"][i]).astype(float); L, _ = F.ll_table(C, x["Xb"], x["Kb"]); tot = tot + L
j = np.unravel_index(np.argmax(tot), tot.shape); print("(b) Poisson plant on flat bkg: s", F.SG[j[0]], "d", F.LG[j[1]])
# (c) real background radial shape at random positions: counts / (B X) per annulus (stacked)
num = sum(x["Cb"][:len(x["Cb"])] for x in it if len(x["Cb"]) == 9); den = sum(x["Cb"][-1] / x["Xb"][-1] * x["Xb"] for x in it if len(x["Cb"]) == 9)
print("(c) real null C / (B X) per annulus:", np.round(num / den, 3))
