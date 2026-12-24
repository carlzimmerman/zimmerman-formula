"""WBM13: redness, RUWE and brightness of the redder / worse / brighter star of each pair, kept for the cuts.   python3 -B wbm13_red.py"""
from wbm13_model import *
tr = track(); S = np.load(os.path.join(EXT, "wbm11/stars.npz")); D = {}
for l in ("U", "R", "N"): o = stars(l, S, tr); D[l + "_red"] = np.fmax(o["x"][:, 0], o["x"][:, 1]); D[l + "_ruwe"] = np.maximum(o["p"]["st"]["ruwe1"], o["p"]["st"]["ruwe2"]); D[l + "_MGmin"] = o["M"].min(1); D[l + "_gN"] = o["p"]["gN"]
np.savez(os.path.join(O13, "red.npz"), **D)
