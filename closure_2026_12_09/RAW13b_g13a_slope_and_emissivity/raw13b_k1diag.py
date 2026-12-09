"""RAW13b post-result diagnostic of the K1 slope plant (not frozen; information only), as RAW13's raw13_k1diag.py on the
RAW13b profiles (own-detection masks, 3 R500 neighbour masks, 300 random positions >= 60 arcmin, King PSF):
(a) expected plant counts on the real backgrounds, (b) Poisson plant on a flat background, (c) the real null stack per
annulus, for the own-detection 1 arcmin mask and the DR1 mask, (d) the plant's share of the counts per annulus."""
import importlib.util, sys, numpy as np, math
import os; spec = importlib.util.spec_from_file_location("f", os.path.join(os.path.dirname(os.path.abspath(__file__)), "raw13b_fit.py")); F = importlib.util.module_from_spec(spec); spec.loader.exec_module(F)
PR = F.load(F.PROF); RN = [n for n in PR if n.startswith("RAND_")]
for st in (F.SREF, 2.0):
    i = int(np.argmin(abs(F.SG - st)))
    it = F.prep_items(PR, RN)
    tot = 0
    for x in it:
        C = x["Cb"] + x["Kb"][i]; L, _ = F.ll_table(C, x["Xb"], x["Kb"]); tot = tot + L
    j = np.unravel_index(np.argmax(tot), tot.shape); print(f"s_true {st:.3f} (a) expected plant on real bkg: s", F.SG[j[0]], "d", F.LG[j[1]], flush=True)
    rng = np.random.default_rng(7); tot = 0
    for x in it:
        B = x["Cb"][-1] / x["Xb"][-1]; C = rng.poisson(B * x["Xb"] + x["Kb"][i]).astype(float); L, _ = F.ll_table(C, x["Xb"], x["Kb"]); tot = tot + L
    j = np.unravel_index(np.argmax(tot), tot.shape); print(f"s_true {st:.3f} (b) Poisson plant on flat bkg: s", F.SG[j[0]], "d", F.LG[j[1]], flush=True)
for m in (1.0, "dr1", 0.0):
    it = F.prep_items(PR, RN, mask=m)
    num = sum(x["Cb"] for x in it if len(x["Cb"]) == 9); den = sum(x["Cb"][-1] / x["Xb"][-1] * x["Xb"] for x in it if len(x["Cb"]) == 9)
    print(f"(c) mask {m}: real null C / (B X) per annulus ({sum(len(x['Cb']) == 9 for x in it)} positions):", np.round(num / den, 3), flush=True)
it = F.prep_items(PR, RN); i = int(np.argmin(abs(F.SG - F.SREF)))
kk = sum(x["Kb"][i] for x in it if len(x["Cb"]) == 9); cc = sum(x["Cb"] for x in it if len(x["Cb"]) == 9)
print("(d) plant (s 2.777, f 1) / real counts per annulus:", np.round(kk / cc, 4))
