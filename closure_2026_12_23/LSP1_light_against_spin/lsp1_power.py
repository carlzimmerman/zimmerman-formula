"""LSP1 power: from random points only (the signal round the discs is not read). Amplitude of a forecast T: sum w Tm dS / sum w Tm T, Tm = the law's light of the disc's ordinary mass (free of its speed)"""
from lsp1_lib import *; D = table(); ok, hv = lone(D); print("offsets", np.load(S + "/near.npz")["off"].round(3), "lone", {k: f"{ok[D.kind == k].sum()} of {(D.kind == k).sum()}" for k in ("radio", "optical")}); Q = load_sums(D); U = np.load(S + "/um.npz"); eb = U["eb"]; um = np.log(np.array([np.mean([U[f"{i}_{a}"].sum(0) for a in range(3)], 0) for i in range(len(eb) - 1)]))
lm = D.lms.values - np.where(D.kind == "optical", .0, 0.); x = np.clip((lm - eb[0] - .1) / .2, -2, len(eb) - 2.001); i = np.clip(np.floor(x).astype(int), 0, len(eb) - 3); TH = np.exp((1 - (x - i))[:, None] * um[i] + (x - i)[:, None] * um[i + 1])
for ft in FT:
    TV, TM = lawlight(lawmass(D, ft), ft), lawlight(D.mb.values, ft)
    for nm, sel in (("all", np.ones(len(D), bool)), ("lone", ok), ("lone radio", ok & (D.kind == "radio").values), ("lone optical", ok & (D.kind == "optical").values)):
        for r0, r1 in ((0, 7), (0, 3), (3, 7)):
            nu, de, dh = [], [], []
            for sk, (I, O, R) in Q.items():
                k = sel[I]; J = I[k]; r = slice(r0, r1); w = O.sum(0)[k][:, 2, r]; f = R.sum(1)[:, k][:, :, :, r]; W = f[:, :, 2]; e = f[0, :, 0] - 0 * W[0]
                nu.append((TM[J][:, r] * (f[0, :, 0] / 12)).sum(1)); de.append((w * TM[J][:, r] * TV[J][:, r]).sum(1)); dh.append((w * TM[J][:, r] * TH[J][:, r]).sum(1))
            nu, de, dh = map(np.concatenate, (nu, de, dh)); s = np.sqrt((nu ** 2).sum() * 12) / de.sum(); print(f"{ft:9s} {nm:12s} rings {r0}-{r1}: n {sel.sum()}, error of light over spin {s:.3f}; simulated halos would read {dh.sum() / de.sum():.3f}: apart by {(1 - dh.sum() / de.sum()) / s:+.1f} errors", flush=True)
