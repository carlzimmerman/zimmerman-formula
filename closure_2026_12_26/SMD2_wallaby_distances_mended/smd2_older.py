"""SMD2, after the fact, no word: how much do WALLABY's wrong distances move the older gas-share readings? The ring store of RGO1 (443 discs, 56 of them WALLABY; EQP1, RGO1, DSP1, OSW1, LTG1, SRT1, STW1, PLG1 and SMD1's J read it), last ring, SMD1's line, with the distances as stored and mended.
nice python3 -W ignore -B smd2_older.py      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import sys; sys.dont_write_bytecode = True
import smd2 as Z; S, np, L10 = Z.S, Z.np, Z.L10
B = S.before(); G = Z.mend(B); W = B["set"] == "oldWal"; far = np.array([n in Z.T and float(Z.T[n]["v_sun"]) >= 2000 for n in B["name"]]); lone = lambda X, f, k: S.fit(S.cut(X, k), (L10(np.maximum(X["V"], 1.)) - S.base(X, f))[k], np.maximum(X["V"][k], 5.), f)[0]
ok = (B["inc"] >= 30) & (B["inc"] <= 85); print("discs in the store, not interacting: %d, of them WALLABY %d (%d below 2000 km/s)" % (len(W), W.sum(), (W & ~far).sum()))
for t, k in (("all masses", ok), ("all masses, WALLABY alone", ok & W), ("below 5e9 suns as stored", ok & (B["log_m"] < S.CUT)), ("below 5e9 suns, WALLABY alone", ok & W & (B["log_m"] < S.CUT))):
    for f in S.FOOT:
        a, b = lone(B, f, k), lone(G, f, k); r = np.random.default_rng(2); i0 = np.where(k)[0]; d = [(lambda i: (lone(B, f, i), lone(G, f, i)))(r.choice(i0, len(i0))) for _ in range(200)]; d = np.array(d); print("%-32s %-9s n %3d  slope as stored %+.4f +- %.4f, mended %+.4f; change %+.4f +- %.4f" % (t, f, k.sum(), a, d[:, 0].std(), b, b - a, (d[:, 1] - d[:, 0]).std()))
y = {f: (L10(B["V"]) - S.base(B, f), L10(G["V"]) - S.base(G, f)) for f in S.FOOT}
for f in S.FOOT: print("middle miss of the store's WALLABY discs, %s: as stored %+.4f, mended %+.4f" % (f, np.median(y[f][0][W]), np.median(y[f][1][W])))
