#!/usr/bin/env python3
"""SLQ1, amount AX: could any amount do it? Share free at each lens mass, least G11a at each reach, Milky Way kept off FAILS.     nice -n 10 python3 -W ignore -B slq1_ax.py -> slq1_ax.json, .out
Reading W (the missing part is not seen by the lenses). Cap: the largest share (steps of 1/64) at which the Milky Way's word is not FAILS, for every lump within 0.3 dex of the Milky Way's. If even no cold component FAILS with Brooks et al.'s votes, the cap is found without them and the row stays failed. Information only."""
from slq1_lib import *
from scipy.optimize import lsq_linear
OUT, RES = [], {}
def P(s): print(s, flush=True); OUT.append(s)
W = L.mw(); PUB = list(W["pub"]); BR = [json.load(open(os.path.join(REPO, "closure_2026_12_21", "SWP1_every_paper_since_gaia_dr4", f"swp1_brooks_cut{i}.json"))) for i in (1, 2, 3)]; LMW = float(np.mean(L.lump_gal(W["Mb"]))); C = np.linalg.cholesky(L.PK).T; BAND = np.abs(np.log10(L.LL / LMW)) < 0.3; rk = np.maximum(L.RG, 1e-9)[None] * 1e3
def word(f, s, p, br): W["pub"] = PUB + (BR if br else []); return L.milkyway(L.puffed(lambda M, k: s, float(p)), f)["word"]
P(f"AX: the Milky Way's lump {LMW:.2e} Msun; {BAND.sum()} of {len(L.LL)} lens masses within 0.3 dex of it")
for f in FEET:
    br = word(f, 0.0, 1, True) != "FAILS"; P(f"[{f}] law alone in the Milky Way with Brooks et al.: {word(f, 0.0, 1, True)}, without: {word(f, 0.0, 1, False)}; cap found {'with' if br else 'without'} them"); cap = {}
    for p in (1, 2, 3, 4, 5):
        lo, hi = 0.0, 1.0
        if word(f, 1.0, p, br) != "FAILS": lo = 1.0
        else:
            for _ in range(6): m = 0.5 * (lo + hi); lo, hi = (m, hi) if word(f, m, p, br) != "FAILS" else (lo, m)
        cap[p] = lo
    P(f"[{f}] largest share the Milky Way allows at puff 1 / 2 / 3 / 4 / 5: " + " / ".join(f"{cap[p]:.2f}" for p in cap))
    for Re in REACH[f]:
        m0 = L.lens_vec(-extra(L.LMB[:, None], rk, f) * (rk > Re), f); best = None; row = []
        for p in cap:
            a = L.ev(L.puffed(lambda M, k: 1.0, float(p)), L.LL[:, None], rk, "lens") * CF * L.LUMPL; V = np.einsum("aik,ak->ai", L.RESP[f], np.diff(a, prepend=0.0, axis=1)); o = [lsq_linear(C @ V[:, L.IX].T, C @ (L.DK - m0)[L.IX], (0, h_), tol=1e-10) for h_ in (np.ones(len(V)), np.where(BAND, max(cap[p], 1e-9), 1.0))]; c = [L.krr(m0 + q.x @ V) for q in o]; row.append(f"{p}: {c[0]:.1f} / {c[1]:.1f}")
            if best is None or c[1] < best["G11a"]: best = dict(G11a=c[1], free=c[0], p=p, cap=cap[p], brooks=br, lgM=np.log10(L.LL).tolist(), s=o[1].x.tolist())
        RES[f"{f}|{Re}"] = best; P(f"[{f}] law to {Re} kpc, least G11a (line 73.68) by puff, free / Milky Way held: " + "; ".join(row) + f" -> puff {best['p']}, {best['G11a']:.1f}; mean share below lg M200 12 {np.mean([s for s, g in zip(best['s'], best['lgM']) if g < 12]):.2f}, above {np.mean([s for s, g in zip(best['s'], best['lgM']) if g >= 12]):.2f}")
W["pub"] = PUB; json.dump(RES, open(os.path.join(HERE, "slq1_ax.json"), "w"), indent=0); open(os.path.join(HERE, "slq1_ax.out"), "w").write("\n".join(OUT) + "\n")
