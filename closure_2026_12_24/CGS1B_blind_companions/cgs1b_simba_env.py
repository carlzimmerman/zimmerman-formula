#!/usr/bin/env python3
"""CGS1B step 6, after the word: does the slope change with loneliness in Simba too, and how far is the read width above the halo's own? Law and Moster halos planted on the members of each host's own halo; strangers left as they are.
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os; sys.dont_write_bytecode = True
import numpy as np, cgs1b_lib as L, cgs1b_forecast as F, cgs1b_simba as M
out = []; say = lambda *a: (print(*a, flush=True), out.append(" ".join(map(str, a)))); S = M.load(); rng = np.random.default_rng(8); f = "canonical"
def sky(ax, lone_r, a=.8389, lgmin=9.2, comp=8.7):
    from scipy.spatial import cKDTree
    box = 147058.8 * a; Hz = 68 * 1.09915 / 1000; pos = S["pos"] * a; o = [j for j in range(3) if j != ax]; ms = np.log10(np.maximum(S["ms"], 1)); lg = np.log10(np.maximum(S["hi"], 1)) + np.log10(1.33); mb = np.log10(S["ms"] + 1.33 * S["hi"]); los = pos[:, ax] * Hz + S["vel"][:, ax]; Lv = box * Hz; H = np.flatnonzero((lg > lgmin) & (mb >= 9.7) & (mb < 11.3)); q = np.mod(pos[:, o], box); t = cKDTree(q, boxsize=box * 1.0000001)
    nb = t.query_ball_point(q[H], 2000.); I = np.repeat(np.arange(len(H)), [len(v) for v in nb]); J = np.concatenate([np.array(v, int) for v in nb]); k = H[I] != J; I, J = I[k], J[k]; d = pos[J][:, o] - pos[H[I]][:, o]; d -= box * np.round(d / box); R = np.hypot(*d.T); dv = los[J] - los[H[I]]; dv -= Lv * np.round(dv / Lv); w = np.abs(dv) < 1000; lone = np.ones(len(H), bool); lone[I[w & (R < lone_r) & (ms[J] > mb[H[I]] - .5)]] = False
    cr = np.bincount(I[(R > 500) & (np.abs(dv) < 700) & (ms[J] > 9.5)], minlength=len(H)); k = lone[I] & w & (R > 30) & (R < 300) & (ms[J] > comp); new = np.cumsum(lone) - 1; return dict(msS=ms[H][lone], lgas=lg[H][lone], mb=mb[H][lone], hid=S["hid"][H][lone], crowd=cr[lone]), dict(h=new[I[k]], R=R[k], dv=dv[k], same=S["hid"][J[k]] == S["hid"][H[I[k]]])
P = None
for lone_r in (300., 500., 700., 1000., 1500.):
    K = [sky(ax, lone_r) for ax in range(3)]; n0 = np.cumsum([0] + [len(k[0]["mb"]) for k in K]); h = {q: np.concatenate([k[0][q] for k in K]) for q in K[0][0]}; c = {q: np.concatenate([k[1][q] + (n0[j] if q == "h" else 0) for j, k in enumerate(K)]) for q in K[0][1]}; r = h["lgas"] - h["msS"]
    if P is None:
        P = np.polyfit(h["mb"], r, 2)
        for _ in range(6): k = np.abs(r - np.polyval(P, h["mb"])) < 1.; P = np.polyfit(h["mb"][k], r[k], 2)
    h["x"] = r - np.polyval(P, h["mb"]); keep = (np.abs(h["x"]) < 1.3)[c["h"]]; c = {q: v[keep] for q, v in c.items()}; i, R = c["h"], c["R"]; s0 = np.log10(L.law_s(h["mb"][i], R, f)); lh = np.log10(np.maximum(S["m200"][h["hid"]], 1e10)); st = np.log10(L.halo_s(h["mb"][i], lh[i], R)); n = lambda s: rng.normal(size=len(i)) * s
    g = L.setup(h, c, f, dv=c["dv"] + n(25.)); p = g.run(); e = np.sqrt(g.hess(p)[g.nb, g.nb]); a = g.X[:, :g.nb] @ p[:g.nb] + s0; lev = [float(np.median(10 ** (a - st)[(h["mb"][i] >= q) & (h["mb"][i] < q + .4)])) for q in (9.7, 10.1, 10.5, 10.9)]; b = {}
    for m, y in (("law", s0), ("moster", np.log10(np.sqrt(F.model_s2("moster", h["msS"][i], h["lgas"][i], R, f))))): b[m] = np.mean([L.setup(h, c, f, dv=np.where(c["same"], n(1) * 10 ** y, c["dv"]) + n(25.)).like(g).run()[g.nb] for _ in range(12)])
    cr = h["crowd"] - np.array([h["crowd"][np.abs(h["mb"] - q) < .1].mean() for q in np.arange(9.7, 11.31, .1)])[np.clip(((h["mb"] - 9.7) / .1 + .5).astype(int), 0, 16)]; md = np.median(cr[i]); hf = [L.setup(h, c, f, dv=c["dv"] + n(25.), sel=k_).run()[g.nb] for k_ in (cr[i] < md, cr[i] >= md)]
    say(f"lone within {lone_r:5.0f} kpc: companions {len(i):6d}, own halo {c['same'].mean():.3f}; Simba's own speeds b {p[g.nb]:+.4f} +- {e:.4f} (halo truth {L.inner(h, i, R, st):+.4f}); emptier half {hf[0]:+.4f}, fuller half {hf[1]:+.4f}; law planted {b['law']:+.4f}, Moster planted {b['moster']:+.4f} (true {L.inner(h, i, R, np.log10(np.sqrt(F.model_s2('moster', h['msS'][i], h['lgas'][i], R, f)))):+.4f}); read width over the halo's own by mass " + ", ".join(f"{q:.2f}" for q in lev))
open(os.path.join(L.HERE, "cgs1b_simba_env.out"), "w").write("\n".join(out) + "\nInformation only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n")
