"""SUP2 S1 and S2 (ADDENDUM_A4.md, A5.md): how the light bending of single galaxies falls off, against the law without edge, with and without an outside pull. Reads the singles of part A only, no pair. python3 -B sup2_singles.py table | read [label] -> _external_data/sup2/singles_law.npz; sup2_singles<label>.out, .json. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import os, sys, json; os.environ["OPENBLAS_NUM_THREADS"] = "1"; sys.dont_write_bytecode = True; import numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.join(HERE, "..", "..", "_external_data", "sup2"); FT = ("canonical", "alt"); RG = [(3, 6), (6, 9), (9, 10), (10, 11), (11, 12)]; NP = 20; OUT = []
def P(s): print(s, flush=True); OUT.append(s)
GE = np.r_[0., np.geomspace(.004, .16, 22)]
def job(i):
    import sup2_outside as O; C, k = O.C, O.pk[i]; d = float(C["d"][k]); d = d * 1e3 if d < 1 else d; o = []
    for ft in FT: a0 = O.A0[ft]; es = [O.U[i] * (g * g / (1 + g) * a0 / O.KMS2 + 1e-12) for g in GE]; o.append(sum(np.array([O.ring(a) for a in O.dsig_e(O.XS, [(d / 2 * np.cos(t), d / 2 * np.sin(t), 0)], [1.3 * 10 ** C[l][k]], a0, 1000., es)]) for t, l in zip(O.TH[i], ("l1", "l2"))))
    return o
def singles(tree):
    """sum of two singles (mean over all draws), all patches and each patch left out; SUP1's own estimator"""
    F = np.load(tree); r = lambda a: np.stack([a[..., i:j].sum(-1) for i, j in RG], -1); s, sr, pt = r(F["s"].astype(float)), r(F["sr"].astype(float)) / int(F["sNR"]), F["spatch"].ravel(); s, sr = (v.reshape(-1, 5, 5) for v in (s, sr)); cut = lambda x: (lambda y: np.r_[y.sum(0)[None], y.sum(0)[None] - y])(np.array([np.bincount(pt, x[:, i], NP) for i in range(5)]).T); return 2 * (cut(s[:, 0]) - cut(sr[:, 0])) / cut(sr[:, 2])
def fit(y, T, C, free=True, use=slice(None)):
    """least chi-square over g_e (grid, linear between) and a factor"""
    Ci = np.linalg.inv(C[use][:, use]); g = np.r_[0, np.geomspace(.004, .13, 200)]; t = np.array([[np.interp(x, GE, T[:, r]) for r in range(5)] for x in g])[:, use]; q = y[use]; A = (t @ Ci @ q) / np.einsum("ij,jk,ik->i", t, Ci, t) if free else np.ones(len(g)); d = q - A[:, None] * t; c = np.einsum("ij,jk,ik->i", d, Ci, d); i = c.argmin(); return g[i], A[i], c[i], c[0]
if __name__ == "__main__":
    if sys.argv[1] == "table":
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(5) as ex: V = np.array(list(ex.map(job, range(240), chunksize=4))).mean(0)
        x = np.log10(GE[1:]); S = V.copy(); u = np.linspace(-3, 3, 25); w = np.exp(-u * u / 2); w /= w.sum()          # scatter of 0.15 dex in the outside pull
        for f in range(2):
            for r in range(5): S[f, 1:, r] = [(w * np.interp(q + .15 * u, x, V[f, 1:, r])).sum() for q in x]
        np.savez(os.path.join(W, "singles_law.npz"), GE=GE, V=V, S=S); print("table", np.round(S[0, [0, 8, 14]], 1)); sys.exit()
    lab = sys.argv[2] if len(sys.argv) > 2 else ""; T = np.load(os.path.join(W, "singles_law.npz"))["S"]; from scipy.stats import chi2; J = {}; K = os.path.join(W, "..", "sup1_a2", "new_pool", "_external_data", "sup1"); SUP = {"canonical": (.009, .020, .030), "alt": (.008, .018, .027)}; H = (NP - 5 - 2) / (NP - 1); je = lambda j: float(np.sqrt((NP - 1) / NP * ((j - j.mean()) ** 2).sum())); D = {}
    for nm, p in (("KiDS", os.path.join(K, "sums{}.npz")), ("DECADE", os.path.join(W, "A_decade", "sums{}.npz"))):
        if lab == "_kids" and nm == "DECADE": continue
        for k in "23": Y = singles(p.format(k)); d = Y[1:] - Y[1:].mean(0); D[nm, k] = Y, (NP - 1) / NP * d.T @ d
        Y, C = D[nm, "2"]; P(f"{nm}: sum of two singles {np.round(Y[0], 2)} +- {np.round(np.sqrt(np.diag(C)), 2)} Msun/pc^2")
    CO = json.load(open(os.path.join(HERE, "..", "OPL1_outside_pull_in_light", "opl1_company.json"))); add = {ft: 2 * np.array([[np.interp(x, [.02, .04], [CO[f"law, {ft}, outside pull {q} a0"]["others"][r] for q in (.02, .04)]) for r in range(5)] for x in GE]) for ft in FT}
    for f, ft in enumerate(FT):
        for row, k, kw in (("main", "2", {}), ("factor held at 1", "2", dict(free=False)), ("rings beyond 160 kpc", "2", dict(use=slice(1, None))), ("sources behind z + 0.3", "3", {}), ("surroundings added (A6)", "2", {})):
            TT = T[f] + (add[ft] if "A6" in row else 0)
            g, e = [], []
            for nm in ("KiDS", "DECADE"):
                if (nm, k) not in D: continue
                Y, C = D[nm, k]; a = fit(Y[0], TT, C / H, **kw); j = je(np.array([fit(y, TT, C / H, **kw)[0] for y in Y[1:]])); n = 5 - (1 if kw.get("free", True) else 0) - (1 if "use" in kw else 0); g.append(a[0]); e.append(j); p0, p1 = chi2.sf(a[3], n), chi2.sf(a[2], n - 1); P(f"{ft}, {row}, {nm}: without outside pull chi-square {a[3]:.1f} for {n}, p {p0:.1e}{' -> FALLS OFF TOO FAST FOR SUCH A LAW' if p0 < .0027 else ' -> CANNOT TELL'}; best outside pull {a[0]:.4f} +- {j:.4f} a0, factor {a[1]:.2f}, chi-square {a[2]:.1f} for {n - 1}, p {p1:.2f}"); J[f"{ft}|{row}|{nm}"] = dict(g=float(a[0]), e=j, factor=float(a[1]), chi2=float(a[2]), chi2_none=float(a[3]), dof=n - 1)
            w = np.array(e) ** -2.; G, E = float((w * g).sum() / w.sum()), float(w.sum() ** -.5); s = SUP[ft]; wd = "NOT EVEN ALL ORDINARY MATTER CAN" if G - 3 * E > s[2] else "SEEN MATTER CANNOT SUPPLY IT" if G - 3 * E > s[1] else "SEEN MATTER SUFFICES" if abs(G - s[1]) < 2 * E else "OPEN"; J[f"{ft}|{row}|joined"] = dict(g=G, e=E, word=wd); P(f"  {ft}, {row}, joined: {G:.4f} +- {E:.4f} a0; supply {s[0]}, {s[1]}, {s[2]} -> {wd}")
    open(os.path.join(HERE, f"sup2_singles{lab}.out"), "w").write("\n".join(OUT) + "\n"); json.dump(J, open(os.path.join(HERE, f"sup2_singles{lab}.json"), "w"), indent=0)
