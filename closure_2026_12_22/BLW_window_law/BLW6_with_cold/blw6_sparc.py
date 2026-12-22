#!/usr/bin/env python3
"""BLW6 part 4, row G10a: SPARC discs with counted halos under the joined window energies.   nice -n 10 python3 -W ignore -B blw6_sparc.py [MUTATE] -> blw6_sparc.out, .json ; 2 processes, parts in cache/ (not committed)
Thin rings in the balls and the ball quadrature are the coordinator's (quick_look/winlib.py, executed read-only); halo as counted at each mass-to-light ratio, answering by OVL1's formula with the cold part's own window pull; grader nwt33_lib.rms_disc. Newton's own pulls are SPARC's.
D none and 200 for B (the others lie between), none for A and C. Per point the balls give a factor on the hand rule max(law(b), b + c), worked out with the lane's own ring model; the factor is applied to SPARC's own b. MUTATE: deep constant 1/2 on every tenth galaxy, law without halo: the point-mass control must fail, exit 1. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from blw6_lib import *
import json, io, contextlib, time
from multiprocessing import Pool
sys.path.insert(0, os.path.join(HERE, "..", "quick_look")); import winlib as W
Q8 = W.Q8; NODES = np.array([.3, .42, .6, .85, 1.2]); CA = [("A", 0), ("B", 0), ("B", 200), ("C", 0), ("law", 0)]; TMP = os.path.join(HERE, "cache"); MBF = os.path.join(TMP, "mb_nodes.npz"); _z = np.load(MBF) if os.path.exists(MBF) else None; UPS_, MBN = (_z["U"], _z["M"]) if _z is not None else (None, None)
def one(i):
    out = os.path.join(TMP, f"sp_{i:03d}.npz")
    if os.path.exists(out): return i
    q = Q8.load_sparc()[i]; g = Q8.grid_for(q, Q8.GRID); d = Q8.Dep(g); C = Q8.components(q, g, d); R0 = q["R"]; HI = 1.33e9 * q["meta"]["MHI"]; r = np.exp(g.xc); t = .5 * (g.tf[1:] + g.tf[:-1]); X = r[:, None] * np.sin(t)[None]; ed = np.exp(np.arange(math.log(r[0] * .5), math.log(r[-1] * 1.1), .09)); S = W.Src(.02 * R0[0], 500 * R0[-1], 170)
    bad = 2 * C["Mg"].sum() > 5 * HI                                                      # the ring fit to the gas curve failed (UGC02953: 5e17 Msun): an exponential disc of the measured gas mass instead
    if bad: rc, vol_ = X, X * (r[:, None] * (g.tf[1:] - g.tf[:-1])[None]) * r[:, None] * (r[1] / r[0] - 1); h_ = R0[-1] / 4; w_ = np.exp(-X / h_) * vol_ * (np.abs(t[None] - math.pi / 2) < .1); C["Mg"] = w_ * HI / 2 / w_.sum(); C["v2"]["gas"] = np.sign(q["Vgas"]) * q["Vgas"] ** 2
    def ann(Mc): h = np.histogram(X.ravel(), ed, weights=Mc.ravel())[0]; rr = np.histogram(X.ravel(), ed, weights=(Mc * X).ravel())[0]; ok = h > 0; return rr[ok] / h[ok], h[ok]
    T = {k: (S.disc(*ann(2 * C[k])) if (C[k] > 0).any() else None) for k in ("Mg", "Md")}; mb = 2 * C["Mb"].sum(1); ok = mb > 0; T["Mb"] = S.ball(r[ok], mb[ok]) if ok.any() else None; Qd = W.Quad(80, 8, 20, lo=.03, hi=300.); nr = len(R0)
    Mt = {k: float(2 * C[k].sum()) for k in ("Mg", "Md", "Mb")}; geo = [Qd.geom(x) for x in R0]; look = lambda j, tb, sp: 0. if tb is None else S.look(tb, geo[j][3] if sp else geo[j][1], geo[j][0] if sp else geo[j][2]); base = [[look(j, T["Mg"], 0), look(j, T["Md"], 0), look(j, T["Mb"], 1)] for j in range(nr)]
    fac = {f + k: np.zeros((len(CA), len(NODES), nr)) for f in FEET for k in ("_r", "_f")}; ctl = np.zeros(nr); v2 = C["v2"]
    for a, U in enumerate(NODES):
        Mb = float(np.interp(U, UPS_, MBN[i])); sh = shells(float(m200(Mb)), 0., 70); gb = np.maximum(v2["gas"] + U * v2["disk"] + 1.4 * U * v2["bul"], 0) / R0 * 1e6 / KPC; c0 = GK * coldin(float(m200(Mb)), R0, 0.) / R0 ** 2; B = [b_[0] + U * b_[1] + 1.4 * U * b_[2] for b_ in base]; memo = {}
        def windows(tab, f, F, D):
            o = np.zeros((2, nr)); a0 = A0[f]
            for j in range(nr):
                R = geo[j][0]; k = GK / R ** 2 / a0; vol = 4 * math.pi / 3 * RHOB0 * R ** 3; mc = X5 * vol + (S.look(tab, geo[j][3], R) if tab is not None else -X5 * vol); xb, xc = ex(F, k * (B[j] + vol), k * mc, k * D * vol)
                for h, x in enumerate((xb, xc)):
                    if h == 0 or F != "A": o[h, j] = -a0 / math.pi * np.einsum('i,ijk,jk,jk->', Qd.wR, x, Qd.nx, Qd.w)
            return o
        t0 = S.ball(*sh)
        if a == 2:
            for j in range(nr): ctl[j] = -np.einsum('i,ijk,jk,jk->', Qd.wR, GK * B[j] / geo[j][0] ** 2, Qd.nx, Qd.w) / math.pi / gb[j] if gb[j] > 0 else np.nan
        for f in FEET:
            for n, (F, D) in enumerate(CA):
                if F == "law": fac[f + "_r"][n, a] = (gb + windows(None, f, "A", 0)[0]) / np.maximum(law(gb, A0[f]), 1e-300); continue
                y = gb + c0 + (0 if F == "A" else windows(t0, f, F, D)[1]); fa = answer(y, c0); key = tuple(fa.round(3))
                if key not in memo: memo[key] = S.ball(*answered(sh, R0, fa))
                fac[f + "_f"][n, a] = fa; fac[f + "_r"][n, a] = (gb + c0 * fa + windows(memo[key], f, F, D)[0]) / np.maximum(law(gb, A0[f]), gb + c0 * fa)
    np.savez(out, ctl=ctl, R=R0, name=q["name"], bad=bad, **fac); return i
if __name__ == "__main__":
    OUT, BAD = [], []
    def P(s=""): print(s, flush=True); OUT.append(str(s))
    if MUT:
        S = Round(np.array([10.]), point=1e10, mean=False); b = GK * 1e10 / 100; v = math.log10((b + S.pull("B", 0, "canonical")[0][0]) / law(b, A0["canonical"])); ok = abs(v) < .004; P(f"{'PASS' if ok else 'FAIL'} point_mass_law: {v:+.4f} dex (MUTATE, deep constant 1/2)"); open(os.path.join(HERE, "blw6_sparc_MUTATE.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if ok else 1)
    os.makedirs(TMP, exist_ok=True); n = len(Q8.load_sparc()); t = time.time(); sys.path.insert(0, os.path.join(NWT, "NWT33_wanted_share"))
    with contextlib.redirect_stdout(io.StringIO()): import nwt33_lib as N
    np.savez(MBF, U=np.asarray(N.T10.N["UPS"], float), M=np.array([N.T10.N["Mb_nodes"](q) for q in N.GALS]))
    with Pool(2) as p:
        for k, _ in enumerate(p.imap_unordered(one, range(n)), 1):
            if k % 20 == 0: print(k, round(time.time() - t), flush=True)
    Z = [np.load(os.path.join(TMP, f"sp_{i:03d}.npz")) for i in range(n)]; UPS = np.asarray(N.T10.N["UPS"], float); assert all(np.allclose(z["R"], g["R"]) for z, g in zip(Z, N.GALS)); RES = {}
    P("BLW6 row G10a: SPARC, thin rings, counted halos answering to the galaxy. Lines: rms <= 0.0660, median mass-to-light ratio 0.50 to 0.80. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
    ct = np.concatenate([z["ctl"] for z in Z]); P(f"control: Newton through the balls over SPARC's own pull at mass-to-light 0.6: median {np.nanmedian(ct):.3f}, 5 to 95 per cent {np.nanpercentile(ct, 5):.3f} to {np.nanpercentile(ct, 95):.3f} (rough at the ends; only the extra is taken from the balls); gas ring fit replaced in {[str(z['name']) for z in Z if z['bad']]}")
    def fine(a): x = np.log(UPS); l = np.log(NODES); i = np.clip(np.searchsorted(l, x) - 1, 0, 3); g = (x - l[i]) / (l[i + 1] - l[i]); return (a[i] * (1 - g)[:, None] + a[i + 1] * g[:, None]).T
    good = lambda r: np.where((r > .02) & (r < 50), r, 1.)                                # where the ring model has no inward pull (innermost points of gas-poor middles) the hand rule stands, as in the coordinator's sp.py
    cnt = lambda f, m: sum(int((good(z[f + "_r"][m][2]) != z[f + "_r"][m][2]).sum()) for z in Z); P("points where the hand rule stands in (no inward pull in the ring model): " + "; ".join(f"[{f}] " + ", ".join(f"{k[0]} D {k[1] or 'none'} {cnt(f, m)}" for m, k in enumerate(CA)) for f in FEET))
    for f in FEET:
        for m, k in enumerate(CA + [None]):
            fa, ra = (np.concatenate([fine(good(z[f + k_][m]) if k_ == "_r" else z[f + k_][m]) for z in Z]) if k else None for k_ in ("_f", "_r")); b = N.S_["GB"]; tot = np.maximum(law(b, A0[f]), b + N.GC1 * fa) * ra if k and k[0] != "law" else law(b, A0[f]) * ra if k else b + N.GC1 * answer(b + N.GC1, N.GC1); r = np.where(N.S_["W"] > 0, N.S_["GO"][:, None] - np.log10(np.maximum(tot, 1e-300)), 0); a2 = np.add.reduceat(N.S_["W"] * r * r, N.S_["i0"], 0); j = np.argmin(a2 / np.maximum(N.S_["A0"], 1e-300), 1); q = np.arange(len(j)); v = math.sqrt(a2[q, j].sum() / N.S_["A0"][q, j].sum()); u = float(np.median(UPS[j]))
            nm = "same halos, no law" if k is None else "balls, law alone, no halo" if k[0] == "law" else f"{k[0]} D {k[1] or 'none'}"; RES[f"{f}|{nm}"] = [v, u]; P(f"[{f}] {nm:28s} rms {v:.4f}{' ok' if v <= .066 else ''}; median mass-to-light {u:.2f}")
    json.dump(RES, open(os.path.join(HERE, "blw6_sparc.json"), "w"), indent=0); open(os.path.join(HERE, "blw6_sparc.out"), "w").write("\n".join(OUT) + "\n")
