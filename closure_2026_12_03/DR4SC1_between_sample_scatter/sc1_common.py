"""DR4SC1 shared helpers (POST HOC, information only; FROZEN_CRITERIA.md, committed alone first as aeff9ffa24).
Imports DR4UG1's loaders and masks, DR4CS1's harness and mocks, and DR4TR1's companion sky, all read-only.
Estimators: F frozen fit; K the fit's normalisation fixed at the full-union value; W re-weighted to the union mix in
(total mass, separation, expected velocity S/N); KW both.  "The fit's normalisation" is the pipeline's nuisance kappa, which
is NOT the project's kappa = 1/2.  kappa = 1/2 FITTED; footings never pooled; adopts nothing.
No line here says data confirm, support or rule out a theory."""
import sys
sys.dont_write_bytecode = True
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4TR1_hidden_triples_forward_model"))
import tr1_gamma as TG   # noqa: E402  (read-only; imports DR4BF1 -> DR4UG1 -> DR4CS1)
import tr1_core as T     # noqa: E402
sys.path.pop(0)
U = TG.C.U               # ug1_common
H, Mk, wbp, nz = U.H, U.Mk, U.wbp, U.Mk.nz
FOOTS = ("canonical", "alt")
SAMPLES = ("250", "shell")
DWIN = U.DWIN
SEED0 = {"250": 20261231000, "shell": 20261231500}
FIT0 = 20261231900
SUBSET_SEED = 20261231
DATA_SEED = 20261203
TP6 = {"canonical": 1.0725, "alt": 1.0900}
G_DSYS, G_MUT = 1.25, 1.40
DSYS_SLICES = (1, 3, 5)      # 125-190, 250-310, 375-440 pc
MUT_SLICE = 3                # 250-310 pc
HYPS = ["H0", "TP6_canonical", "TP6_alt", "T_canonical", "T_alt", "C", "HI", "DSYS_canonical", "DSYS_alt", "MUT_canonical", "MUT_alt"]
WCAP = 10.0
HDR = "kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing. No line here says data confirm, support or rule out a theory."
EDGES, VTCAP, MINBIN, ANCHOR, GRID = wbp.EDGES, wbp.VTCAP, wbp.MINBIN, wbp.ANCHOR, wbp.GRID


def rel(p):
    return os.path.relpath(p, ROOT)


# ---------------------------------------------------------------- data, masks, weights
def load_all():
    cs, stars = {}, {}
    for s in SAMPLES:
        cs[s], stars[s] = U.load(s)
    u = U.union_cols(cs, stars)
    M, fam, reg = U.masks(u)
    return cs, stars, u, M, fam


def mask_list(M, fam, n):
    """ordered masks (the index enters the fit rng): U, D x 7, G x 3, then random subsets of U (sizes 1,000 / 2,000 / 3,000)."""
    names = ["U"] + list(fam["D"]) + list(fam["G"])
    out = {k: M[k] for k in names}
    perm = np.random.default_rng(SUBSET_SEED).permutation(n)
    pos = 0
    for size in (1000, 2000, 3000):
        for j in range(3):
            m = np.zeros(n, bool); m[perm[pos:pos + size]] = True; pos += size
            out[f"R{size}_{j}"] = m
    return out


def vsnr(cs, stars):
    """expected orbital velocity over the velocity error from the catalogue's non-velocity columns (union order)."""
    out = []
    for s in SAMPLES:
        c, st = cs[s], stars[s]
        v = np.sqrt(H.G * (c["M1_msun"] + c["M2_msun"]) * H.MSUN / (c["sep_kAU"] * H.KAU)) / 1e3
        e = np.sqrt((st["pmra_error1"] ** 2 + st["pmdec_error1"] ** 2 + st["pmra_error2"] ** 2 + st["pmdec_error2"] ** 2) / 2.0)
        out.append(v / (4.74047 * c["d_pc"] / 1000.0 * e))
    return np.concatenate(out)


def cells(u, cs, stars):
    """27 cells: union terciles of total mass, sep_kAU and vSNR."""
    x = {"Mtot": u["M1_msun"] + u["M2_msun"], "sep": u["sep_kAU"], "vsnr": vsnr(cs, stars)}
    idx = np.zeros(len(u["d_pc"]), int)
    edges = {}
    for k in ("Mtot", "sep", "vsnr"):
        q = np.quantile(x[k], [1 / 3, 2 / 3]); edges[k] = [float(v) for v in q]
        idx = idx * 3 + np.digitize(x[k], q)
    return idx, edges, x


def weights(cell, m):
    """w = p_U(cell) / p_i(cell) on the subset m (capped at WCAP); returns full-length weights (0 outside m) and the union
    fraction of cells empty in m."""
    n = len(cell)
    pU = np.bincount(cell, minlength=27) / n
    ci = cell[m]
    pi = np.bincount(ci, minlength=27) / max(len(ci), 1)
    w = np.zeros(n)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(pi > 0, pU / pi, 0.0)
    w[m] = np.minimum(r[ci], WCAP)
    lost = float(pU[pi == 0].sum())
    return w, lost


# ---------------------------------------------------------------- estimators
def wmed_rows(V, Wt):
    """weighted median of each row (midpoint cumulative weight, linear interpolation); equals np.median for equal weights."""
    V = np.atleast_2d(V); Wt = np.atleast_2d(Wt)
    o = np.argsort(V, axis=1, kind="stable")
    Vs = np.take_along_axis(V, o, 1); Ws = np.take_along_axis(Wt, o, 1)
    cw = np.cumsum(Ws, 1) - 0.5 * Ws
    t = 0.5 * Ws.sum(1)
    n = V.shape[1]
    j = np.clip((cw < t[:, None]).sum(1), 1, n - 1)
    r = np.arange(V.shape[0])
    x0, x1 = cw[r, j - 1], cw[r, j]
    v0, v1 = Vs[r, j - 1], Vs[r, j]
    with np.errstate(divide="ignore", invalid="ignore"):
        fr = np.clip((t - x0) / (x1 - x0), 0.0, 1.0)
    return np.where(fr == 0.5, (v0 + v1) / 2, np.where(fr >= 1.0, v1, np.where(fr <= 0.0, v0, v0 + fr * (v1 - v0))))


def bin_medians_w(logy, vt, w, boot, rng):
    """the frozen bin_medians with weights (w None -> the frozen arithmetic exactly); same rng consumption as the frozen one."""
    med = np.full(len(EDGES) - 1, np.nan); sig = np.full(len(EDGES) - 1, np.nan); cnt = np.zeros(len(EDGES) - 1, int)
    for b in range(len(EDGES) - 1):
        m = (logy >= EDGES[b]) & (logy < EDGES[b + 1]) & (vt < VTCAP)
        cnt[b] = m.sum()
        if cnt[b] < MINBIN:
            continue
        v = vt[m]
        if w is None:
            med[b] = np.median(v)
            if boot:
                sig[b] = np.median(v[rng.integers(0, len(v), (boot, len(v)))], axis=1).std(ddof=1)
        else:
            ww = w[m]
            med[b] = wmed_rows(v[None, :], ww[None, :])[0]
            if boot:
                ix = rng.integers(0, len(v), (boot, len(v)))
                sig[b] = wmed_rows(v[ix], ww[ix]).std(ddof=1)
    return med, sig, cnt


def fit_gamma_k(med_d, sig_d, mod, grid, k_fixed=None):
    """the frozen fit_gamma arithmetic; k_fixed (float) replaces the anchored, profiled normalisation by a fixed value.
    Returns g, sigma, chi2, usable bins, normalisation, fallback flag."""
    mod_med, mod_sig = mod
    sig_d = np.sqrt(sig_d ** 2 + mod_sig ** 2)
    ok = np.isfinite(med_d) & np.isfinite(sig_d) & np.all(np.isfinite(mod_med), 0)
    anc, dep = ok & ANCHOR, ok & ~ANCHOR
    fb = False
    if anc.sum() < 1 or dep.sum() < 2:
        anc, dep = ok, ok; fb = True
    dd, sd, Md = med_d[dep], sig_d[dep], mod_med[:, dep]
    if k_fixed is None:
        da, sa, Ma = med_d[anc], sig_d[anc], mod_med[:, anc]
        k_hat = (Ma * da / sa ** 2).sum(1) / (Ma ** 2 / sa ** 2).sum(1)
        vk = 1.0 / (Ma ** 2 / sa ** 2).sum(1)
        A = (Md ** 2 / sd ** 2).sum(1) + 1.0 / vk
        B = (Md * dd / sd ** 2).sum(1) + k_hat / vk
        kap = B / A
        chi2 = ((dd ** 2 / sd ** 2).sum() + k_hat ** 2 / vk) - B ** 2 / A
    else:
        kap = np.full(len(grid), float(k_fixed))
        chi2 = (((dd[None, :] - k_fixed * Md) / sd[None, :]) ** 2).sum(1)
    i0 = int(np.argmin(chi2))
    c = chi2 - chi2[i0]
    lo = grid[c <= 1.0].min(); hi = grid[c <= 1.0].max()
    return grid[i0], max(0.5 * (hi - lo), 0.5 * (grid[1] - grid[0])), chi2[i0], int(ok.sum()), kap[i0], fb


def fit_set(gN, vt, foot, m, seed, k0=None, w=None, want=("F", "K", "W", "KW")):
    """the four estimators on subset m with one bootstrap stream per estimator family (F/K share the unweighted bootstrap,
    W/KW the weighted one; both drawn from default_rng(seed), so F and W use the same resample indices)."""
    mod = H.models()[foot]
    logy = np.log10(gN[m] / H.FOOT[foot]); v = vt[m]
    out = {}
    try:
        if "F" in want or "K" in want:
            med, sig, _ = bin_medians_w(logy, v, None, 200, np.random.default_rng(seed))
            g, s, _, nb, k, fb = fit_gamma_k(med, sig, mod, GRID)
            out["F"] = [float(g), float(s), float(k), int(fb)]
            if "K" in want and k0 is not None:
                g2, s2, _, _, _, _ = fit_gamma_k(med, sig, mod, GRID, k_fixed=k0)
                out["K"] = [float(g2), float(s2)]
        if ("W" in want or "KW" in want) and w is not None:
            med, sig, _ = bin_medians_w(logy, v, w[m], 200, np.random.default_rng(seed))
            g, s, _, nb, k, fb = fit_gamma_k(med, sig, mod, GRID)
            out["W"] = [float(g), float(s), float(k), int(fb)]
            if "KW" in want and k0 is not None:
                g2, s2, _, _, _, _ = fit_gamma_k(med, sig, mod, GRID, k_fixed=k0)
                out["KW"] = [float(g2), float(s2)]
    except ValueError:
        pass
    return out


# ---------------------------------------------------------------- planted hypotheses (this process only)
def make_boost(orig):
    def boost_sc1(hyp, c, pool, oi, _orig=orig):
        name, foot = hyp.split("_", 1) if "_" in hyp else (hyp, "")
        if name not in ("TP6", "DSYS", "MUT"):
            return _orig(hyp, c, pool, oi)
        a0 = H.FOOT[foot]
        Mt = (c["M1_msun"] + c["M2_msun"]) * H.MSUN
        y = H.G * Mt / Mk.r3d_of(c, pool, oi) ** 2 / a0
        if name == "TP6":
            return wbp.gamma_of_y(y, TP6[foot], wbp.y_extN(a0))
        g, on = (G_DSYS, np.isin(c["_dsl"], DSYS_SLICES)) if name == "DSYS" else (G_MUT, c["_dsl"] == MUT_SLICE)
        return np.where(on, wbp.gamma_of_y(y, g, wbp.y_extN(a0)), 1.0)
    return boost_sc1


def dslice(d):
    out = np.full(len(d), -1)
    for i, (a, b) in enumerate(U.DSL):
        out[(d >= a) & (d < b)] = i
    return out
