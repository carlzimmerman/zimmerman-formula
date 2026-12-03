"""DR4EST1 shared helpers (FROZEN_CRITERIA.md, committed alone first as 1241b94fe1). POST HOC, information only.

Imports read-only: DR4BF1's bf1_common (which imports DR4UG1's loaders and DR4CS1's harness and conditioned mocks) and
DR4TR1's tr1_gamma / tr1_core (companion sky). The frozen pipeline is never edited; the planted velocity factor is patched
into cs1_mocks.boost_of in this process only, and DR4TR1's mock_core_c is copied below with one change (a velocity factor),
so that a mix of companions and velocity factors can be planted (diff recorded in DEPARTURES.md / RESULT.md).
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4BF1_bright_versus_faint_pairs"))
import bf1_common as C  # noqa: E402
sys.path.pop(0)
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4TR1_hidden_triples_forward_model"))
import tr1_gamma as TG  # noqa: E402
import tr1_core as T  # noqa: E402
sys.path.pop(0)

H, U, Mk, nz, wbp = C.H, C.U, C.Mk, C.Mk.nz, C.wbp
G, MSUN, KAU = Mk.G, Mk.MSUN, Mk.KAU
FOOTS = ("canonical", "alt")
SAMPLES = ("250", "shell")
DWIN = C.DWIN
SEED = {"250": 20261233000, "shell": 20261233500}
FIT0 = 20261233900
DATA_SEED = 20261233
TP6 = {"canonical": 1.0725, "alt": 1.0900}
KGRID = np.round(np.arange(0.90, 1.2000001, 0.0025), 6)
RB_EDGES = [(2, 3), (3, 5), (5, 7), (7, 10), (10, 15), (15, 20), (20, 30)]
HDR = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."


def rel(p):
    return os.path.relpath(p, ROOT)


# ---------------------------------------------------------------- samples and groups (criteria sections 1, 3)
def load(sample):
    c, star = C.load(sample)
    v = U.load_vel(sample, c)
    return c, star, v


def groups(c, star):
    """masks of the S, Y (per footing), M and B families; edges from non-velocity columns only."""
    n = len(c["sep_kAU"])
    M, fam, edges = {}, {"S": [], "Ycanonical": [], "Yalt": [], "M": [], "B": []}, {}
    sk = c["sep_kAU"]
    for a, b in RB_EDGES:
        k = f"S_{a}_{b}"; M[k] = (sk >= a) & (sk < b); fam["S"].append(k)
    Mt = c["M1_msun"] + c["M2_msun"]
    gN = G * Mt * MSUN / (sk * KAU) ** 2
    for f in FOOTS:
        ly = np.log10(gN / H.FOOT[f])
        for b in range(len(wbp.EDGES) - 1):
            k = f"Y{f[:3]}_{b}"; M[k] = (ly >= wbp.EDGES[b]) & (ly < wbp.EDGES[b + 1]); fam["Y" + f].append(k)
    gf = np.maximum(star["phot_g_mean_mag1"], star["phot_g_mean_mag2"])
    for F, x in (("M", Mt), ("B", gf)):
        q = np.quantile(x, [1 / 3, 2 / 3]); t = np.digitize(x, q); edges[F] = [float(v) for v in q]
        for j in range(3):
            k = f"{F}_{j}"; M[k] = t == j; fam[F].append(k)
    return M, fam, edges


def gN_vt(c, v):
    Mt = (c["M1_msun"] + c["M2_msun"]) * MSUN
    sm = c["sep_kAU"] * KAU
    return G * Mt / sm ** 2, v * 1e3 / np.sqrt(G * Mt / sm)


# ---------------------------------------------------------------- estimators (criteria section 2)
def _ok_bins(med, sig, mod):
    mod_med, mod_sig = mod
    s = np.sqrt(sig ** 2 + mod_sig ** 2)
    ok = np.isfinite(med) & np.isfinite(s) & np.all(np.isfinite(mod_med), 0)
    return s, ok


def surface_allbins(med, sig, mod, kgrid=KGRID):
    """criteria section 2 as first written: chi2(gamma, k) over all usable bins (anchors and deep). K1 FAILED for it (the
    anchors' shape residual depends on gamma), so it is information only (DEPARTURES D-EST1-01)."""
    s, ok = _ok_bins(med, sig, mod)
    d, e, Mm = med[ok], s[ok], mod[0][:, ok]
    r = d[None, None, :] - kgrid[None, :, None] * Mm[:, None, :]
    return np.sum(r ** 2 / e[None, None, :] ** 2, axis=2)


def surface(med, sig, mod, kgrid=KGRID):
    """E-k after D-EST1-01: the frozen fit's own chi2 at fixed k, chi2(gamma, k) = sum_deep (d - k M)^2 / s^2 +
    (k - k_hat(gamma))^2 / v_k(gamma), with the frozen anchor / deep split and fallback. Minimised over k it is exactly the
    frozen fit_gamma chi2, shape (len(GRID), len(kgrid))."""
    mod_med, mod_sig = mod
    sd = np.sqrt(sig ** 2 + mod_sig ** 2)
    ok = np.isfinite(med) & np.isfinite(sd) & np.all(np.isfinite(mod_med), 0)
    anc, dep = ok & wbp.ANCHOR, ok & ~wbp.ANCHOR
    if anc.sum() < 1 or dep.sum() < 2:
        anc, dep = ok, ok
    da, sa, Ma = med[anc], sd[anc], mod_med[:, anc]
    dd, sdd, Md = med[dep], sd[dep], mod_med[:, dep]
    k_hat = (Ma * da / sa ** 2).sum(1) / (Ma ** 2 / sa ** 2).sum(1)
    vk = 1.0 / (Ma ** 2 / sa ** 2).sum(1)
    r = dd[None, None, :] - kgrid[None, :, None] * Md[:, None, :]
    return np.sum(r ** 2 / sdd[None, None, :] ** 2, axis=2) + (kgrid[None, :] - k_hat[:, None]) ** 2 / vk[:, None]


def fit_fixed_k(med, sig, mod, k):
    """E-k: gamma-hat at fixed k on the frozen GRID, sigma = half-width of chi2 <= min + 1 (frozen rule)."""
    c2 = surface(med, sig, mod, np.array([k]))[:, 0]
    i0 = int(np.argmin(c2)); c = c2 - c2[i0]
    grid = wbp.GRID
    lo, hi = grid[c <= 1.0].min(), grid[c <= 1.0].max()
    return float(grid[i0]), float(max(0.5 * (hi - lo), 0.5 * (grid[1] - grid[0])))


def refined(med, sig, mod):
    """lane instrument: parabola through the frozen chi2 at its grid minimum and neighbours (information only)."""
    mod_med, mod_sig = mod
    sd = np.sqrt(sig ** 2 + mod_sig ** 2)
    ok = np.isfinite(med) & np.isfinite(sd) & np.all(np.isfinite(mod_med), 0)
    anc, dep = ok & wbp.ANCHOR, ok & ~wbp.ANCHOR
    if anc.sum() < 1 or dep.sum() < 2:
        anc, dep = ok, ok
    da, sa, Ma = med[anc], sd[anc], mod_med[:, anc]
    dd, sdd, Md = med[dep], sd[dep], mod_med[:, dep]
    k_hat = (Ma * da / sa ** 2).sum(1) / (Ma ** 2 / sa ** 2).sum(1)
    vk = 1.0 / (Ma ** 2 / sa ** 2).sum(1)
    A = (Md ** 2 / sdd ** 2).sum(1) + 1.0 / vk
    B = (Md * dd / sdd ** 2).sum(1) + k_hat / vk
    chi2 = ((dd ** 2 / sdd ** 2).sum() + k_hat ** 2 / vk) - B ** 2 / A
    grid = wbp.GRID
    i = int(np.argmin(chi2))
    if 0 < i < len(grid) - 1:
        y0, y1, y2 = chi2[i - 1], chi2[i], chi2[i + 1]
        den = y0 - 2 * y1 + y2
        off = 0.5 * (y0 - y2) / den if den > 0 else 0.0
        return float(grid[i] + off * (grid[1] - grid[0]))
    return float(grid[i])


def fit_all(gN, vt, foot, rng, ks=(), want_med=False, want_ref=False):
    """one bin_medians call (the frozen rng consumption), then E-free (frozen fit_gamma) and E-k at each k in ks.
    returns dict(g, s, kap, gk={k: (g, s)}, [ref], [med, sig])."""
    mod = H.models()[foot]
    med, sig, cnt = wbp.bin_medians(np.log10(gN / H.FOOT[foot]), vt, boot=200, rng=rng)
    out = {}
    try:
        g, sg, chi2, nb, kap = wbp.fit_gamma(med, sig, mod, wbp.GRID)
        out.update(g=float(g), s=float(sg), kap=float(kap))
    except ValueError:
        out.update(g=float("nan"), s=float("nan"), kap=float("nan"))
    out["gk"] = {}
    for k in ks:
        try:
            out["gk"][f"{k:.4f}"] = fit_fixed_k(med, sig, mod, k)
        except ValueError:
            out["gk"][f"{k:.4f}"] = (float("nan"), float("nan"))
    if want_ref:
        try:
            out["ref"] = refined(med, sig, mod)
        except ValueError:
            out["ref"] = float("nan")
    if want_med:
        out["med"], out["sig"] = med, sig
    return out


def rb_bins(sk, vt, mask=None):
    r = H.rb_stat(sk, vt, mask)
    return np.array(r["rb"], float), np.array(r["sig"], float), np.array(r["n"], int)


def rb_excess(rb_data, sig_data, rb_ref):
    """DR4BF1's weighted excess: per-bin data minus reference, inverse-variance weighted with the data's per-bin errors."""
    ex = np.asarray(rb_data, float) - np.asarray(rb_ref, float)
    return H.wmean(ex, sig_data)


# ---------------------------------------------------------------- planted inputs (criteria section 4)
MIXP = {}


def boost_est(hyp, c, pool, oi, _orig=Mk.boost_of):
    """velocity factor per pair at its mock orbit (None for H0)."""
    if hyp == "H0":
        return None
    n = len(c["sep_kAU"])
    if hyp in ("U4", "U8"):
        return np.full(n, 1.04 if hyp == "U4" else 1.08)
    if hyp == "TAIL":
        return np.where(c["_tail"], 2.0, 1.0)
    Mt = (c["M1_msun"] + c["M2_msun"]) * MSUN
    r3 = Mk.r3d_of(c, pool, oi)
    if hyp.startswith("TP6_"):
        f = hyp.split("_", 1)[1]; a0 = H.FOOT[f]
        return wbp.gamma_of_y(G * Mt / r3 ** 2 / a0, TP6[f], wbp.y_extN(a0))
    if hyp == "MUT":
        a0 = H.FOOT["canonical"]
        return np.where(c["_B"] == 1, wbp.gamma_of_y(G * Mt / r3 ** 2 / a0, 1.40, wbp.y_extN(a0)), 1.0)
    if hyp.startswith("MIX_"):
        p = MIXP[hyp.split("_", 1)[1]]; f = p.get("foot", hyp.split("_", 1)[1]); a0 = H.FOOT[f]
        fac = np.full(n, 1.0 + p["uni"])
        if p["tp6"] > 0:
            fac = fac * (1.0 + p["tp6"] * (wbp.gamma_of_y(G * Mt / r3 ** 2 / a0, TP6[f], wbp.y_extN(a0)) - 1.0))
        if p["tail"] > 0:
            fac = fac * np.where(c["_tailmix"], 2.0, 1.0)
        return fac
    return _orig(hyp, c, pool, oi)


Mk.boost_of = boost_est        # this process only; cs1_mocks.py is not edited
BOOST_FOR_COMP = [None]        # hyp name whose factor the companion sky applies (mixes only)


def mock_core_cb(c, star, L1, L2, oi, pool, z1, z2, zv, st):
    """copy of DR4TR1 tr1_gamma.mock_core_c; the one change: bst = boost_est(BOOST_FOR_COMP[0], ...) instead of 1.0."""
    s, d = c["sep_kAU"], c["d_pc"]
    M1c, M2c = c["M1_msun"], c["M2_msun"]
    Mt_true = M1c + M2c
    Mt_orb = Mt_true if st is None else Mt_true + st["Mc"]
    vscale = np.sqrt(G * Mt_orb * MSUN / (s * KAU)) / 1e3
    th_pa = np.radians(c["pa_deg"])
    rot = np.arctan2(np.cos(th_pa), np.sin(th_pa)) - pool["phi"][oi]
    vx, vy = pool["vx"][oi], pool["vy"][oi]
    b_ = None if BOOST_FOR_COMP[0] is None else boost_est(BOOST_FOR_COMP[0], c, pool, oi)
    bst = 1.0 if b_ is None else b_
    vE = (vx * np.cos(rot) - vy * np.sin(rot)) * vscale * bst
    vN = (vx * np.sin(rot) + vy * np.cos(rot)) * vscale * bst
    k = 4.74047 * d / 1000
    D = np.array([1.0, 1.0, 1.0])
    n1 = np.einsum("nij,nj->ni", L1, z1) * D
    n2 = np.einsum("nij,nj->ni", L2, z2) * D
    mE, mN, rv = Mk.systemic_draw(c["l_gal"], c["b_gal"], d, zv)
    zpc = pool["zl"][oi] * (s / pool["u"][oi]) * 1e3 / 206264.806
    d1t, d2t = d - zpc / 2, d + zpc / 2
    p1, p2 = 1000.0 / d1t + n1[:, 0], 1000.0 / d2t + n2[:, 0]
    thr = (s * 1e3 / 206264.806) / d
    f1, f2 = d / d1t, d / d2t
    rE, rN = rv * thr * np.sin(th_pa) / k, rv * thr * np.cos(th_pa) / k
    q1, q2 = M2c / Mt_true, M1c / Mt_true
    pm1E = mE * f1 + q1 * (-vE / k) + n1[:, 1]
    pm1N = mN * f1 + q1 * (-vN / k) + n1[:, 2]
    pm2E = mE * f2 - q2 * (-vE / k) - rE + n2[:, 1]
    pm2N = mN * f2 - q2 * (-vN / k) - rN + n2[:, 2]
    g1, g2 = star["phot_g_mean_mag1"], star["phot_g_mean_mag2"]
    if st is not None:
        pm1E = pm1E + st["pm1"][:, 0]; pm1N = pm1N + st["pm1"][:, 1]
        pm2E = pm2E + st["pm2"][:, 0]; pm2N = pm2N + st["pm2"][:, 1]
        g1, g2 = g1 + st["dG1"], g2 + st["dG2"]
    dE = pm1E - pm2E
    dN = pm1N - pm2N
    dist = 0.5 * (1000 / p1 + 1000 / p2)
    th = s * 1e3 / d
    sep_au = 1000 / p1 * th
    M1 = wbp.mass_of_MG(g1 - 5 * np.log10(dist / 10))
    M2 = wbp.mass_of_MG(g2 - 5 * np.log10(dist / 10))
    vperp = 4.74047 * np.hypot(dE, dN) * dist / 1000
    sk = sep_au / 1e3
    Mt = M1 + M2
    vt = vperp * 1e3 / np.sqrt(G * Mt * MSUN / (sk * KAU))
    gN = G * Mt * MSUN / (sk * KAU) ** 2
    return dict(sk=sk, vt=vt, gN=gN, p1=p1, p2=p2, pm1=np.stack([pm1E, pm1N], 1), pm2=np.stack([pm2E, pm2N], 1), dist=dist, sep_au=sep_au,
                Mt=Mt, th=th)


TG.mock_core_c = mock_core_cb  # this process only; tr1_gamma.py is not edited (identical to the original when BOOST_FOR_COMP is None)
