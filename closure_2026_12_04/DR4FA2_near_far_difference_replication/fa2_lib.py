#!/usr/bin/env python3
"""DR4FA2 library (criteria FROZEN_CRITERIA.md, committed alone first as d9e9e793fa).

This lane's own matching and D_UV statistic (DR4FA1's matching and D_UV code are not used).  Base loaders and the
conditioned Newton sky machinery are DR4PZ1's (`pz1_scan`, imported read-only); the mock function is copied here with a
per-star parallax shift and switchable options, and must equal `pz1_scan.sky_pz` bit for bit (checks K1, K2).
POST HOC, information only.  D_UV carries no a0 and does not depend on the footing; a0 enters only the TP6 twin.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import csv, math, os, zlib
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(ROOT, "_external_data", "dr4fa2_work")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03", "DR4PZ1_parallax_zero_point_propagation"))
import pz1_scan as PZ  # noqa: E402  (read-only; imports DR4SX1 / DR4CS1 machinery with their socket guard and hash checks)
sys.path.pop(0)
wbp, nz, CM, SX = PZ.wbp, PZ.nz, PZ.CM, PZ.SX
G, MSUN, KAU, VTCAP = wbp.G, wbp.MSUN, wbp.KAU, wbp.VTCAP
HDR = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. POST HOC, information only."
TAGS = ("U", "V")
SIDX = {"U": 0, "V": 1}
NSKY, NBOOT, MINN = 64, 200, 20
SEED_BOOT = 20261204900
SEED_RAND = 20261204600
SEED_TPZ = 20261204950
D_FA1, S_FA1 = 0.0734, 0.0130
A0 = {"canonical": wbp.A0_CAN, "alt": wbp.A0_ALT}
TP6_GINF = {"canonical": 1.0725, "alt": 1.0900}
BETA_APP = 0.0381 * 0.0734 / 0.042
STEP_F, TREND_K = 1.073, 3.56e-4
SLICES = [(0, 150), (150, 250), (250, 350), (350, 500)]
SLICES9 = [(0, 100), (100, 150), (150, 200), (200, 250), (250, 300), (300, 350), (350, 400), (400, 450), (450, 500)]
ZG_EDGES = [10, 12, 14, 16]
ZG_SHIFT = [0.0393, 0.0344, 0.0415, 0.0286, 0.0297]
ZC_EDGES = [0.8, 1.2, 1.8, 2.5]
ZC_SHIFT = [0.0385, 0.0394, 0.0379, 0.0310, 0.0290]
GRID = [round(0.05 * k, 2) for k in range(9)]
RUWE_CLEAN = 1.0127
EXT_COEF, DUST_H = 0.83, 125.0


def crc(x):
    return zlib.crc32(str(x).encode())


# ------------------------------------------------------------------ loading
def load():
    PZ.POOLS["thermal"] = nz.orbit_pool(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1))
    PZ.POOLS["flat"] = SX.orbit_pool_x(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1), ecc="flat")
    smp = {"U": PZ.load_sample("U", PZ.CAT_U, PZ.EXT_U), "V": PZ.load_sample("V", PZ.CAT_V, PZ.EXT_V)}
    assert smp["V"]["sha"].startswith("f1e214a6aaa8221a")
    for t, cat, ext in (("U", PZ.CAT_U, PZ.EXT_U), ("V", PZ.CAT_V, PZ.EXT_V)):
        sm = smp[t]
        rows = list(csv.DictReader(open(cat)))
        sm["ruwe_max"] = np.array([float(r["ruwe_max"]) for r in rows])
        S = np.load(os.path.join(ext, "stage_A.npz"))
        sid = S["source_id"]; o = np.argsort(sid)
        av = np.load(os.path.join(ext, "AV_sfd98.npz"))["av"]
        for k, ids in (("1", sm["sid1"]), ("2", sm["sid2"])):
            j = o[np.searchsorted(sid[o], ids)]
            assert np.all(sid[j] == ids)
            sm["bp_rp" + k] = np.asarray(S["bp_rp"][j], float)
            sm["bstar" + k] = np.asarray(S["b"][j], float)
            sm["av" + k] = np.asarray(av[j], float)
        del S, sid, o, av
        s0 = sm["c"]["sep_kAU"]
        sm["wide"] = (s0 >= 2.0) & (s0 < 30.0)
        sm["R"] = sm["c"]["R_chance"]
    return smp


def shift_arrays(sm, kind):
    """per-star parallax shifts b1, b2 (mas) for Z4 (G bins) and Z5 (bp_rp bins)."""
    out = []
    for k in ("1", "2"):
        if kind == "G":
            x = sm["raw"]["g" + k]; e, v = ZG_EDGES, ZG_SHIFT
        else:
            x = np.where(np.isfinite(sm["bp_rp" + k]), sm["bp_rp" + k], 1.5); e, v = ZC_EDGES, ZC_SHIFT
        out.append(np.asarray(v)[np.searchsorted(e, x, "right")])
    return out[0], out[1]


def dereddened(sm):
    """E6: a shallow copy of the sample with every star's G lowered by A_G = 0.83 A_V (1 - exp(-d |sin b| / 125 pc))."""
    d = sm["c"]["d_pc"]
    s2 = dict(sm)
    raw, star = dict(sm["raw"]), dict(sm["star"])
    AG = {}
    for k in ("1", "2"):
        AG[k] = EXT_COEF * np.nan_to_num(sm["av" + k]) * (1 - np.exp(-d * np.abs(np.sin(np.radians(sm["bstar" + k]))) / DUST_H))
        raw["g" + k] = sm["raw"]["g" + k] - AG[k]
        star["phot_g_mean_mag" + k] = sm["star"]["phot_g_mean_mag" + k] - AG[k]
    s2["raw"], s2["star"] = raw, star
    s2["AG"] = AG
    return s2


# ------------------------------------------------------------------ configuration: data observables and the sky inputs
def transformed2(sm, a=1.0, b1=0.0, b2=0.0):
    """pz1_scan.transformed with a per-star shift: p -> a p + b (b1 for star 1, b2 for star 2)."""
    rw = sm["raw"]
    o = PZ.observe(a * rw["p1"] + b1, a * rw["p2"] + b2, rw["dE"], rw["dN"], rw["th"], rw["g1"], rw["g2"])
    G_ = {k: sm[k] for k in ("star", "has_rv", "vr_meas", "L1", "L2")}
    c = dict(sm["c"])
    c.update(sep_kAU=o["sk"], M1_msun=o["M1"], M2_msun=o["M2"], d_pc=o["dist"])
    G_["c"] = c
    G_["n"] = len(o["sk"])
    G_["pool_thermal"], G_["pool_flat"] = PZ.POOLS["thermal"], PZ.POOLS["flat"]
    return o, G_


def mock_pz2(c, star, L1, L2, oi, pool, z1, z2, persp, a, b1, b2):
    """pz1_scan.mock_pz line for line, with per-star b1, b2 for the raw parallaxes."""
    s, d = c["sep_kAU"], c["d_pc"]
    Mt_true = c["M1_msun"] * 1 + c["M2_msun"] * 1
    vscale = np.sqrt(G * Mt_true * MSUN / (s * KAU)) / 1e3
    th_pa = np.radians(c["pa_deg"])
    rot = np.arctan2(np.cos(th_pa), np.sin(th_pa)) - pool["phi"][oi]
    vx, vy = pool["vx"][oi], pool["vy"][oi]
    bst = 1.0
    vE = (vx * np.cos(rot) - vy * np.sin(rot)) * vscale * bst
    vN = (vx * np.sin(rot) + vy * np.cos(rot)) * vscale * bst
    dmuE, dmuN = -vE / (4.74047 * d / 1000), -vN / (4.74047 * d / 1000)
    D = np.array([1.0, 1.0, 1.0])
    n1 = np.einsum("nij,nj->ni", L1, z1) * D
    n2 = np.einsum("nij,nj->ni", L2, z2) * D
    zpc = pool["zl"][oi] * (s / pool["u"][oi]) * 1e3 / 206264.806
    d1t, d2t = d - zpc / 2, d + zpc / 2
    p1, p2 = 1000.0 / d1t + n1[:, 0], 1000.0 / d2t + n2[:, 0]
    mE, mN, rv = persp
    thr = (s * 1e3 / 206264.806) / d
    dmuE = dmuE + mE * (d / d1t - d / d2t) + rv * thr * np.sin(th_pa) / (4.74047 * d / 1000)
    dmuN = dmuN + mN * (d / d1t - d / d2t) + rv * thr * np.cos(th_pa) / (4.74047 * d / 1000)
    dE = dmuE + n1[:, 1] - n2[:, 1]
    dN = dmuN + n1[:, 2] - n2[:, 2]
    th = s * 1e3 / d
    g1, g2 = star["phot_g_mean_mag1"], star["phot_g_mean_mag2"]
    oc = PZ.observe(p1, p2, dE, dN, th, g1, g2)
    if a == 1.0 and np.all(np.asarray(b1) == 0.0) and np.all(np.asarray(b2) == 0.0):
        return oc, oc
    return oc, PZ.observe((p1 - b1) / a, (p2 - b2) / a, dE, dN, th, g1, g2)


def cut_z15(o, star, lo, hi):
    """E5: DR4PZ1's cut_win plus the common parallax-consistency cut |p1 - p2| / hypot(e1, e2) < 1.5 (raw values)."""
    ok = PZ.cut_win(o, star, lo, hi)
    with np.errstate(invalid="ignore"):
        ok &= np.abs(o["p1"] - o["p2"]) / np.hypot(star["parallax_error1"], star["parallax_error2"]) < 1.5
    return ok


def _sub(x, idx):
    return x[idx] if np.ndim(x) > 0 else x


def sky2(GLs, base, srng, a, b1, b2, lo, hi, cutfn=None, persp="std", full=False):
    """pz1_scan.sky_pz line for line, with per-star shifts, a cut function and a perspective switch
    ('std' as recorded; 'off' velocity perspective terms zero; 'model' v_r drawn for every pair)."""
    cutfn = PZ.cut_win if cutfn is None else cutfn
    c, star, L1, L2, n = GLs["c"], GLs["star"], GLs["L1"], GLs["L2"], GLs["n"]
    pool = GLs["pool_thermal"]
    oi = base["oi_thermal"].copy()
    z1, z2, zv, cu, cx = (base[k].copy() for k in ("z1", "z2", "zv", "cu", "cx"))
    has_rv, vr_meas = GLs["has_rv"], GLs["vr_meas"]
    if persp == "model":
        has_rv = np.zeros(n, bool)
    b1 = np.broadcast_to(np.asarray(b1, float), (n,)) if np.ndim(b1) > 0 else b1
    b2 = np.broadcast_to(np.asarray(b2, float), (n,)) if np.ndim(b2) > 0 else b2

    def persp_of(idx, zv_):
        if persp == "off":
            z0 = np.zeros(len(idx))
            return (z0, z0, z0)
        vr_mod = CM.systemic_draw(c["l_gal"][idx], c["b_gal"][idx], c["d_pc"][idx], zv_)[2]
        return (star["pmra1"][idx], star["pmdec1"][idx], np.where(has_rv[idx], vr_meas[idx], vr_mod))

    todo = np.arange(n)
    for it in range(SX.SEL_ITERS):
        cs, ss = SX.sub(c, todo, n), SX.sub(star, todo, n)
        _, orw = mock_pz2(cs, ss, L1[todo], L2[todo], oi[todo], pool, z1[todo], z2[todo], persp_of(todo, zv[todo]), a,
                          _sub(b1, todo), _sub(b2, todo))
        ok = cutfn(orw, ss, lo, hi)
        todo = todo[~ok]
        if len(todo) == 0:
            break
        oi[todo] = SX.draw_orbits_x(pool, c["sep_kAU"][todo], srng)
        z1[todo] = srng.standard_normal((len(todo), 3)); z2[todo] = srng.standard_normal((len(todo), 3))
        zv[todo] = srng.standard_normal((len(todo), 3)); cu[todo] = srng.random(len(todo)); cx[todo] = srng.standard_normal((len(todo), 2))
    allx = np.arange(n)
    oc, orw = mock_pz2(c, star, L1, L2, oi, pool, z1, z2, persp_of(allx, zv), a, b1, b2)
    if full:
        return oc, orw, int(len(todo))
    return oc["sk"], oc["vt"], int(len(todo))


def config_sample(sm, cfg):
    """sample (possibly de-reddened, with modified covariances) and the transformation for a configuration dict."""
    s = dereddened(sm) if cfg.get("dered") else sm
    if cfg.get("nocorr") or cfg.get("ferr"):
        s = dict(s)
        star = dict(s["star"])
        if cfg.get("nocorr"):
            for k in ("1", "2"):
                star["r_pa" + k] = np.zeros_like(star["r_pa" + k]); star["r_pd" + k] = np.zeros_like(star["r_pd" + k])
        L1, L2 = nz.chol(star, "1"), nz.chol(star, "2")
        if cfg.get("ferr"):
            L1, L2 = L1 * cfg["ferr"], L2 * cfg["ferr"]
        s["L1"], s["L2"] = L1, L2
    a = cfg.get("a", 1.0)
    if cfg.get("perstar"):
        b1, b2 = shift_arrays(sm, cfg["perstar"])
    else:
        b1 = b2 = cfg.get("b", 0.0)
    return s, a, b1, b2


def reference(sm, t, cfg, nsky=NSKY):
    """the 64 conditioned Newton skies of sample t at configuration cfg: (o_data, SK, VT, unresolved)."""
    s, a, b1, b2 = config_sample(sm, cfg)
    o, GLs = transformed2(s, a, b1, b2)
    cutfn = cut_z15 if cfg.get("z15") else None
    SK = np.empty((nsky, GLs["n"])); VT = np.empty((nsky, GLs["n"])); un = 0
    for k in range(nsky):
        seed = PZ.SEED_SKY[t] + k
        base = PZ.base_draws(GLs, seed)
        sk, vt, u = sky2(GLs, base, np.random.default_rng([seed, 77, 0]), a, b1, b2, *PZ.WIN[t], cutfn=cutfn,
                         persp=cfg.get("persp", "std"))
        SK[k], VT[k] = sk, vt; un += u
    return o, SK, VT, un, s


# ------------------------------------------------------------------ pair quantities and cells
def quantities(sm, o):
    """per pair: log10 g_N, M_abs and m of the fainter star (apparent G from the configuration's sample), d, s."""
    m = np.maximum(sm["raw"]["g1"], sm["raw"]["g2"])
    lg = np.log10(G * o["Mt"] * MSUN / (o["sk"] * KAU) ** 2)
    Mabs = m - 5 * np.log10(o["dist"] / 10.0)
    return dict(lg=lg, Mabs=Mabs, m=m, d=o["dist"], s=o["sk"], M=o["Mt"])


def q_edges(x, nb):
    e = np.quantile(x, np.linspace(0, 1, nb + 1))
    e[0], e[-1] = -np.inf, np.inf
    return e


def bin_of(x, e):
    return np.clip(np.searchsorted(e, x, "right") - 1, 0, len(e) - 2)


def cells2(x, ex, y, ey, mask):
    c = bin_of(x, ex) * (len(ey) - 1) + bin_of(y, ey)
    return np.where(mask, c, -1)


# ------------------------------------------------------------------ the statistic (this lane's own)
def cell_delta(cell, vt, VT, ncell, excl=None, boot=True, bkey=("x",), sky_cells=None):
    """Delta_c = median(data) / pooled median(skies) - 1 per cell; sigma_c^2 = boot^2 + mock^2.
    cell: data cells (-1 = out); VT: (nsky, n) mock vtilde; excl: sky row to leave out; sky_cells: optional (nsky, n)
    per-sky cells (DR4FA1's convention, information)."""
    rows = np.arange(VT.shape[0]) if excl is None else np.array([k for k in range(VT.shape[0]) if k != excl])
    D = np.full(ncell, np.nan); S = np.full(ncell, np.nan); N = np.zeros(ncell, int)
    okd = (cell >= 0) & (vt < VTCAP)
    for c in range(ncell):
        sel = okd & (cell == c)
        x = vt[sel]
        N[c] = len(x)
        if len(x) < 2:
            continue
        if sky_cells is None:
            idx = np.flatnonzero(cell == c)
            Y = VT[np.ix_(rows, idx)]
            Ym = np.where(Y < VTCAP, Y, np.nan)
        else:
            Ym = np.where((sky_cells[rows] == c) & (VT[rows] < VTCAP), VT[rows], np.nan)
        pooled = Ym[np.isfinite(Ym)]
        if len(pooled) < 2:
            continue
        ref = np.median(pooled)
        per = np.nanmedian(Ym, axis=1)
        smock = np.nanstd(per / ref, ddof=1) / math.sqrt(np.sum(np.isfinite(per)))
        D[c] = np.median(x) / ref - 1
        if boot:
            rng = np.random.default_rng([SEED_BOOT] + [crc(k) for k in bkey] + [c])
            bi = rng.integers(0, len(x), (NBOOT, len(x)))
            sb = np.median(x[bi], axis=1).std(ddof=1) / ref
        else:
            sb = 0.0
        S[c] = math.sqrt(sb ** 2 + smock ** 2)
    return dict(D=D, S=S, N=N)


def combine(A, B, minn=MINN):
    """weighted mean of (B - A) over cells with n >= minn in both; returns value, sigma, z, cells, and coefficient arrays."""
    ok = np.isfinite(A["D"]) & np.isfinite(B["D"]) & np.isfinite(A["S"]) & np.isfinite(B["S"]) & (A["N"] >= minn) & (B["N"] >= minn)
    if not ok.any():
        return dict(val=np.nan, sig=np.nan, z=np.nan, ncell=0, cA=np.zeros(len(ok)), cB=np.zeros(len(ok)))
    S2 = np.where(ok, A["S"] ** 2 + B["S"] ** 2, np.inf)
    S2 = np.where(S2 > 0, S2, 1e-12)
    w = np.where(ok, 1 / S2, 0.0)
    W = w.sum()
    val = float(np.nansum(w * (B["D"] - A["D"])) / W)
    sig = float(1 / math.sqrt(W))
    return dict(val=val, sig=sig, z=val / sig, ncell=int(ok.sum()), cA=-w / W, cB=w / W)


def dUV(cu, vtU, VTU, cv, vtV, VTV, ncell, exclU=None, exclV=None, boot=True, tag="P0", sky_cells=(None, None)):
    A = cell_delta(cu, vtU, VTU, ncell, exclU, boot, ("U", tag), sky_cells[0])
    B = cell_delta(cv, vtV, VTV, ncell, exclV, boot, ("V", tag), sky_cells[1])
    r = combine(A, B)
    r["A"], r["B"] = A, B
    return r


# ------------------------------------------------------------------ Q5 linear combinations
def lin_var(terms):
    """terms: list of (coef_array, stats); variance = sum coef^2 sigma^2 (disjoint pairs per slice and cell)."""
    acc = {}
    val = 0.0
    for coef, st, key in terms:
        k = key
        if k not in acc:
            acc[k] = [np.zeros(len(coef)), st]
        acc[k][0] = acc[k][0] + coef
    var = 0.0
    for k, (cf, st) in acc.items():
        m = cf != 0
        val += float(np.sum(cf[m] * st["D"][m]))
        var += float(np.sum(cf[m] ** 2 * st["S"][m] ** 2))
    return val, math.sqrt(var)


def q5_eval(st):
    """st: list of 4 slice stats (cell_delta dicts).  Adjacent differences, end-to-end, step contrast, word."""
    def diff(i, j):
        r = combine(st[i], st[j])
        return r, [(r["cA"], st[i], i), (r["cB"], st[j], j)]
    r01, t01 = diff(0, 1); r12, t12 = diff(1, 2); r23, t23 = diff(2, 3); r03, t03 = diff(0, 3)
    termsC = t12 + [(-0.4 * c, s, k) for c, s, k in t01 + t23]
    C, sC = lin_var(termsC)
    out = dict(d01=(r01["val"], r01["sig"], r01["ncell"]), d12=(r12["val"], r12["sig"], r12["ncell"]),
               d23=(r23["val"], r23["sig"], r23["ncell"]), d03=(r03["val"], r03["sig"], r03["ncell"]), C=(C, sC))
    if np.isfinite(r12["val"]) and r12["z"] >= 2 and sC > 0 and C / sC >= 2:
        w = "STEP AT 250 PC"
    elif np.isfinite(r03["val"]) and r03["z"] >= 2 and (sC > 0 and C / sC < 2) and r01["val"] > 0 and r23["val"] > 0:
        w = "SMOOTH TREND"
    else:
        w = "NOT SEPARATED"
    out["word"] = w
    return out


# ------------------------------------------------------------------ factors (planted on mock skies)
def tp6_factor(M, sk, foot):
    a0 = A0[foot]; yE = wbp.y_extN(a0)
    y = G * M * MSUN / (sk * KAU) ** 2 / a0
    return 1.0 + (TP6_GINF[foot] - 1.0) * yE / (yE + y)


def app_factor(m, beta=BETA_APP):
    return 1.0 + beta * np.maximum(0.0, m - 13.0)


# ------------------------------------------------------------------ words
def check_reading(DX, sX, base, base_sig, sd_rand=None):
    """'carries' / 'carries part' / 'does not carry' for one check against its baseline."""
    F = base - DX
    guard = True if sd_rand is None else (F >= 2 * sd_rand)
    if np.isfinite(DX) and DX / sX < 2 and DX <= base / 2 and guard:
        return "carries it", F
    if np.isfinite(DX) and F >= base / 3 and guard:
        return "carries part", F
    return "does not carry it", F


def overall_word(D1, s1, checks, twins_ok):
    """checks: dict name -> dict(kind in {'Z','APP','E'}, label, DX, sX, base, sd_rand, gate (bool));
    twins_ok: dict with keys TN, TTP6, APP, PZ."""
    if not (twins_ok["TN"] and twins_ok["TTP6"]):
        return "NO WORD (twin T-N or T-TP6 failed)", {}
    if not (np.isfinite(D1) and D1 / s1 >= 2):
        return "NO WORD (no difference to carry)", {}
    reads = {}
    for nm, c in checks.items():
        if not c["gate"]:
            reads[nm] = ("not used (gating twin failed)", np.nan)
            continue
        reads[nm] = check_reading(c["DX"], c["sX"], c["base"], s1, c.get("sd_rand"))
    full = [nm for nm, r in reads.items() if r[0] == "carries it"]
    part = [nm for nm, r in reads.items() if r[0] == "carries part"]
    lab = {"Z": "CARRIED BY THE PARALLAX ZERO POINT", "APP": "CARRIED BY APPARENT FAINTNESS", "E": "CARRIED BY A PIPELINE DIFFERENCE"}
    if full:
        parts = []
        for kind in ("Z", "APP", "E"):
            nms = [n for n in full if checks[n]["kind"] == kind]
            if nms:
                parts.append(lab[kind] + " (" + ", ".join(f"{n}: {checks[n]['label']}" for n in nms) + ")")
        return "; ".join(parts), reads
    if part:
        return "PARTLY CARRIED (" + "; ".join(
            f"{n} {checks[n]['label']}: fall {reads[n][1] / checks[n]['base'] * 100:.0f} %, left {checks[n]['DX']:+.4f} +- {checks[n]['sX']:.4f} (z {checks[n]['DX'] / checks[n]['sX']:+.2f})"
            for n in part) + ")", reads
    if all(twins_ok.values()):
        return "THE DIFFERENCE SURVIVES EVERY CHECK", reads
    return "NO WORD (a gating twin failed; no check carries it)", reads


def jdump(o):
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, np.bool_):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    raise TypeError(type(o))


# ------------------------------------------------------------------ shared setup: P0 references, checks K1 / K2, cells
def setup(P):
    smp = load()
    R0 = {}
    for t in TAGS:
        o, SK, VT, un, s = reference(smp[t], t, {})
        R0[t] = dict(o=o, SK=SK, VT=VT, un=un, s=s, q=quantities(s, o))
    k1 = {}
    for t in TAGS:
        z = np.load(PZ.SKY_IN[t])
        k1[t] = int(sum(np.array_equal(R0[t]["SK"][k].astype(np.float32), z["H0_s"][k]) and
                        np.array_equal(R0[t]["VT"][k].astype(np.float32), z["H0_v"][k]) for k in range(NSKY)))
    P(f"  K1 this lane's sky copy at P0 equals ASX1's stored H0 skies: U {k1['U']}/64, V {k1['V']}/64 "
      f"({'PASS' if min(k1.values()) == NSKY else 'FAIL'})")
    if min(k1.values()) < NSKY:
        raise SystemExit("K1 failed")
    k2 = {}
    for t in TAGS:
        _, GLp = PZ.transformed(smp[t], 1.0, 0.05)
        _, GLm = transformed2(smp[t], 1.0, 0.05, 0.05)
        eq = 0
        for k in (0, 1, 2, 63):
            seed = PZ.SEED_SKY[t] + k
            a = PZ.sky_pz(GLp, PZ.base_draws(GLp, seed), np.random.default_rng([seed, 77, 0]), 1.0, 0.05, *PZ.WIN[t])
            b = sky2(GLm, PZ.base_draws(GLm, seed), np.random.default_rng([seed, 77, 0]), 1.0, 0.05, 0.05, *PZ.WIN[t])
            eq += int(np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1]))
        k2[t] = eq
    P(f"  K2 this lane's per-star sky function equals pz1_scan.sky_pz at b = +0.05 mas: U {k2['U']}/4, V {k2['V']}/4 "
      f"({'PASS' if min(k2.values()) == 4 else 'FAIL'})")
    if min(k2.values()) < 4:
        raise SystemExit("K2 failed")
    wide = {t: smp[t]["wide"] for t in TAGS}
    eg = q_edges(np.concatenate([R0[t]["q"]["lg"][wide[t]] for t in TAGS]), 6)
    ea = q_edges(np.concatenate([R0[t]["q"]["Mabs"][wide[t]] for t in TAGS]), 5)
    cells = {t: cells2(R0[t]["q"]["lg"], eg, R0[t]["q"]["Mabs"], ea, wide[t]) for t in TAGS}
    # Q4 overlap (non-velocity)
    mU, mV = R0["U"]["q"]["m"][wide["U"]], R0["V"]["q"]["m"][wide["V"]]
    lo = max(np.percentile(mU, 1), np.percentile(mV, 1)); hi = min(np.percentile(mU, 99), np.percentile(mV, 99))
    keep = {t: wide[t] & (R0[t]["q"]["m"] >= lo) & (R0[t]["q"]["m"] <= hi) for t in TAGS}
    em = q_edges(np.concatenate([R0[t]["q"]["m"][keep[t]] for t in TAGS]), 5)
    cq4 = {t: dict(app=cells2(R0[t]["q"]["lg"], eg, R0[t]["q"]["m"], em, keep[t]),
                   abs=np.where(keep[t], cells[t], -1)) for t in TAGS}
    slc = {}
    for j, (a, b) in enumerate(SLICES):
        t = "U" if b <= 250 else "V"
        slc[j] = (t, (R0[t]["q"]["d"] >= a) & (R0[t]["q"]["d"] < b))
    slc9 = {}
    for j, (a, b) in enumerate(SLICES9):
        t = "U" if b <= 250 else "V"
        slc9[j] = (t, (R0[t]["q"]["d"] >= a) & (R0[t]["q"]["d"] < b))
    P(f"  wide pools: U {wide['U'].sum():,d}, V {wide['V'].sum():,d}; Q4 overlap of m [{lo:.3f}, {hi:.3f}] keeps "
      f"U {keep['U'].sum():,d} ({keep['U'].sum() / wide['U'].sum() * 100:.1f} %), V {keep['V'].sum():,d} "
      f"({keep['V'].sum() / wide['V'].sum() * 100:.1f} %)")
    return dict(smp=smp, R0=R0, wide=wide, eg=eg, ea=ea, em=em, cells=cells, keep=keep, cq4=cq4, m_range=(lo, hi),
                slc=slc, slc9=slc9, k1=k1, k2=k2)


def q4_pair(S, vtU, VTU, vtV, VTV, exclU=None, exclV=None, boot=True, tag="Q4"):
    a = dUV(S["cq4"]["U"]["abs"], vtU, VTU, S["cq4"]["V"]["abs"], vtV, VTV, 30, exclU, exclV, boot, tag + "abs")
    p = dUV(S["cq4"]["U"]["app"], vtU, VTU, S["cq4"]["V"]["app"], vtV, VTV, 30, exclU, exclV, boot, tag + "app")
    return a, p


def q5_stats(S, vt, VT, excl=None, which="slc", tag="Q5"):
    """per-slice cell Deltas (primary cells) against the slice's own sample's skies. vt, VT: dicts by sample."""
    st = []
    for j, (t, msk) in S[which].items():
        c = np.where(msk, S["cells"][t], -1)
        st.append(cell_delta(c, vt[t], VT[t], 30, None if excl is None else excl, True, (t, tag, which, j)))
    return st


def rand_sd(S, vt, VT, kept, ndraw=20, excl=None):
    """SD of D_UV over random subsets of the wide pools with the kept counts (no bootstrap)."""
    vals = []
    for j in range(ndraw):
        rng = np.random.default_rng([SEED_RAND + j] + [crc(kept["U"]), crc(kept["V"])])
        cc = {}
        for t in TAGS:
            w = np.flatnonzero(S["wide"][t])
            pick = rng.choice(w, kept[t], replace=False)
            m = np.zeros(len(S["wide"][t]), bool); m[pick] = True
            cc[t] = np.where(m, S["cells"][t], -1)
        r = dUV(cc["U"], vt["U"], VT["U"], cc["V"], vt["V"], VT["V"], 30, excl, excl, False, "rand")
        vals.append(r["val"])
    return float(np.std(vals, ddof=1)), vals
