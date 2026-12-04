#!/usr/bin/env python3
"""DR4FA1 common machinery (criteria FROZEN_CRITERIA.md, committed alone first as e08b30c962).

Loading through DR4RS1 (rs1_run.load / star_cols, imported unchanged); the wide pool (2-30 kAU of DR4RC1's lab0);
per-pair s, M, g_N = G M / s^2, v2 = G M / s, m (apparent G of the fainter star), M_abs; the 64 Newton skies.
Generic matched-halves Delta machinery, plants (TP6_f, A*_f, B*), the word rule.  POST HOC, information only.
Matching on g_N does not depend on the footing (cells are quantiles); a0 enters only the planted templates.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import math, os, zlib
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(ROOT, "_external_data", "dr4fa1_work")
RS1_DIR = os.path.join(ROOT, "closure_2026_12_04", "DR4RS1_what_the_chance_rung_selects")
HDR = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. POST HOC, information only."
TAGS = ["U", "V"]
FOOTS = ["canonical", "alt"]
NSKY = 64
NBOOT = 200
MINN = 5
MINN_UV = 20
NCELL = 14
SEED = 20261204700
TWIN_SKIES = list(range(0, 10))
POWER_SKIES = list(range(10, 30))
CAL_SKIES = list(range(54, 64))
ROW_TARGET = 0.0836          # DR4RS1 V G_faint row (matched s), the size A* and B* are scaled to
TP6_GINF = {"canonical": 1.0725, "alt": 1.0900}
B_M0 = 13.0
E1_LIMIT = 1.30
POWER_MIN = 0.80

_RS = None


def rs():
    global _RS
    if _RS is None:
        sys.path.insert(0, RS1_DIR)
        import rs1_run as R  # noqa: E402  (imports DR4ZX1 -> ASX1 -> sx1_run / cs1_mocks with their guards)
        sys.path.pop(0)
        _RS = R
    return _RS


def wbp():
    return rs().wbp


def a0_of(f):
    w = wbp()
    return {"canonical": w.A0_CAN, "alt": w.A0_ALT}[f]


def rng_of(*key):
    return np.random.default_rng([SEED] + [zlib.crc32(x.encode()) if isinstance(x, str) else int(x) for x in key])


# ------------------------------------------------------------------ loading (cached in WORK, never in git)
def cache_path(t):
    return os.path.join(WORK, f"fa1_pool_{t}.npz")


def build_cache():
    """wide-pool arrays per sample from DR4RS1's loader; the 64 H0 skies (and COMP skies) restricted to the pool."""
    R = rs()
    os.makedirs(WORK, exist_ok=True)
    smp = R.load()
    A = R.A
    skX, vtX, _ = A.SX.SM.extended_model("thermal")
    VT = wbp().VTCAP
    modmed = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < VT)]) for lo, hi in zip(R.EDGES[:-1], R.EDGES[1:])])
    del skX, vtX
    norm_sub = np.array([modmed[R.NCL + k // 2] for k in range(R.NSUB)])
    for t in TAGS:
        X = smp[t]
        lab0 = (X.s >= 0.3) & (X.s < 30)
        wide = lab0 & (X.s >= 2.0) & (X.s < 30.0)
        c, _ = R.star_cols(X)
        m = np.maximum(c["phot_g_mean_mag1"], c["phot_g_mean_mag2"])
        z = np.load(os.path.join(R.INP, f"asx1_skies_{t}.npz"))
        w = np.flatnonzero(wide)
        np.savez(cache_path(t), idx=w, s=X.s[w], vt=X.vt[w], M=X.M[w], d=X.d[w], m=m[w],
                 sky_s=z["H0_s"][:, w].astype(float), sky_v=z["H0_v"][:, w].astype(float),
                 comp_s=z["COMP_s"][:, w].astype(float), comp_v=z["COMP_v"][:, w].astype(float),
                 norm_sub=norm_sub, n_sample=X.n)


class Pool:
    pass


def load_pool(t, with_data_vt):
    if not os.path.exists(cache_path(t)):
        build_cache()
    z = np.load(cache_path(t))
    P = Pool(); P.t = t
    for k in ("idx", "s", "M", "d", "m", "sky_s", "sky_v", "comp_s", "comp_v", "norm_sub"):
        setattr(P, k, z[k])
    P.vt = z["vt"] if with_data_vt else None
    P.n = len(P.s)
    w = wbp()
    P.gN = w.G * P.M * w.MSUN / (P.s * w.KAU) ** 2
    P.gN_sky = w.G * P.M[None, :] * w.MSUN / (P.sky_s * w.KAU) ** 2
    P.v2 = w.G * P.M * w.MSUN / (P.s * w.KAU)
    P.v2_sky = w.G * P.M[None, :] * w.MSUN / (P.sky_s * w.KAU)
    P.Mabs = P.m - 5 * np.log10(P.d / 10.0)
    P.sub = sub_of(P.s)
    P.sub_sky = np.array([sub_of(P.sky_s[k]) for k in range(NSKY)])
    return P


def sub_of(s):
    return rs().sub_of(s)


def fine_sep_of(s):
    """28 fine separation bins: each of DR4RS1's 14 sub-bins halved in log s."""
    E = rs().SUB_EDGES
    fe = []
    for lo, hi in zip(E[:-1], E[1:]):
        fe += [lo, math.sqrt(lo * hi)]
    fe = np.array(fe + [E[-1]])
    k = np.searchsorted(fe, s, "right") - 1
    return np.where((k >= 0) & (k < 28), k, -1)


# ------------------------------------------------------------------ generic cells
def q_edges(x, nb):
    e = np.quantile(x, np.linspace(0, 1, nb + 1))
    e[0], e[-1] = -np.inf, np.inf
    return e


def cell_of(x, edges):
    k = np.searchsorted(edges, x, "right") - 1
    return np.clip(k, 0, len(edges) - 2)


def halves(cell, v, ncell):
    """1 = upper half of v inside each cell (rank, ties by pair order), 0 = lower half."""
    lab = np.full(len(v), -1)
    for k in range(ncell):
        ib = np.flatnonzero(cell == k)
        if len(ib) < 2:
            continue
        o = np.argsort(v[ib], kind="stable")
        rk = np.empty(len(ib), int); rk[o] = np.arange(len(ib))
        lab[ib] = (rk * 2) // len(ib)
    return lab


def group_medians(key, vt, nkey):
    VT = wbp().VTCAP
    ok = (key >= 0) & (vt < VT)
    out = np.full(nkey, np.nan); n = np.zeros(nkey, int)
    k, v = key[ok], vt[ok]
    o = np.argsort(k, kind="stable"); k, v = k[o], v[o]
    u, st = np.unique(k, return_index=True)
    en = np.append(st[1:], len(k))
    for kk, a, b in zip(u, st, en):
        n[kk] = b - a
        if b - a >= 2:
            out[kk] = np.median(v[a:b])
    return out, n


def group_boot(key, vt, nkey, bkey):
    VT = wbp().VTCAP
    ok = (key >= 0) & (vt < VT)
    e = np.full(nkey, np.nan)
    k, v = key[ok], vt[ok]
    o = np.argsort(k, kind="stable"); k, v = k[o], v[o]
    u, st = np.unique(k, return_index=True)
    en = np.append(st[1:], len(k))
    for kk, a, b in zip(u, st, en):
        if b - a >= 2:
            x = v[a:b]
            idx = rng_of("boot", *bkey, int(kk)).integers(0, len(x), (NBOOT, len(x)))
            e[kk] = np.median(x[idx], axis=1).std(ddof=1)
    return e


class Spec:
    """a matched-halves (ngrp 2) or single-group (ngrp 1) cell layout with its unplanted Newton stack."""

    def __init__(self, P, name, cell_d, cell_sky, grp, ncell, ngrp, norm=None):
        self.P, self.name, self.cell_d, self.cell_sky, self.grp, self.ncell, self.ngrp = P, name, cell_d, cell_sky, grp, ncell, ngrp
        self.K = ncell * ngrp
        med = np.empty((NSKY, self.K))
        for k in range(NSKY):
            med[k] = group_medians(self.key(cell_sky[k]), P.sky_v[k], self.K)[0]
        if norm is None:
            allm = np.empty((NSKY, ncell))
            for k in range(NSKY):
                allm[k] = group_medians(np.where(grp >= 0, cell_sky[k], -1), P.sky_v[k], ncell)[0]
            norm = np.nanmean(allm, 0)
        self.norm = np.asarray(norm, float)
        self.nk = np.repeat(self.norm, ngrp)
        self.stack = med / self.nk[None, :] - 1          # unplanted mock r_b per sky

    def key(self, cell):
        return np.where((cell >= 0) & (self.grp >= 0), cell * self.ngrp + np.maximum(self.grp, 0), -1)

    def delta(self, vt, cell, excl=None, bkey=("x",)):
        r_med, n = group_medians(self.key(cell), vt, self.K)
        e = group_boot(self.key(cell), vt, self.K, bkey) / self.nk
        r = r_med / self.nk - 1
        NS = self.stack if excl is None else self.stack[np.arange(NSKY) != excl]
        D = r - np.nanmean(NS, 0)
        S = np.sqrt(e ** 2 + np.nanstd(NS, 0, ddof=1) ** 2 / NS.shape[0])
        return D.reshape(self.ncell, self.ngrp), S.reshape(self.ncell, self.ngrp), n.reshape(self.ncell, self.ngrp)

    def matched(self, vt, cell, excl=None, bkey=("x",), minn=MINN):
        D, S, n = self.delta(vt, cell, excl, bkey)
        ok = np.isfinite(D[:, 0]) & np.isfinite(D[:, 1]) & np.isfinite(S[:, 0]) & np.isfinite(S[:, 1]) & (n[:, 0] >= minn) & (n[:, 1] >= minn)
        w = 1 / (S[ok, 0] ** 2 + S[ok, 1] ** 2)
        d = D[ok, 1] - D[ok, 0]
        val = float(np.sum(w * d) / np.sum(w)); sig = float(1 / math.sqrt(np.sum(w)))
        return dict(val=val, sig=sig, z=val / sig, ncell=int(ok.sum()), D=D, S=S, n=n)

    # convenience: the data, or sky i (optionally with a planted vtilde) as data
    def data(self, bkey=("data",)):
        return self.matched(self.P.vt, self.cell_d, None, (self.name,) + tuple(bkey))

    def sky(self, i, vt=None, bkey=("sky",)):
        v = self.P.sky_v[i] if vt is None else vt
        return self.matched(v, self.cell_sky[i], i, (self.name,) + tuple(bkey) + (i,))


# ------------------------------------------------------------------ the rows
ROWS = ["F_s", "C1", "G_m", "C1v", "V_m", "S_m", "C1a", "G_ma", "AmA", "AaM"]
ROW_TEXT = {
    "F_s": "faint - bright (apparent m) at matched s (DR4RS1's row)",
    "C1": "faint - bright (apparent m) at matched g_N  [HEADLINE]",
    "G_m": "low g_N - high g_N at matched apparent m",
    "C1v": "faint - bright (apparent m) at matched G M / s",
    "V_m": "low G M / s - high G M / s at matched apparent m",
    "S_m": "wide s - narrow s at matched apparent m (information)",
    "C1a": "faint - bright (absolute M_abs) at matched g_N (variant)",
    "G_ma": "low g_N - high g_N at matched absolute M_abs (variant)",
    "AmA": "faint - bright apparent at matched absolute (information)",
    "AaM": "faint - bright absolute at matched apparent (information)",
}


def build_specs(P, M_override=None, rows=ROWS):
    """M_override: scrambled masses (T-S) -> g_N / v2 cells and labels from them."""
    w = wbp()
    M = P.M if M_override is None else M_override
    lg = np.log10(w.G * M * w.MSUN / (P.s * w.KAU) ** 2)
    lg_sky = np.log10(w.G * M[None, :] * w.MSUN / (P.sky_s * w.KAU) ** 2)
    lv = np.log10(w.G * M * w.MSUN / (P.s * w.KAU))
    lv_sky = np.log10(w.G * M[None, :] * w.MSUN / (P.sky_s * w.KAU))
    ls, ls_sky = np.log10(P.s), np.log10(P.sky_s)
    m, Ma = P.m, P.Mabs
    sp = {}

    def by_var(name, x, xs, split):
        e = q_edges(x, NCELL)
        cd = cell_of(x, e)
        cs = np.array([cell_of(xs[k], e) for k in range(NSKY)]) if xs is not None else np.tile(cd, (NSKY, 1))
        sp[name] = Spec(P, name, cd, cs, halves(cd, split, NCELL), NCELL, 2)
        if xs is None:
            sp[name].cell_fn = lambda s_arr, cd=cd: cd
        else:
            kind = "g" if xs is lg_sky else "v"
            def fn(s_arr, e=e, kind=kind):
                x = (np.log10(w.G * M * w.MSUN / (s_arr * w.KAU) ** 2) if kind == "g"
                     else np.log10(w.G * M * w.MSUN / (s_arr * w.KAU)))
                return cell_of(x, e)
            sp[name].cell_fn = fn

    for r in rows:
        if r == "F_s":
            sp[r] = Spec(P, r, P.sub, P.sub_sky, halves(P.sub, m, NCELL), NCELL, 2, norm=P.norm_sub)
            sp[r].cell_fn = sub_of
        elif r == "C1":
            by_var(r, lg, lg_sky, m)
        elif r == "G_m":
            by_var(r, m, None, -lg)
        elif r == "C1v":
            by_var(r, lv, lv_sky, m)
        elif r == "V_m":
            by_var(r, m, None, -lv)
        elif r == "S_m":
            by_var(r, m, None, ls)
        elif r == "C1a":
            by_var(r, lg, lg_sky, Ma)
        elif r == "G_ma":
            by_var(r, Ma, None, -lg)
        elif r == "AmA":
            by_var(r, Ma, None, m)
        elif r == "AaM":
            by_var(r, m, None, Ma)
    return sp


# ------------------------------------------------------------------ second question: U vs V on a common 2-D grid
def uv_edges(PU, PV):
    lg = np.log10(np.concatenate([PU.gN, PV.gN])); Ma = np.concatenate([PU.Mabs, PV.Mabs])
    return q_edges(lg, 6), q_edges(Ma, 5)


def uv_spec(P, eg, ea, which="2d"):
    lg, lg_sky = np.log10(P.gN), np.log10(P.gN_sky)
    if which == "2d":
        cd = cell_of(lg, eg) * 5 + cell_of(P.Mabs, ea)
        cs = np.array([cell_of(lg_sky[k], eg) * 5 + cell_of(P.Mabs, ea) for k in range(NSKY)]); nc = 30
    elif which == "g":
        cd = cell_of(lg, eg); cs = np.array([cell_of(lg_sky[k], eg) for k in range(NSKY)]); nc = 6
    elif which == "a":
        cd = cell_of(P.Mabs, ea); cs = np.tile(cd, (NSKY, 1)); nc = 5
    else:
        cd = np.zeros(P.n, int); cs = np.zeros((NSKY, P.n), int); nc = 1
    return Spec(P, "UV" + which, cd, cs, np.zeros(P.n, int), nc, 1)


def uv_diff(spU, spV, vtU, cellU, vtV, cellV, exclU=None, exclV=None, bkey=("uv",), minn=MINN_UV):
    DU, SU, nU = spU.delta(vtU, cellU, exclU, bkey + ("U",))
    DV, SV, nV = spV.delta(vtV, cellV, exclV, bkey + ("V",))
    DU, SU, nU, DV, SV, nV = DU[:, 0], SU[:, 0], nU[:, 0], DV[:, 0], SV[:, 0], nV[:, 0]
    ok = np.isfinite(DU) & np.isfinite(DV) & np.isfinite(SU) & np.isfinite(SV) & (nU >= minn) & (nV >= minn)
    w = 1 / (SU[ok] ** 2 + SV[ok] ** 2)
    val = float(np.sum(w * (DV[ok] - DU[ok])) / np.sum(w)); sig = float(1 / math.sqrt(np.sum(w)))
    return dict(val=val, sig=sig, z=val / sig, ncell=int(ok.sum()), DU=DU, DV=DV, SU=SU, SV=SV, nU=nU, nV=nV)


# ------------------------------------------------------------------ plants (factor on a mock sky's vtilde)
def law_factor(P, i, amp, foot, M=None, s=None):
    """TP6 shape: 1 + amp yE / (yE + y), y = G M / s_mock^2 / a0_f (projected; not re-conditioned)."""
    w = wbp(); a0 = a0_of(foot); yE = w.y_extN(a0)
    M_ = P.M if M is None else M
    s_ = P.sky_s[i] if s is None else s
    y = w.G * M_ * w.MSUN / (s_ * w.KAU) ** 2 / a0
    return 1.0 + amp * yE / (yE + y)


def tp6_factor(P, i, foot):
    return law_factor(P, i, TP6_GINF[foot] - 1.0, foot)


def faint_factor(P, beta):
    return 1.0 + beta * np.maximum(0.0, P.m - B_M0)


# ------------------------------------------------------------------ word rule (section 7)
def word(C1, sC1, Gm, sG, kA, kB, gB, powC1, powG, e1=1.0):
    sC1 = sC1 * e1; sG = sG * e1
    zF = (C1 - kA) / sC1; zB = (kB - C1) / sC1; zG = (Gm - gB) / sG
    if powC1 < POWER_MIN:
        return "NOT SEPARATED (no power)", zF, zB, zG
    usable = powG >= POWER_MIN
    tag = "" if usable else " (second arm without power)"
    gh = zG >= 2 if usable else None
    if zF >= 2 and zB < 2 and (not usable or not gh):
        w = "FAINTNESS CARRIES IT"
    elif zF < 2 and zB >= 2 and (not usable or gh):
        w = "ACCELERATION CARRIES IT"
    elif zF >= 2 and (zB >= 2 or (usable and gh)):
        w = "BOTH CARRY PART"
    else:
        w = "NOT SEPARATED"
    return w + tag, zF, zB, zG


def uv_word(D, sD, bUV, powUV):
    if powUV < POWER_MIN:
        return "NOT DECIDABLE (no power)"
    if abs(D) / sD >= 2:
        return "U AND V DIFFER"
    if abs(D - bUV) / sD >= 2:
        return "U AND V AGREE AT MATCHED ACCELERATION AND MAGNITUDE"
    return "NOT DECIDABLE"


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
