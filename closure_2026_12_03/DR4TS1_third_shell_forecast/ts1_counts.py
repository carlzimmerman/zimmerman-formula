#!/usr/bin/env python3
"""DR4TS1 step 1: counts WITHOUT new data and WITHOUT any velocity (forecast for a third Gaia DR4 wide-binary shell beyond 500 pc).

Reads ONLY non-velocity columns of the DR4CS1 shell extract (parallax > 1.75 mas, so it reaches about 571 pc):
  stage_A.npz: source_id, ra, dec, parallax, parallax_error, pmra_error, pmdec_error (errors only), phot_g_mean_mag, bp_rp, ruwe,
               ipd_frac_multi_peak, l, b.  The keys pmra, pmdec and radial_velocity are REFUSED by a guard (never loaded).
  stage_D.npz: a, b, th (the builder's cleaned candidate pairs; its stage-C pair search is the builder's own selection).
  stage_F.npz: a, b, R only (Xc, whose column 7 is a relative-proper-motion statistic, is REFUSED).
  AV_sfd98.npz: av.
No proper-motion difference, v_perp, vtilde or RV difference is formed for any pair at any distance.  The velocity-acting cuts
(RV screen, triple search, R_chance outside the needed set, vtilde error) are NOT applied here; their pass fractions are taken from
the published samples (U: DR4SX1, 23,524 pairs; V: DR4UX1, 27,418 pairs) by comparing counts.

Outputs ts1_counts.json / .out: (1) non-velocity cut flow per 10 pc distance slice x separation bin, 0-571 pc; (2) the ratio
"published sample / this count" per bin for U (0-250) and V (250-500); (3) the 500-560 pc slab anchor; (4) the clean-set and cell
counts in the slab; (5) the empirical angular completeness C(theta) of pairs passing the non-velocity cuts (Poisson fit
N_jk = A_j B_k C(s_j / d_k), 10 pc slices); (6) the vertical density profile of field stars (scale height); (7) the DR4 error-vs-G medians;
(8) R_chance < 0.01 fraction against distance in the needed 2-30 kAU set.
  caffeinate -i nice -n 10 python3 -I -B ts1_counts.py
kappa = 1/2 FITTED; footings never pooled; adopts nothing.  No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import csv, json, math, os, socket, time
import numpy as np
from scipy.optimize import minimize


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4TS1)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PREP = os.path.join(ROOT, "prep_2026/gaia_dr4_prep")
sys.path.insert(0, PREP)
import wide_binary_pipeline as wbp  # noqa: E402  (read-only)
sys.path.pop(0)
SH = os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_shell")
SEXT = os.path.join(SH, "side/real_research/data/widebinaries/dr4_extract")
CAT_U = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv")
CAT_V = os.environ.get("TS1_CAT_V", "")
FORBIDDEN = {"pmra", "pmdec", "radial_velocity", "Xc"}
EDGES = [0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 100.0]
NB = len(EDGES) - 1
CLOSE, MID, FAR = list(range(0, 5)), list(range(5, 12)), list(range(12, 15))
DSL = list(np.arange(0.0, 561.0, 10.0)) + [571.43]
HDR = "kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."
LINES = []


def P(s=""):
    print(s, flush=True); LINES.append(s)


class Guard:
    """np.load wrapper that refuses every velocity column (and stage F's Xc) by key."""
    def __init__(self, path):
        self.z = np.load(path)
        self.files = [k for k in self.z.files]

    def __getitem__(self, k):
        if k in FORBIDDEN:
            raise RuntimeError(f"DR4TS1 guard: column {k} refused (velocity or velocity-derived)")
        return self.z[k]


def ang_sep_arcsec(ra1, dec1, ra2, dec2):
    """the builder's haversine (build_catalog.ang_sep_arcsec, copied verbatim to avoid importing the builder)."""
    r1, d1, r2, d2 = map(np.radians, (ra1, dec1, ra2, dec2))
    h = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(h))) * 3600


def sep_bin(s_kau):
    j = np.searchsorted(EDGES, s_kau, "right") - 1
    return np.where((s_kau >= EDGES[0]) & (s_kau < EDGES[-1]), j, -1)


def band_counts(cnt):
    return dict(close=int(cnt[CLOSE].sum()), mid=int(cnt[MID].sum()), far=int(cnt[FAR].sum()))


def main():
    t0 = time.time()
    P("DR4TS1 counts (non-velocity columns only; no pair velocity formed at any distance). " + HDR)
    S = Guard(os.path.join(SEXT, "stage_A.npz"))
    cols = ("source_id", "ra", "dec", "parallax", "parallax_error", "pmra_error", "pmdec_error", "phot_g_mean_mag", "bp_rp", "ruwe",
            "ipd_frac_multi_peak", "l", "b")
    A = {k: S[k] for k in cols}
    nstar = len(A["source_id"])
    D = Guard(os.path.join(SEXT, "stage_D.npz"))
    a, b, thD = D["a"], D["b"], D["th"]
    av = np.load(os.path.join(SEXT, "AV_sfd98.npz"))["av"]
    P(f"  stage A {nstar:,d} stars; stage D {len(a):,d} candidate pairs; loaded in {time.time() - t0:.0f} s")
    RES = {"inputs": dict(stage_A_rows=nstar, stage_D_pairs=int(len(a)))}
    # ------------------------------------------------------------ pair quantities (no velocity)
    p1, p2 = A["parallax"][a], A["parallax"][b]
    e1, e2 = A["parallax_error"][a].astype(float), A["parallax_error"][b].astype(float)
    d1, d2 = 1000 / p1, 1000 / p2
    dist = 0.5 * (d1 + d2)
    sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2)
    th = ang_sep_arcsec(A["ra"][a], A["dec"][a], A["ra"][b], A["dec"][b])
    sep_kau = 1000 / p1 * th / 1e3
    g1, g2 = A["phot_g_mean_mag"][a].astype(float), A["phot_g_mean_mag"][b].astype(float)
    MG1, MG2 = g1 - 5 * np.log10(dist / 10), g2 - 5 * np.log10(dist / 10)
    Mt = wbp.mass_of_MG(MG1) + wbp.mass_of_MG(MG2)
    r1, r2 = A["ruwe"][a].astype(float), A["ruwe"][b].astype(float)
    i1, i2 = A["ipd_frac_multi_peak"][a], A["ipd_frac_multi_peak"][b]
    cuts = [("|b|>15", np.abs(A["b"][a]) > 15), ("G<17 both", (g1 < 17) & (g2 < 17)),
            ("plx S/N>=40 both", (p1 / e1 >= 40) & (p2 / e2 >= 40)),
            ("plx consistency (cut 5)", np.abs(d1 - d2) < np.minimum(4 * sd, 8)),
            ("0.3<=s<100 kAU", (sep_kau >= 0.3) & (sep_kau < 100)),
            ("RUWE<1.4 both", (r1 < 1.4) & (r2 < 1.4)), ("ipd_frac_multi_peak<=2 both", (i1 <= 2) & (i2 <= 2)),
            ("mass range", (Mt > 0.464) & (Mt < 4.31)), ("A_V<0.5 both", (av[a] < 0.5) & (av[b] < 0.5))]
    jb = sep_bin(sep_kau)
    ks = np.searchsorted(DSL, dist, "right") - 1
    inr = (dist >= 0) & (dist < DSL[-1])
    keep = np.ones(len(a), bool)
    flow = {}
    for name, m in cuts:
        keep &= m
        flow[name] = {f"{lo:.0f}-{hi:.0f}": int((keep & (dist >= lo) & (dist < hi)).sum())
                      for lo, hi in ((0, 250), (250, 500), (500, 560), (500, 571.43))}
    RES["nonvel_cut_flow"] = flow
    P("  non-velocity cut flow (pairs, by window of mean distance):")
    for name in flow:
        P(f"    {name:30s} " + "  ".join(f"{w} {n:>8,d}" for w, n in flow[name].items()))
    # ------------------------------------------------------------ counts per slice x bin
    M = np.zeros((len(DSL) - 1, NB), int)
    sel = keep & inr & (jb >= 0)
    np.add.at(M, (ks[sel], jb[sel]), 1)
    RES["slices"] = [[float(DSL[k]), float(DSL[k + 1])] for k in range(len(DSL) - 1)]
    RES["counts_slice_bin"] = M.tolist()
    # also without the RUWE and ipd cuts (information: what the two blend-sensitive cuts remove, by angle)
    keep_noRI = np.ones(len(a), bool)
    for name, m in cuts:
        if name not in ("RUWE<1.4 both", "ipd_frac_multi_peak<=2 both"):
            keep_noRI &= m
    M2 = np.zeros_like(M)
    sel2 = keep_noRI & inr & (jb >= 0)
    np.add.at(M2, (ks[sel2], jb[sel2]), 1)
    RES["counts_slice_bin_noRUWEipd"] = M2.tolist()

    def win(lo, hi, MM=M):
        k = [i for i in range(len(DSL) - 1) if DSL[i] >= lo - 1e-9 and DSL[i + 1] <= hi + 1e-9]
        return MM[k].sum(0)
    W = {"0-250": win(0, 250), "250-500": win(250, 500), "500-560": win(500, 560), "500-571": win(500, 571.43)}
    # ------------------------------------------------------------ published samples per bin (non-velocity columns of their CSVs)
    def cat_counts(path, lo, hi):
        s, d = [], []
        with open(path) as f:
            for r in csv.DictReader(f):
                s.append(float(r["sep_kAU"])); d.append(float(r["d_pc"]))
        s, d = np.array(s), np.array(d)
        assert np.all((d >= lo) & (d < hi))
        j = sep_bin(s)
        return np.bincount(j[j >= 0], minlength=NB), len(s)
    nU, NU = cat_counts(CAT_U, 0, 250)
    nV, NV = cat_counts(CAT_V, 250, 500)
    fU = nU / np.maximum(W["0-250"], 1)
    fV = nV / np.maximum(W["250-500"], 1)
    RES["published"] = dict(U=dict(n=NU, per_bin=nU.tolist()), V=dict(n=NV, per_bin=nV.tolist()))
    RES["windows"] = {k: v.tolist() for k, v in W.items()}
    RES["f_vel"] = dict(U=fU.tolist(), V=fV.tolist())
    P("")
    P("  per bin (kAU)      | 0-250 nonvel | U pub | U/nonvel | 250-500 nonvel | V pub | V/nonvel | 500-560 nonvel | 500-571 nonvel")
    for j in range(NB):
        P(f"   {EDGES[j]:6.2f}-{EDGES[j + 1]:6.2f} | {W['0-250'][j]:12,d} | {nU[j]:5,d} | {fU[j]:8.3f} | {W['250-500'][j]:14,d} | {nV[j]:5,d} | "
          f"{fV[j]:8.3f} | {W['500-560'][j]:14,d} | {W['500-571'][j]:14,d}")
    for nm, idx in (("close 0.3-2", CLOSE), ("mid 2-30", MID), ("far 30-100", FAR)):
        P(f"   {nm:13s}   | {W['0-250'][idx].sum():12,d} | {nU[idx].sum():5,d} | {nU[idx].sum() / W['0-250'][idx].sum():8.3f} | "
          f"{W['250-500'][idx].sum():14,d} | {nV[idx].sum():5,d} | {nV[idx].sum() / W['250-500'][idx].sum():8.3f} | {W['500-560'][idx].sum():14,d} | "
          f"{W['500-571'][idx].sum():14,d}")
    # slab anchor: non-velocity count x V's velocity-cut fraction per bin
    slab = W["500-560"] * fV
    RES["slab_500_560"] = dict(nonvel=W["500-560"].tolist(), est_V_cuts=slab.tolist(), est_bands=dict(
        close=float(slab[CLOSE].sum()), mid=float(slab[MID].sum()), far=float(slab[FAR].sum())))
    P(f"  SLAB 500-560 pc (anchor; V's velocity-cut fractions per bin applied, R_chance trend not yet): close {slab[CLOSE].sum():.0f}, "
      f"mid {slab[MID].sum():.0f}, far {slab[FAR].sum():.0f}")
    # ------------------------------------------------------------ slab: cells and clean set (non-velocity columns)
    ms = keep & (dist >= 500) & (dist < 560) & (sep_kau >= 0.3) & (sep_kau < 30)
    rmax = np.fmax(r1, r2)[ms]; gf = np.fmax(g1, g2)[ms]; thm = th[ms]; sm = sep_kau[ms]
    re_ = np.quantile(rmax, [1 / 3, 2 / 3]); ge_ = np.quantile(gf, [1 / 3, 2 / 3])
    cl = sm < 2
    ir = np.searchsorted(re_, rmax, "left"); ig = np.searchsorted(ge_, gf, "left")
    cells = {f"r{x}g{y}": dict(close=int(((ir == x) & (ig == y) & cl).sum()), mid=int(((ir == x) & (ig == y) & ~cl).sum()))
             for x in range(3) for y in range(3)}
    clean_own = (rmax <= re_[0]) & (gf <= ge_[0]) & (thm > 4.0)
    clean_V = (rmax <= 1.0122) & (gf <= 14.750) & (thm > 4.0)
    clean2_own = (rmax <= re_[0]) & (gf <= ge_[0]) & (thm > 2.0)
    RES["slab_cells_nonvel"] = dict(ruwe_edges=re_.tolist(), gfaint_edges=ge_.tolist(), cells=cells,
                                    clean_own_terciles=dict(close=int((clean_own & cl).sum()), mid=int((clean_own & ~cl).sum())),
                                    clean_V_edges=dict(close=int((clean_V & cl).sum()), mid=int((clean_V & ~cl).sum())),
                                    clean_theta2_info=dict(close=int((clean2_own & cl).sum()), mid=int((clean2_own & ~cl).sum())),
                                    theta_close_range_arcsec=[float(thm[cl].min()) if cl.any() else None,
                                                              float(thm[cl].max()) if cl.any() else None],
                                    frac_close_ruwe_top_third_V_edge=float(np.mean(rmax[cl] > 1.0451)) if cl.any() else None)
    P(f"  slab 500-560 non-velocity cells (own RUWE edges {re_.round(4).tolist()}, G edges {ge_.round(3).tolist()}): " +
      ", ".join(f"{k} {v['close']}/{v['mid']}" for k, v in cells.items()))
    P(f"  slab clean set before Q2 (own terciles, > 4 arcsec): close {int((clean_own & cl).sum())}, mid {int((clean_own & ~cl).sum())}; "
      f"V's absolute edges: close {int((clean_V & cl).sum())}, mid {int((clean_V & ~cl).sum())}; information > 2 arcsec: close "
      f"{int((clean2_own & cl).sum())}, mid {int((clean2_own & ~cl).sum())}")
    if cl.any():
        P(f"  slab close pairs: theta {thm[cl].min():.2f}-{thm[cl].max():.2f} arcsec; fraction with RUWE_max above V's top-tercile edge 1.0451: "
          f"{np.mean(rmax[cl] > 1.0451):.3f} (mid: {np.mean(rmax[~cl] > 1.0451):.3f})")
    # same for V's window (calibration of the information above)
    mv = keep & (dist >= 250) & (dist < 500) & (sep_kau >= 0.3) & (sep_kau < 2)
    P(f"  250-500 non-velocity close pairs: fraction with RUWE_max > 1.0451: {np.mean(np.fmax(r1, r2)[mv] > 1.0451):.3f}")
    # ------------------------------------------------------------ C(theta): Poisson fit N_jk = A_j B_k C(s_j / d_k)
    kk = [k for k in range(len(DSL) - 1) if DSL[k] >= 20 and DSL[k + 1] <= 560.01]
    jj = list(range(12))
    Y = M[np.ix_(kk, jj)].astype(float)
    sc = np.sqrt(np.array(EDGES[:-1]) * np.array(EDGES[1:]))[jj] * 1e3
    dc = np.array([0.5 * (DSL[k] + DSL[k + 1]) for k in kk])
    TH = sc[None, :] / dc[:, None]                      # arcsec (AU / pc)
    # finite-width bins: average C over log s within the bin and over the slice (5 x 5 sub-grid)
    sub_s = [np.geomspace(EDGES[j], EDGES[j + 1], 7)[1:-1] * 1e3 for j in jj]
    sub_d = [np.linspace(DSL[k], DSL[k + 1], 7)[1:-1] for k in kk]

    def Cfun(theta, t50, w, pinf=1.0):
        return pinf / (1 + np.exp(-(np.log(theta) - math.log(t50)) / w))

    def Cbin(t50, w):
        out = np.empty((len(kk), len(jj)))
        for x, ds in enumerate(sub_d):
            for y, ss in enumerate(sub_s):
                out[x, y] = Cfun(ss[None, :] / ds[:, None], t50, w).mean()
        return out

    def nll(par):
        lA = par[:len(jj)]; lB = par[len(jj):len(jj) + len(kk)]; t50, w = math.exp(par[-2]), math.exp(par[-1])
        mu = np.exp(lA[None, :] + lB[:, None]) * Cbin(t50, w)
        return float(np.sum(mu - Y * np.log(np.maximum(mu, 1e-300))))
    x0 = np.concatenate([np.log(np.maximum(Y.sum(0), 1) / len(kk)), np.zeros(len(kk)), [math.log(1.0), math.log(0.4)]])
    x0[len(jj):len(jj) + len(kk)] = np.log(np.maximum(Y.sum(1), 1) / np.maximum(Y.sum(1).mean(), 1))
    best = None
    for t in (0.6, 1.0, 1.6):
        for w_ in (0.25, 0.5):
            x0[-2], x0[-1] = math.log(t), math.log(w_)
            r = minimize(nll, x0.copy(), method="L-BFGS-B", options=dict(maxiter=5000))
            if best is None or r.fun < best.fun:
                best = r
    t50, w = math.exp(best.x[-2]), math.exp(best.x[-1])
    lA = best.x[:len(jj)]; lB = best.x[len(jj):len(jj) + len(kk)]
    mu = np.exp(lA[None, :] + lB[:, None]) * Cbin(t50, w)
    dev = 2 * np.sum(np.where(Y > 0, Y * np.log(np.maximum(Y, 1e-300) / mu), 0) - (Y - mu))
    # profile error on t50 (delta nll = 0.5 scan)
    def prof(lt):
        def f(q):
            return nll(np.concatenate([q[:-1], [lt], q[-1:]]))
        q0 = np.concatenate([best.x[:-2], best.x[-1:]])
        return minimize(f, q0, method="L-BFGS-B", options=dict(maxiter=3000)).fun
    grid = np.log(t50) + np.linspace(-0.15, 0.15, 7)
    pv = np.array([prof(g) for g in grid])
    ok_ = pv - best.fun <= 0.5
    t50_lo, t50_hi = float(np.exp(grid[ok_].min())), float(np.exp(grid[ok_].max()))
    RES["C_theta"] = dict(form="C = 1 / (1 + exp(-(ln theta - ln t50) / w)), theta in arcsec", t50=t50, w=w, t50_profile_range_grid=[t50_lo, t50_hi],
                          deviance=float(dev), dof=int(Y.size - len(best.x)), slices=[DSL[k] for k in kk],
                          C_at=dict({f"{x:.2f}": float(Cfun(x, t50, w)) for x in (0.3, 0.4, 0.5, 0.6, 0.8, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0)}))
    P("")
    P(f"  C(theta) fit (pairs passing the non-velocity cuts, 0.3-30 kAU, 20-560 pc): t50 {t50:.3f} arcsec (profile range on grid "
      f"{t50_lo:.3f}-{t50_hi:.3f}), width {w:.3f} in ln theta; deviance {dev:.0f} on {Y.size - len(best.x)} dof")
    P("   C at theta: " + ", ".join(f"{k}\" {v:.3f}" for k, v in RES["C_theta"]["C_at"].items()))
    # same fit with the RUWE and ipd cuts removed (information: how much of C is resolution, how much the blend-sensitive cuts)
    Y_keep = Y
    Y = M2[np.ix_(kk, jj)].astype(float)
    best2 = None
    for t in (0.4, 0.8):
        for w_ in (0.25, 0.5):
            x0[-2], x0[-1] = math.log(t), math.log(w_)
            r = minimize(nll, x0.copy(), method="L-BFGS-B", options=dict(maxiter=5000))
            if best2 is None or r.fun < best2.fun:
                best2 = r
    RES["C_theta_noRUWEipd"] = dict(t50=math.exp(best2.x[-2]), w=math.exp(best2.x[-1]))
    P(f"  information, without the RUWE and ipd cuts: t50 {math.exp(best2.x[-2]):.3f} arcsec, width {math.exp(best2.x[-1]):.3f}")
    Y = Y_keep
    # ------------------------------------------------------------ vertical density profile of field stars (M_G 3.5-5.5)
    pa_, ea_ = A["parallax"], A["parallax_error"].astype(float)
    G_ = A["phot_g_mean_mag"].astype(float)
    with np.errstate(invalid="ignore", divide="ignore"):
        MG_ = G_ + 5 * np.log10(pa_ / 100.0)
    ds_ = 1000 / pa_
    sb = np.sin(np.radians(A["b"]))
    selz = (np.abs(A["b"]) > 15) & (pa_ / ea_ > 10) & (MG_ >= 3.5) & (MG_ < 5.5) & (ds_ >= 100) & (ds_ < 560)
    dz, sbz = ds_[selz], sb[selz]
    dE = np.arange(100, 561, 20.0); bE = np.linspace(-1, 1, 41)
    bE = bE[np.abs(np.degrees(np.arcsin(bE))) >= 0]   # keep all; mask |b| <= 15 below
    Hc, _, _ = np.histogram2d(dz, sbz, bins=[dE, bE])
    bc = 0.5 * (bE[:-1] + bE[1:]); dcz = 0.5 * (dE[:-1] + dE[1:])
    # solid angle per sin b bin is 2 pi d(sin b); restrict to bins wholly at |b| > 15 deg
    okb = (np.minimum(np.abs(bE[:-1]), np.abs(bE[1:])) >= math.sin(math.radians(15)))
    Hc = Hc[:, okb]; bcs = bc[okb]
    vol = (dcz[:, None] ** 2) * 20.0 * 2 * math.pi * (bE[1] - bE[0])

    def nllz(q):
        h, z0, lN = math.exp(q[0]), q[1], q[2]
        z = dcz[:, None] * bcs[None, :] + z0
        mu = math.exp(lN) * vol * np.exp(-np.abs(z) / h)
        return float(np.sum(mu - Hc * np.log(np.maximum(mu, 1e-300))))
    rz = minimize(nllz, [math.log(300), 15.0, math.log(max(Hc.sum() / vol.sum(), 1e-9))], method="Nelder-Mead",
                  options=dict(maxiter=4000, xatol=1e-6, fatol=1e-8))
    hz, z0 = math.exp(rz.x[0]), rz.x[1]
    # two-component (thin + thick, thick fraction 0.12 local, h_thick 900 pc) information fit
    def nllz2(q):
        h, z0_, lN = math.exp(q[0]), q[1], q[2]
        z = np.abs(dcz[:, None] * bcs[None, :] + z0_)
        mu = math.exp(lN) * vol * (0.88 * np.exp(-z / h) + 0.12 * np.exp(-z / 900.0))
        return float(np.sum(mu - Hc * np.log(np.maximum(mu, 1e-300))))
    rz2 = minimize(nllz2, [math.log(300), 15.0, rz.x[2]], method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-6, fatol=1e-8))
    RES["density_profile"] = dict(sample="field stars |b|>15, plx S/N>10, 3.5 <= M_G < 5.5, 100-560 pc", n=int(Hc.sum()),
                                  single_exp=dict(h_pc=hz, z0_pc=z0), thin_plus_thick=dict(h_thin_pc=math.exp(rz2.x[0]), z0_pc=rz2.x[1],
                                                                                          thick_frac=0.12, h_thick_pc=900.0))
    P("")
    P(f"  vertical profile (field stars M_G 3.5-5.5, |b|>15, 100-560 pc, n {int(Hc.sum()):,d}): single exponential h {hz:.0f} pc, "
      f"z0 {z0:+.1f} pc; thin + thick (12 %, 900 pc): h_thin {math.exp(rz2.x[0]):.0f} pc")
    # ------------------------------------------------------------ DR4 error medians against G (|b| > 15)
    gE = np.arange(5.0, 18.01, 0.1)
    selg = (np.abs(A["b"]) > 15)
    jg = np.searchsorted(gE, G_[selg], "right") - 1
    med = {}
    for k in ("parallax_error", "pmra_error", "pmdec_error"):
        x = A[k][selg].astype(float)
        mm = np.full(len(gE) - 1, np.nan)
        o = np.argsort(jg, kind="stable"); js = jg[o]; xs = x[o]
        st = np.searchsorted(js, np.arange(len(gE) - 1), "left"); en = np.searchsorted(js, np.arange(len(gE) - 1), "right")
        for i in range(len(gE) - 1):
            if en[i] - st[i] >= 30:
                mm[i] = float(np.median(xs[st[i]:en[i]]))
        med[k] = mm.tolist()
    RES["error_medians"] = dict(G_edges=gE.tolist(), **med)
    P("  DR4 median errors vs G (|b|>15): " + ", ".join(
        f"G {gE[i]:.1f}: plx {med['parallax_error'][i]:.4f} mas, pmra {med['pmra_error'][i]:.4f} mas/yr"
        for i in range(len(gE) - 1) if abs(gE[i] - round(gE[i])) < 1e-6 and 8 <= gE[i] <= 17))
    # ------------------------------------------------------------ R_chance < 0.01 against distance (needed 2-30 kAU set, 250-500 pc)
    F = Guard(os.path.join(SH, "stage_F/stage_F.npz"))
    fa, fb, fR = F["a"], F["b"], F["R"]
    need = np.isfinite(fR)
    dF = 0.5 * (1000 / A["parallax"][fa[need]] + 1000 / A["parallax"][fb[need]])
    Rn = fR[need]
    rows = []
    for lo in range(250, 500, 50):
        m = (dF >= lo) & (dF < lo + 50)
        rows.append(dict(lo=lo, hi=lo + 50, n=int(m.sum()), frac_R_lt_0p01=float(np.mean(Rn[m] < 0.01)) if m.any() else None))
    xm = np.array([0.5 * (r["lo"] + r["hi"]) for r in rows]); ym = np.array([r["frac_R_lt_0p01"] for r in rows])
    wt = np.array([r["n"] for r in rows], float)
    cf = np.polyfit(xm, ym, 1, w=np.sqrt(wt))
    RES["R_chance_vs_d"] = dict(rows=rows, linear=dict(slope_per_pc=float(cf[0]), intercept=float(cf[1])),
                                extrapolated=dict({f"{d}": float(np.polyval(cf, d)) for d in (375, 530, 600, 750, 850)}))
    P("")
    P("  R_chance < 0.01 fraction in the needed 2-30 kAU set: " + ", ".join(f"{r['lo']}-{r['hi']} pc {r['frac_R_lt_0p01']:.4f} (n {r['n']})" for r in rows))
    P(f"   linear: slope {cf[0]:.2e} per pc; extrapolated at 600 / 750 / 850 pc: {np.polyval(cf, 600):.4f} / {np.polyval(cf, 750):.4f} / "
      f"{np.polyval(cf, 850):.4f} (PROVISIONAL)")
    RES["wall_s"] = time.time() - t0
    P(f"  wall {time.time() - t0:.0f} s. Velocity columns refused by the guard: {sorted(FORBIDDEN)}. " + HDR)
    json.dump(RES, open(os.path.join(HERE, "ts1_counts.json"), "w"), indent=1)
    open(os.path.join(HERE, "ts1_counts.out"), "w").write("\n".join(LINES) + "\n")


if __name__ == "__main__":
    main()
