#!/usr/bin/env python3
"""DR4RW1 calibration on the FIT half (FROZEN_CRITERIA.md sections 2, 3, 4, 8). Writes rw1_tables.npz, rw1_fit.json.

Information only; the registered Gaia DR4 wide-binary label stays UNDECIDED on both footings; kappa = 1/2 and 5.41 FITTED;
adopts nothing. Velocity-free.
  python3 -I -B rw1_fit.py
"""
import sys
sys.dont_write_bytecode = True
import json, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rw1_io as IO  # noqa: E402
import rw1_lib as LB  # noqa: E402
import rw1_model as RM  # noqa: E402

SEED = 20261205711
TAB = os.path.join(IO.HERE, "rw1_tables.npz")


def P(s=""):
    print(s, flush=True)


def jl(x):
    return [None if not np.isfinite(v) else round(float(v), 5) for v in np.ravel(x)]


def main():
    t0 = time.time()
    IO.install_sigterm()
    rng = np.random.default_rng(SEED)
    Z = LB.load_samples()
    G, col, beta, ru, ipd = (Z[k] for k in ("phot_g_mean_mag", "bp_rp", "beta", "ruwe", "ipd_frac_multi_peak"))
    G = G.astype(float); col = col.astype(float); ru = ru.astype(float); ipd = ipd.astype(int)
    out = {"hdr": IO.HDR}
    P(IO.HDR)
    # ---------------- core (FIELD-ISO fit half)
    fi = LB.field_iso_mask(Z) & (Z["half"] == 0)
    T = LB.fit_core(G[fi], col[fi], beta[fi], ru[fi], ipd[fi], rng)
    out["n_field_iso_fit"] = int(fi.sum())
    IO.atomic_savez(TAB, **T)
    RM.tables(TAB)
    P(f"[core] FIELD-ISO fit half {int(fi.sum())} stars; {time.time() - t0:.0f} s; rss {IO.rss_gb():.2f} GB")
    # proxy comparison per G bin
    z = np.load(os.path.join(IO.HCS, "cs1_field_250pc_tables.npz"))
    q = np.asarray(z["ruwe_single_q"], float); gb = np.asarray(z["ruwe_single_gbin"])
    sig = np.maximum((q[:, 1] - q[:, 0]) / 0.9707, 1e-3); mu = q[:, 1] + 0.6745 * sig
    rows = []
    for k in range(RM.NG):
        lo = RM.G_EDGES[k]; hi = RM.G_EDGES[k + 1] if k + 1 < len(RM.G_EDGES) else 17.0
        gc = 0.5 * (max(lo, 4.0) + hi)
        j = int(np.clip(np.floor((gc - 2.0) / 0.5), 0, 29)); j = int(np.argmin(np.abs(gb - j)))
        rows.append(dict(G=[None if not np.isfinite(lo) else float(lo), float(hi)], n=int(T["L1_nfin"][k]),
                         c=round(float(T["L1_c"][k]), 4), c_err=round(float(T["L1_c_err"][k]), 4), w=round(float(T["L1_w"][k]), 4),
                         w_err=round(float(T["L1_w_err"][k]), 4), fcore=round(float(T["L1_fcore"][k]), 4),
                         proxy_mu=round(float(mu[j]), 4), proxy_sig=round(float(sig[j]), 4),
                         T115=round(float(T["L1_T115"][k]), 4), T125=round(float(T["L1_T125"][k]), 4), T140=round(float(T["L1_T140"][k]), 4),
                         miss=round(float(T["L1_miss"][k]), 4), i0=round(float(T["L1_i0"][k]), 4), i2=round(float(T["L1_i2"][k]), 4)))
    out["core_by_G"] = rows
    P("[core] G bin | n | centre c +- | width w +- | f_core | proxy mu / sig | tail T1.15 / T1.25 / T1.4 | missing | ipd>0 / ipd>2")
    for r in rows:
        P(f"  {r['G']} {r['n']:8d}  c {r['c']:.4f}+-{r['c_err']:.4f}  w {r['w']:.4f}+-{r['w_err']:.4f}  f {r['fcore']:.3f}  "
          f"proxy {r['proxy_mu']:.4f}/{r['proxy_sig']:.4f}  T {r['T115']:.4f}/{r['T125']:.4f}/{r['T140']:.4f}  miss {r['miss']:.4f}  "
          f"ipd {r['i0']:.4f}/{r['i2']:.4f}")
    # colour and |beta| spread of the core
    out["core_L2_c"] = jl(T["L2_c"]); out["core_L2_w"] = jl(T["L2_w"]); out["core_L3_n"] = jl(T["L3_nfin"])
    # diagnostics: distance and |beta| by G band
    diag = []
    d = 1000.0 / Z["parallax"]
    for glo, ghi in ((6, 10), (10, 13), (13, 15), (15, 17)):
        mg = fi & (G >= glo) & (G < ghi) & np.isfinite(ru)
        rr = dict(G=[glo, ghi])
        for nm, lohi in (("d", ((0, 150), (150, 250), (250, 350), (350, 500))), ("absbeta", ((0, 30), (30, 50), (50, 90)))):
            v = d if nm == "d" else np.abs(beta)
            rr[nm] = []
            for lo, hi in lohi:
                m = mg & (v >= lo) & (v < hi)
                c_, w_, f_ = LB.core_stats(ru[m]) if m.sum() > 50 else (np.nan,) * 3
                rr[nm].append(dict(range=[lo, hi], n=int(m.sum()), c=round(float(c_), 4), w=round(float(w_), 4)))
        diag.append(rr)
    out["core_diagnostics"] = diag
    for rr in diag:
        P(f"[core diag] G {rr['G']}: by d " + "; ".join(f"{x['range']}: n {x['n']} c {x['c']} w {x['w']}" for x in rr["d"]) +
          " | by |beta| " + "; ".join(f"{x['range']}: n {x['n']} c {x['c']} w {x['w']}" for x in rr["absbeta"]))
    # ---------------- blend (CHANCE fit half)
    ch = LB.chance_set_mask(Z)
    th = Z["d1"].astype(float); dG = Z["nbr_G"].astype(float) - G
    cf = ch & (Z["half"] == 0)
    raw, model = LB.fit_blend(th[cf], dG[cf], G[cf], col[cf], beta[cf], ru[cf], ipd[cf])
    # purity per angle bin (counts, each half)
    pur = {}
    for h in (0, 1):
        m = ch & (Z["half"] == h)
        cnt = np.array([((th >= a) & (th < b) & m).sum() for a, b in zip(RM.TH_EDGES[:-1], RM.TH_EDGES[1:])], float)
        area = np.pi * (RM.TH_EDGES[1:] ** 2 - RM.TH_EDGES[:-1] ** 2)
        rho = (cnt[8] + cnt[9]) / (area[8] + area[9])
        pur[h] = (rho * area / np.maximum(cnt, 1)).tolist()
    out["chance_purity_fit"] = [round(x, 3) for x in pur[0]]; out["chance_purity_val"] = [round(x, 3) for x in pur[1]]
    P(f"[blend] CHANCE fit half {int(cf.sum())} stars; purity by angle bin (fit) " + ", ".join(f"{x:.2f}" for x in pur[0]))
    jE = {t: int(np.argmin(np.abs(RM.TGRID - t))) for t in (1.15, 1.4)}
    P("[blend] pooled over dG and G, by angle bin: n | missing excess M | ipd>0 excess I0 | ipd>2 excess I2 | E(RUWE>=1.15) | E(RUWE>=1.4)")
    btab = []
    for a in range(RM.NTH):
        r = dict(theta=[float(RM.TH_EDGES[a]), float(RM.TH_EDGES[a + 1])], n=int(raw["pool_dG_G_n"][a, 0, 0]),
                 M=float(raw["pool_dG_G_M"][a, 0, 0]), M_err=float(raw["pool_dG_G_M_err"][a, 0, 0]),
                 I0=float(raw["pool_dG_G_I0"][a, 0, 0]), I0_err=float(raw["pool_dG_G_I0_err"][a, 0, 0]),
                 I2=float(raw["pool_dG_G_I2"][a, 0, 0]), I2_err=float(raw["pool_dG_G_I2_err"][a, 0, 0]),
                 E115=float(raw["pool_dG_G_E"][a, 0, 0, jE[1.15]]), E115_err=float(raw["pool_dG_G_E_err"][a, 0, 0, jE[1.15]]),
                 E140=float(raw["pool_dG_G_E"][a, 0, 0, jE[1.4]]), E140_err=float(raw["pool_dG_G_E_err"][a, 0, 0, jE[1.4]]),
                 purity=pur[0][a])
        btab.append(r)
        P(f"  {r['theta']} n {r['n']:6d}  M {r['M']:+.4f}+-{r['M_err']:.4f}  I0 {r['I0']:+.4f}+-{r['I0_err']:.4f}  "
          f"I2 {r['I2']:+.4f}+-{r['I2_err']:.4f}  E1.15 {r['E115']:+.4f}+-{r['E115_err']:.4f}  E1.4 {r['E140']:+.4f}+-{r['E140_err']:.4f}  purity {r['purity']:.2f}")
    out["blend_chance_by_theta"] = btab
    # blend onset (section 8): first angle bin, reading outward, where all three excesses are within 2 sigma of zero
    onset = None
    for r in btab:
        if abs(r["M"]) <= 2 * r["M_err"] and abs(r["I0"]) <= 2 * r["I0_err"] and abs(r["E140"]) <= 2 * r["E140_err"]:
            onset = r["theta"]; break
    out["blend_off_from_bin"] = onset
    P(f"[blend] first angle bin (outward) with missing, ipd>0 and RUWE>=1.4 excess all within 2 sigma of zero: {onset}")
    # dG dependence by angle (pooled G), information
    P("[blend] missing excess by dG bin (pooled G), angle < 4 arcsec bins:")
    for a in range(6):
        P(f"  {RM.TH_EDGES[a]}-{RM.TH_EDGES[a + 1]}: " + "  ".join(
            f"dG{b}: {raw['cell_M'][a, b, 1]:+.3f} (n {int(raw['cell_n'][a, b, 1])})" for b in range(RM.NDG)) + "  (G >= 13 cells)")
    # ---------------- second estimate: CAND fit-half components (information only)
    S2 = np.load(os.path.join(IO.WORK, "samples.npz"))
    rw = S2["row_of_star"]
    k1, k2, cth, cph = rw[S2["C_k1"]], rw[S2["C_k2"]], S2["C_th"], S2["C_ph"]
    m = cph == 0
    rows_s = np.concatenate([k1[m], k2[m]]); rows_p = np.concatenate([k2[m], k1[m]]); thc = np.concatenate([cth[m], cth[m]])
    raw2, _ = LB.fit_blend(thc, G[rows_p] - G[rows_s], G[rows_s], col[rows_s], beta[rows_s], ru[rows_s], ipd[rows_s])
    b2 = []
    for a in range(RM.NTH):
        b2.append(dict(theta=[float(RM.TH_EDGES[a]), float(RM.TH_EDGES[a + 1])], n=int(raw2["pool_dG_G_n"][a, 0, 0]),
                       M=float(raw2["pool_dG_G_M"][a, 0, 0]), I0=float(raw2["pool_dG_G_I0"][a, 0, 0]), I2=float(raw2["pool_dG_G_I2"][a, 0, 0]),
                       E115=float(raw2["pool_dG_G_E"][a, 0, 0, jE[1.15]]), E140=float(raw2["pool_dG_G_E"][a, 0, 0, jE[1.4]])))
    out["blend_cand_components_by_theta"] = b2
    P("[blend, CAND components fit half, information: physical pairs carry companions] angle | n | M | I0 | I2 | E1.15 | E1.4")
    for r in b2:
        P(f"  {r['theta']} n {r['n']:6d}  M {r['M']:+.4f}  I0 {r['I0']:+.4f}  I2 {r['I2']:+.4f}  E1.15 {r['E115']:+.4f}  E1.4 {r['E140']:+.4f}")
    # ---------------- NSS lists (CAND components inside 250 pc; all of them; descriptive)
    N = IO.nss_ids()
    astro = np.unique(np.concatenate([N[k] for k in IO.ASTRO_TABLES if k in N]))
    anyl = np.unique(np.concatenate(list(N.values())))
    cd = S2["C_d"]
    mm = cd < 250
    rows_c = np.unique(np.concatenate([k1[mm], k2[mm]]))
    sid = Z["sid"][rows_c]
    dd = 1000.0 / Z["parallax"][rows_c]
    cellk = RM.gbin(G[rows_c]) * 1000 + RM.cbin(col[rows_c]) * 100 + np.clip((dd // 50).astype(int), 0, 9)
    nss = {}
    for nm, lst in (("astrometric", astro), ("any", anyl)):
        L = np.isin(sid, lst)
        w = np.zeros(len(sid))
        for kk in np.unique(cellk[L]):
            mc = cellk == kk
            nl, nu = (mc & L).sum(), (mc & ~L).sum()
            if nu > 0:
                w[mc & ~L] = nl / nu
        rl, ru_ = ru[rows_c][L], ru[rows_c][~L]
        wu = w[~L]
        fl, fu = np.isfinite(rl), np.isfinite(ru_)

        def wq(x, ww, qq):
            o = np.argsort(x); cw = np.cumsum(ww[o]); cw /= cw[-1]
            return [round(float(x[o][np.searchsorted(cw, v)]), 4) for v in qq]
        qs = (0.05, 0.25, 0.5, 0.75, 0.95)
        nss[nm] = dict(n_listed=int(L.sum()), n_unlisted=int((~L).sum()),
                       listed_q=[round(float(v), 4) for v in np.quantile(rl[fl], qs)], unlisted_matched_q=wq(ru_[fu], wu[fu], qs),
                       listed_missing=round(float(np.mean(~fl)), 4), unlisted_matched_missing=round(float(np.sum(wu * ~fu) / np.sum(wu)), 4),
                       listed_ge115=round(float(np.mean(rl[fl] >= 1.15)), 4), unlisted_matched_ge115=round(float(np.sum(wu[fu] * (ru_[fu] >= 1.15)) / np.sum(wu[fu])), 4),
                       listed_ge14=round(float(np.mean(rl[fl] >= 1.4)), 4), unlisted_matched_ge14=round(float(np.sum(wu[fu] * (ru_[fu] >= 1.4)) / np.sum(wu[fu])), 4))
        rr = ru[rows_c]
        nss[nm]["listed_share_by_ruwe"] = {"ruwe_ge_1.4": round(float(L[rr >= 1.4].mean()), 4),
                                           "1.15_to_1.4": round(float(L[(rr >= 1.15) & (rr < 1.4)].mean()), 4),
                                           "lt_1.15": round(float(L[rr < 1.15].mean()), 4), "missing": round(float(L[~np.isfinite(rr)].mean()), 4),
                                           "n_ge_1.4": int((rr >= 1.4).sum())}
        P(f"[NSS {nm}] {json.dumps(nss[nm])}")
    out["nss"] = nss
    # ---------------- save
    T.update({f"Braw_{k}": v for k, v in raw.items()})
    T.update(model)
    T["purity_fit"] = np.array(pur[0]); T["purity_val"] = np.array(pur[1])
    T["TGRID"] = RM.TGRID; T["G_EDGES"] = RM.G_EDGES; T["TH_EDGES"] = RM.TH_EDGES
    IO.atomic_savez(TAB, **T)
    out["rss_gb"] = IO.rss_gb(); out["wall_s"] = time.time() - t0
    json.dump(out, open(os.path.join(IO.HERE, "rw1_fit.json"), "w"), indent=1)
    P(f"[done] {time.time() - t0:.0f} s; rss {IO.rss_gb():.2f} GB; tables {os.path.getsize(TAB) / 1e6:.2f} MB")


if __name__ == "__main__":
    main()
