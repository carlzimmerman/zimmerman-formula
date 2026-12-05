#!/usr/bin/env python3
"""DR4RW1 validation (FROZEN_CRITERIA.md section 6; VALIDATION half, run ONCE) and the TW1 validation leg.

Information only; the registered Gaia DR4 wide-binary label stays UNDECIDED on both footings; kappa = 1/2 and 5.41 FITTED;
adopts nothing. Velocity-free.
  python3 -I -B rw1_validate.py      (refuses to run a second time: rw1_validate.json exists)
"""
import sys
sys.dont_write_bytecode = True
import json, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rw1_io as IO  # noqa: E402
import rw1_lib as LB  # noqa: E402
import rw1_model as RM  # noqa: E402
import rw1_comp as CP  # noqa: E402

SEED = 20261205755
NREP = 4
OUTJ = os.path.join(IO.HERE, "rw1_validate.json")
THA = [0.0, 2.5, 4.0, 10.0, np.inf]
GA = [-np.inf, 12.5, 14.5, np.inf]
THB = [0.0, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0, 10.0, 30.0, np.inf]
J = {t: int(np.argmin(np.abs(RM.TGRID - t))) for t in (1.0127, 1.0386, 1.15, 1.25, 1.4)}
LINES = []


def P(s=""):
    print(s, flush=True); LINES.append(s)


def tol_ok(o, so, p, sp):
    return abs(o - p) <= max(0.01, 3 * np.hypot(so, sp))


def binom(s, n):
    return np.sqrt((s * (1 - s) + 1 / n) / n)


def pred_err(G, col, beta, th, dG, j):
    """per-star table error of P(RUWE >= TGRID[j]) (isolated cell binomial + blend cell error), star-averaged."""
    T = RM.tables()
    g, c, b = RM.gbin(G), RM.cbin(col), RM.bbin(beta)
    Pi = T["L3_P"][g, c, b, j]; n = np.maximum(T["L3_nfin"][g, c, b], 1)
    n = np.where(np.isfinite(n), n, 300)
    e_iso = np.sqrt(Pi * (1 - Pi) / n)
    t, d, gg, far = RM._bcells(th, dG, G)
    ee = T["Braw_cell_E_err"][t, d, gg, j]
    ee = np.where(np.isfinite(ee) & (T["Braw_cell_n"][t, d, gg] >= LB.NMIN_BLEND), ee, T["Braw_pool_dG_G_E_err"][t, 0, 0, j])
    ee = np.where(far, 0.0, np.nan_to_num(ee))
    return float(np.mean(np.hypot(e_iso, ee)))


def comp_draws(pop, Mv, G, col, beta, d, s_au, th, dG, rng, scale):
    """MC / MHI / MLO: Gaussian core + the record's companion excess (H4 convention) + this lane's blend draw."""
    R, IPDc = [], []
    for _ in range(NREP):
        ce = CP.companion_excess(Mv, G, d, s_au, rng, pop, scale)
        r0 = np.sqrt(RM.ruwe0(ce["Gb"], rng.standard_normal(len(G)), col, beta) ** 2 + ce["exc"])
        R.append(np.fmax(r0, RM.blend_draw(th, dG, G, rng))); IPDc.append(ce["ipd"])
    return np.concatenate(R), np.concatenate(IPDc)


def main():
    if os.path.exists(OUTJ):
        print("rw1_validate.json exists: the validation half is evaluated once only. Not run again.")
        return 1
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    scale = CP.Scale()
    T = RM.tables()
    out = {"hdr": IO.HDR}
    P(IO.HDR)
    Z = LB.load_samples(extra=("row_of_star", "U_k1", "U_k2", "U_th", "U_s", "U_d", "U_M1", "U_M2", "U_ph",
                               "V_k1", "V_k2", "V_th", "V_s", "V_d", "V_M1", "V_M2", "V_ph", "C_k1", "C_k2", "C_th", "C_s", "C_d", "C_ph"))
    G = Z["phot_g_mean_mag"].astype(float); col = Z["bp_rp"].astype(float); beta = Z["beta"].astype(float)
    ru = Z["ruwe"].astype(float); ipd = Z["ipd_frac_multi_peak"].astype(int)
    # ================= V0 field core (validation half) + TW1 validation leg
    fv = LB.field_iso_mask(Z) & (Z["half"] == 1)
    TU = dict(np.load(os.path.join(IO.WORK, "tw1_upper_tables.npz")))
    v0 = {"real": [], "upper": []}
    gi = RM.gbin(G[fv])
    for lab, tab in (("real", T), ("upper", TU)):
        okall = True
        for k in range(RM.NG):
            m = gi == k
            x = ru[fv][m]; x = x[np.isfinite(x)]
            if len(x) < 2000:
                continue
            c, w, f = tab["L1_c"][k], tab["L1_w"][k], tab["L1_fcore"][k]
            row = dict(G=k, n=len(x))
            for t in (1.0127, 1.0386):
                o = float((x < t).mean()); p = float(f * LB.phi((t - c) / w))
                ce, we = T["L1_c_err"][k], T["L1_w_err"][k]
                z = (t - c) / w
                sp = float(f * np.exp(-z * z / 2) / np.sqrt(2 * np.pi) * np.hypot(ce, z * we) / w) if lab == "real" else 0.0
                ok = tol_ok(o, binom(o, len(x)), p, sp)
                okall &= ok
                row[f"lt{t}"] = dict(obs=round(o, 4), pred=round(p, 4), ok=bool(ok))
            v0[lab].append(row)
        v0[lab + "_shares_ok"] = bool(okall)
    # centre / width re-estimated on the validation half, per L3 cell with n >= 1000
    g3, c3, b3 = RM.gbin(G[fv]), RM.cbin(col[fv]), RM.bbin(beta[fv])
    key = g3 * 100 + c3 * 10 + b3
    good = []
    for kk in np.unique(key):
        x = ru[fv][key == kk]; x = x[np.isfinite(x)]
        if len(x) < 1000:
            continue
        g_, c_, b_ = kk // 100, (kk // 10) % 10, kk % 10
        cc, ww, _ = LB.core_stats(x)
        good.append(abs(cc - T["L3_c"][g_, c_, b_]) <= 0.005 and abs(ww / T["L3_w"][g_, c_, b_] - 1) <= 0.15)
    v0["cells_reestimated"] = len(good); v0["share_cells_within"] = float(np.mean(good))
    v0["word"] = "PASS" if (v0["real_shares_ok"] and v0["share_cells_within"] >= 0.9) else "FAIL"
    v0["TW1_validation_leg"] = "upper core FAILS V0 shares" if not v0["upper_shares_ok"] else "upper core passes V0 shares"
    out["V0"] = v0
    P(f"[V0] field core, validation half: shares within tolerance {v0['real_shares_ok']}; centre/width re-estimated within "
      f"0.005 / 15 % in {v0['share_cells_within']:.3f} of {len(good)} cells -> {v0['word']}")
    for r in v0["real"]:
        P(f"   G bin {r['G']:2d} n {r['n']:7d}  P(R<1.0127) obs {r['lt1.0127']['obs']:.4f} pred {r['lt1.0127']['pred']:.4f}  "
          f"P(R<1.0386) obs {r['lt1.0386']['obs']:.4f} pred {r['lt1.0386']['pred']:.4f}")
    P(f"[TW1 validation leg] {v0['TW1_validation_leg']}")
    # ================= V1 chance sanity
    ch = LB.chance_set_mask(Z) & (Z["half"] == 1)
    th = Z["d1"].astype(float); dGn = Z["nbr_G"].astype(float) - G
    rv, _ = LB.fit_blend(th[ch], dGn[ch], G[ch], col[ch], beta[ch], ru[ch], ipd[ch])
    okb, rows = [], []
    for a in range(RM.NTH):
        for nm in ("M", "I0", "I2"):
            o, so = rv[f"pool_dG_G_{nm}"][a, 0, 0], rv[f"pool_dG_G_{nm}_err"][a, 0, 0]
            f, sf = T[f"Braw_pool_dG_G_{nm}"][a, 0, 0], T[f"Braw_pool_dG_G_{nm}_err"][a, 0, 0]
            okb.append(abs(o - f) <= 3 * np.hypot(so, sf))
        rows.append(dict(theta=a, M_val=round(float(rv["pool_dG_G_M"][a, 0, 0]), 4), M_fit=round(float(T["Braw_pool_dG_G_M"][a, 0, 0]), 4),
                         I0_val=round(float(rv["pool_dG_G_I0"][a, 0, 0]), 4), I0_fit=round(float(T["Braw_pool_dG_G_I0"][a, 0, 0]), 4)))
    out["V1"] = dict(share_within=float(np.mean(okb)), rows=rows, word="PASS" if np.mean(okb) >= 0.8 else "FAIL")
    P(f"[V1] chance validation half vs fit half (pooled excesses M, I0, I2 by angle): within 3 sigma {np.mean(okb):.2f} -> {out['V1']['word']}")
    # ================= star lists for pairs
    rw = Z["row_of_star"]

    def stars_of(t):
        k1, k2 = rw[Z[f"{t}_k1"]], rw[Z[f"{t}_k2"]]
        thp, s, d, ph = Z[f"{t}_th"], Z[f"{t}_s"], Z[f"{t}_d"], Z[f"{t}_ph"]
        if t == "C":
            MG1 = G[k1] - 5 * np.log10(d / 10); MG2 = G[k2] - 5 * np.log10(d / 10)
            M1, M2 = CP.mass_of_MG(MG1), CP.mass_of_MG(MG2)
        else:
            M1, M2 = Z[f"{t}_M1"], Z[f"{t}_M2"]
        m = ph == 1
        rows_s = np.concatenate([k1[m], k2[m]]); rows_p = np.concatenate([k2[m], k1[m]])
        return dict(r=rows_s, th=np.concatenate([thp[m], thp[m]]), dG=G[rows_p] - G[rows_s], s=np.concatenate([s[m], s[m]]),
                    d=np.concatenate([d[m], d[m]]), M=np.concatenate([M1[m], M2[m]]))
    pops = {nm: CP.pop_of(nm) for nm in ("C", "HI", "LO")}
    # ================= Group A
    A = []
    tailA = {v: [] for v in ("M0", "M1", "MC", "MHI", "MLO")}
    coreA = {}
    for t in ("U", "V"):
        S = stars_of(t)
        for grp, lo, hi in (("close", 0.3, 2.0), ("wide", 2.0, 30.0)):
            m = (S["s"] >= lo) & (S["s"] < hi)
            r = S["r"][m]; thv, dgv = S["th"][m], S["dG"][m]
            Gv, cv, bv, x, ip = G[r], col[r], beta[r], ru[r], ipd[r]
            P1 = RM.p_star(Gv, cv, bv, thv, dgv, tail=True); P0 = RM.p_star(Gv, cv, bv, thv, dgv, tail=False)
            p0, p2 = RM.p_ipd(Gv, cv, bv, thv, dgv)
            cd = {}
            for nm, pop in pops.items():
                Rr, IPc = comp_draws(pop, S["M"][m], Gv, cv, bv, S["d"][m], S["s"][m] * 1000.0, thv, dgv, rng, scale)
                cd["M" + nm] = (Rr, IPc)
            # core check at angle >= 4
            mc = thv >= 4
            xs = RM.sample_star(np.repeat(Gv[mc], NREP), np.repeat(cv[mc], NREP), np.repeat(bv[mc], NREP), np.repeat(thv[mc], NREP),
                                np.repeat(dgv[mc], NREP), rng, tail=True)[0]
            xs = xs[np.isfinite(xs) & (xs < 1.4)]
            co, wo, _ = LB.core_stats(x[mc]); cm, wm, _ = LB.core_stats(xs)
            coreA[f"{t}_{grp}"] = dict(n=int(mc.sum()), c_obs=round(co, 4), w_obs=round(wo, 4), c_model=round(cm, 4), w_model=round(wm, 4),
                                       ok=bool(abs(co - cm) <= 0.005 and abs(wo / wm - 1) <= 0.15))
            for a in range(len(THA) - 1):
                for b in range(len(GA) - 1):
                    mb = (thv >= THA[a]) & (thv < THA[a + 1]) & (Gv >= GA[b]) & (Gv < GA[b + 1])
                    n = int(mb.sum())
                    if n < 100:
                        continue
                    row = dict(sample=t, group=grp, theta=[THA[a], THA[a + 1]], G=[GA[b], GA[b + 1]], n=n)
                    for stat, tt in (("lo", 1.0127), ("ge115", 1.15), ("ge125", 1.25)):
                        o = float((x[mb] < tt).mean()) if stat == "lo" else float((x[mb] >= tt).mean())
                        so = binom(o, n)
                        preds = {}
                        for vn, PP in (("M0", P0), ("M1", P1)):
                            P14 = PP[mb, J[1.4]]
                            if stat == "lo":
                                pv = (1 - PP[mb, J[1.0127]]) / (1 - P14)
                            else:
                                pv = (PP[mb, J[tt]] - P14) / (1 - P14)
                            preds[vn] = (float(np.mean(pv)), pred_err(Gv[mb], cv[mb], bv[mb], thv[mb], dgv[mb], J[tt]))
                        mbr = np.tile(mb, NREP)
                        for vn, (Rr, IPc) in cd.items():
                            keep = mbr & (Rr < 1.4) & ~IPc
                            rr_ = Rr[keep]
                            pv = float((rr_ < tt).mean()) if stat == "lo" else float((rr_ >= tt).mean())
                            preds[vn] = (pv, float(np.hypot(binom(pv, max(len(rr_), 1)), preds["M1"][1])))
                        row[stat] = dict(obs=round(o, 4), obs_err=round(so, 4), **{vn: [round(pv, 4), round(sp, 4), bool(tol_ok(o, so, pv, sp))]
                                                                                for vn, (pv, sp) in preds.items()})
                        if stat in ("ge115", "ge125") and THA[a] >= 4:
                            for vn, (pv, sp) in preds.items():
                                tailA[vn].append((tol_ok(o, so, pv, sp), o - pv))
                    o = float((ip[mb] > 0).mean())
                    pv = float(np.mean((p0[mb] - p2[mb]) / (1 - p2[mb])))
                    row["ipd_gt0"] = dict(obs=round(o, 4), M1=round(pv, 4), ok=bool(tol_ok(o, binom(o, n), pv, 0.0)))
                    A.append(row)
    out["groupA"] = A; out["core_on_pairs"] = coreA
    P("[A] registered U / V validation halves: obs vs M1 (and M0) conditional shares; [pred, err, ok]")
    for r in A:
        P(f"  {r['sample']} {r['group']:5s} th {r['theta']} G {r['G']} n {r['n']:5d} | R<1.0127 {r['lo']['obs']:.3f} M1 {r['lo']['M1'][0]:.3f} "
          f"| R>=1.15 {r['ge115']['obs']:.3f} M1 {r['ge115']['M1'][0]:.3f} M0 {r['ge115']['M0'][0]:.3f} MC {r['ge115']['MC'][0]:.3f} "
          f"MHI {r['ge115']['MHI'][0]:.3f} MLO {r['ge115']['MLO'][0]:.3f} | R>=1.25 {r['ge125']['obs']:.3f} M1 {r['ge125']['M1'][0]:.3f} "
          f"M0 {r['ge125']['M0'][0]:.3f} MC {r['ge125']['MC'][0]:.3f} | ipd>0 {r['ipd_gt0']['obs']:.3f} M1 {r['ipd_gt0']['M1']:.3f}")
    P("[A core] HSM centre / width of components at angle >= 4 arcsec, obs vs M1 draws: " + json.dumps(coreA))
    # ================= Group B
    S = stars_of("C")
    B = []
    blend_ok, blend_fail = True, []
    tailB = {v: [] for v in tailA}
    for grp, lo, hi in (("close", 0.3, 2.0), ("wide", 2.0, 30.0)):
        m = (S["s"] >= lo) & (S["s"] < hi)
        r = S["r"][m]; thv, dgv = S["th"][m], S["dG"][m]
        Gv, cv, bv, x, ip = G[r], col[r], beta[r], ru[r], ipd[r]
        pm = RM.p_missing(Gv, cv, bv, thv, dgv)
        p0, p2 = RM.p_ipd(Gv, cv, bv, thv, dgv)
        P1 = RM.p_star(Gv, cv, bv, thv, dgv, tail=True); P0 = RM.p_star(Gv, cv, bv, thv, dgv, tail=False)
        cd = {}
        for nm, pop in pops.items():
            Rr, _ = comp_draws(pop, S["M"][m], Gv, cv, bv, S["d"][m], S["s"][m] * 1000.0, thv, dgv, rng, scale)
            cd["M" + nm] = Rr
        fin = np.isfinite(x)
        for a in range(len(THB) - 1):
            mb = (thv >= THB[a]) & (thv < THB[a + 1])
            n = int(mb.sum())
            if n < 100:
                continue
            mf = mb & fin; nf = int(mf.sum())
            row = dict(group=grp, theta=[THB[a], THB[a + 1]], n=n, n_finite=nf)
            o = float(np.isnan(x[mb]).mean()); pv = float(pm[mb].mean())
            Tm = RM.tables()
            t_, d_, g_, far = RM._bcells(thv[mb], dgv[mb], Gv[mb])
            sp = float(np.mean(np.where(far, 0.0, np.nan_to_num(Tm["Braw_pool_dG_G_M_err"][t_, 0, 0]))))
            ok = tol_ok(o, binom(o, n), pv, sp)
            row["missing"] = dict(obs=round(o, 4), M1=round(pv, 4), err=round(sp, 4), ok=bool(ok))
            if not ok:
                blend_ok = False; blend_fail.append(f"{grp} {THB[a]}-{THB[a + 1]} missing obs {o:.3f} pred {pv:.3f}")
            for nm, thr, pp, en in (("ipd_gt0", 0, p0, "I0"), ("ipd_gt2", 2, p2, "I2")):
                o = float((ip[mf] > thr).mean()); pv = float(pp[mf].mean())
                t_, d_, g_, far = RM._bcells(thv[mf], dgv[mf], Gv[mf])
                sp = float(np.mean(np.where(far, 0.0, np.nan_to_num(Tm[f"Braw_pool_dG_G_{en}_err"][t_, 0, 0]))))
                ok = tol_ok(o, binom(o, nf), pv, sp)
                row[nm] = dict(obs=round(o, 4), M1=round(pv, 4), err=round(sp, 4), ok=bool(ok))
                if not ok:
                    blend_ok = False; blend_fail.append(f"{grp} {THB[a]}-{THB[a + 1]} {nm} obs {o:.3f} pred {pv:.3f}")
            o = float((x[mf] >= 1.4).mean()); so = binom(o, nf)
            preds = {"M1": (float(P1[mf, J[1.4]].mean()), pred_err(Gv[mf], cv[mf], bv[mf], thv[mf], dgv[mf], J[1.4])),
                     "M0": (float(P0[mf, J[1.4]].mean()), pred_err(Gv[mf], cv[mf], bv[mf], thv[mf], dgv[mf], J[1.4]))}
            for vn, Rr in cd.items():
                rr_ = Rr[np.tile(mf, NREP)]
                pv = float((rr_ >= 1.4).mean())
                preds[vn] = (pv, float(np.hypot(binom(pv, len(rr_)), preds["M1"][1])))
            row["ge14"] = dict(obs=round(o, 4), obs_err=round(so, 4), **{vn: [round(pv, 4), round(sp, 4), bool(tol_ok(o, so, pv, sp))]
                                                                     for vn, (pv, sp) in preds.items()})
            if THB[a] >= 4:
                for vn, (pv, sp) in preds.items():
                    tailB[vn].append((tol_ok(o, so, pv, sp), o - pv))
            B.append(row)
    out["groupB"] = B
    P("[B] candidate pairs, validation half (no RUWE / ipd cut): obs vs M1")
    for r in B:
        P(f"  {r['group']:5s} th {r['theta']} n {r['n']:5d} | missing {r['missing']['obs']:.3f} M1 {r['missing']['M1']:.3f} "
          f"{'ok' if r['missing']['ok'] else 'X'} | ipd>0 {r['ipd_gt0']['obs']:.3f} M1 {r['ipd_gt0']['M1']:.3f} {'ok' if r['ipd_gt0']['ok'] else 'X'} "
          f"| ipd>2 {r['ipd_gt2']['obs']:.3f} M1 {r['ipd_gt2']['M1']:.3f} {'ok' if r['ipd_gt2']['ok'] else 'X'} | R>=1.4 {r['ge14']['obs']:.3f} "
          f"M1 {r['ge14']['M1'][0]:.3f} M0 {r['ge14']['M0'][0]:.3f} MC {r['ge14']['MC'][0]:.3f} MHI {r['ge14']['MHI'][0]:.3f} MLO {r['ge14']['MLO'][0]:.3f}")
    # ================= words
    core_ok = all(v["ok"] for v in coreA.values())
    if v0["word"] == "PASS" and core_ok and blend_ok:
        w_cb = "CORE AND BLEND REPRODUCED"
    else:
        where = []
        if v0["word"] != "PASS":
            where.append("V0 field core")
        where += [f"core on pairs {k}: c {v['c_obs']} vs {v['c_model']}, w {v['w_obs']} vs {v['w_model']}" for k, v in coreA.items() if not v["ok"]]
        where += blend_fail
        w_cb = "NOT REPRODUCED (" + "; ".join(where) + ")"
    tail = {}
    for vn in tailA:
        allv = tailA[vn] + tailB[vn]
        tail[vn] = dict(bins=len(allv), share_within=float(np.mean([a for a, _ in allv])) if allv else np.nan,
                        mean_gap_obs_minus_pred=float(np.mean([g for _, g in allv])) if allv else np.nan)
        tail[vn]["fills"] = bool(tail[vn]["share_within"] >= 0.8)
    fill = [vn for vn in ("MC", "MHI", "MLO") if tail[vn]["fills"]]
    w_tail = ("TAIL FILLED BY " + ", ".join(fill)) if fill else "TAIL FILLED BY NONE OF THE RECORD'S"
    out["words"] = dict(core_blend=w_cb, tail=w_tail, tail_detail=tail,
                        field_like_tail="fills" if tail["M1"]["fills"] else "does not fill",
                        core_plus_blend_only="fills" if tail["M0"]["fills"] else "does not fill")
    P(f"[WORD] {w_cb}")
    P(f"[WORD] {w_tail}; field-like tail (M1): {out['words']['field_like_tail']}; core + blend only (M0): {out['words']['core_plus_blend_only']}")
    for vn, v in tail.items():
        P(f"   {vn}: tail bins {v['bins']}, within tolerance {v['share_within']:.2f}, mean gap obs - pred {v['mean_gap_obs_minus_pred']:+.4f}")
    # ================= information lines (section 8)
    info = {}
    for t in ("U", "V"):
        r_all = np.concatenate([rw[Z[f"{t}_k1"]], rw[Z[f"{t}_k2"]]])
        ph = np.concatenate([Z[f"{t}_ph"], Z[f"{t}_ph"]])
        x = ru[r_all]
        info[t] = dict(ge115=round(float((x >= 1.15).mean()), 4), ge125=round(float((x >= 1.25).mean()), 4),
                       ge115_val=round(float((x[ph == 1] >= 1.15).mean()), 4), ge125_val=round(float((x[ph == 1] >= 1.25).mean()), 4))
    rc = np.concatenate([rw[Z["C_k1"]], rw[Z["C_k2"]]])
    info["CAND"] = dict(ge14=round(float((ru[rc] >= 1.4).mean()), 4), missing=round(float(np.isnan(ru[rc]).mean()), 4))
    out["info_ruwe_range_shares"] = info
    P(f"[info] star shares in RUWE ranges: {json.dumps(info)}")
    out["wall_s"] = time.time() - t0; out["rss_gb"] = IO.rss_gb()
    json.dump(out, open(OUTJ, "w"), indent=1)
    open(os.path.join(IO.HERE, "rw1_validate.out"), "w").write("\n".join(LINES) + "\n")
    P(f"[done] {time.time() - t0:.0f} s; rss {IO.rss_gb():.2f} GB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
