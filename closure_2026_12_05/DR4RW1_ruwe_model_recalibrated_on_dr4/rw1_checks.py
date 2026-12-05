#!/usr/bin/env python3
"""DR4RW1 known answers KA1-KA3 and twin TW2 (FROZEN_CRITERIA.md section 7; FIT half and synthetic samples only).
TW1's validation leg runs inside rw1_validate.py (it needs V0); its width leg runs here.

Information only; the registered Gaia DR4 wide-binary label stays UNDECIDED on both footings; kappa = 1/2 and 5.41 FITTED;
adopts nothing.
  python3 -I -B rw1_checks.py   (after rw1_fit.py)
"""
import sys
sys.dont_write_bytecode = True
import json, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rw1_io as IO  # noqa: E402
import rw1_lib as LB  # noqa: E402
import rw1_model as RM  # noqa: E402

SEED = 20261205733
GREP = lambda k: (RM.G_EDGES[k] if np.isfinite(RM.G_EDGES[k]) else 5.5) + 0.25
CREP = [0.5, 1.0, 1.5, 2.1, 3.0, np.nan]
BREP = [15.0, 40.0, 70.0]


def P(s=""):
    print(s, flush=True)


def chi2_const(v, e):
    m = np.isfinite(v) & np.isfinite(e) & (e > 0)
    v, e = v[m], e[m]
    if len(v) < 2:
        return np.nan
    w = 1 / e ** 2
    mu = np.sum(w * v) / np.sum(w)
    return float(np.sum(((v - mu) / e) ** 2) / (len(v) - 1))


def main():
    t0 = time.time()
    rng = np.random.default_rng(SEED)
    T = RM.tables()
    out = {"hdr": IO.HDR}
    P(IO.HDR)
    # ---------------- KA1 / KA2
    ka1, ka2 = [], []
    for g in range(RM.NG):
        for c in range(RM.NC):
            for b in range(RM.NB):
                n = T["L3_nfin"][g, c, b]
                if not (n >= 2000):
                    continue
                m = int(min(n, 50000))
                Gv = np.full(m, GREP(g)); cv = np.full(m, CREP[c]); bv = np.full(m, BREP[b])
                x = RM.sample_single(Gv, cv, bv, rng, tail=True, with_missing=False)
                c_, w_, f_ = LB.core_stats(x)
                c0, w0, f0 = T["L3_c"][g, c, b], T["L3_w"][g, c, b], T["L3_fcore"][g, c, b]
                ka1.append((abs(c_ - c0) <= 0.002) and (abs(w_ / w0 - 1) <= 0.05))
                # planted: Gaussian core 1.5x wider at f_core, the rest from the upper part of the quantile function
                k = rng.random(m) < f0
                Q = T["L3_q"][g, c, b]
                u = f0 + (1 - f0) * rng.random(m)
                tail = np.interp(u, RM.QLEV, Q)
                xp = np.where(k, c0 + 1.5 * w0 * rng.standard_normal(m), tail)
                ka2.append(LB.core_stats(xp)[1] / w0)
    out["KA1"] = dict(cells=len(ka1), share_pass=float(np.mean(ka1)), word="PASS" if np.mean(ka1) >= 0.95 else "FAIL")
    out["KA2"] = dict(cells=len(ka2), median_ratio=float(np.median(ka2)), word="PASS" if 1.4 <= np.median(ka2) <= 1.6 else "FAIL")
    P(f"[KA1] synthetic sample from the model, refitted: {out['KA1']}")
    P(f"[KA2] planted 1.5x wider core: {out['KA2']}")
    # ---------------- KA3 / TW2 on the CHANCE fit half
    Z = LB.load_samples()
    ch = LB.chance_set_mask(Z) & (Z["half"] == 0)
    G = Z["phot_g_mean_mag"][ch].astype(float); col = Z["bp_rp"][ch].astype(float); beta = Z["beta"][ch]
    ru = Z["ruwe"][ch].astype(float); ipd = Z["ipd_frac_multi_peak"][ch].astype(int)
    th = Z["d1"][ch].astype(float); dG = Z["nbr_G"][ch].astype(float) - G
    del Z
    j14 = int(np.argmin(np.abs(RM.TGRID - 1.4)))
    raw, _ = LB.fit_blend(th, dG, G, col, beta, ru, ipd)
    sh, _ = LB.fit_blend(rng.permutation(th), dG, G, col, beta, ru, ipd)
    r = {}
    for nm, R in (("real", raw), ("shuffled", sh)):
        r[nm] = dict(M=chi2_const(R["pool_dG_G_M"][:, 0, 0], R["pool_dG_G_M_err"][:, 0, 0]),
                     E14=chi2_const(R["pool_dG_G_E"][:, 0, 0, j14], R["pool_dG_G_E_err"][:, 0, 0, j14]))
    if r["real"]["M"] <= 2 and r["real"]["E14"] <= 2:
        w = "NO ANGLE DEPENDENCE TO REMOVE"
    else:
        w = "PASS" if (r["shuffled"]["M"] <= 2 and r["shuffled"]["E14"] <= 2) else "FAIL"
    out["KA3"] = dict(chi2dof=r, word=w)
    P(f"[KA3] angles shuffled: chi2/dof against a constant over 10 angle bins: {r} -> {w}")

    def dg_chi2(dGv):
        tot, dof = 0.0, 0
        res = {}
        for qn in ("M", "I0"):
            tot, dof = 0.0, 0
            for a in range(6):                                  # angle < 4 arcsec
                ma = (np.clip(np.searchsorted(RM.TH_EDGES, th, "right") - 1, 0, RM.NTH - 1) == a)
                db = np.searchsorted(RM.DG_EDGES, np.nan_to_num(dGv, nan=99.0), "right")
                v, e = [], []
                for b in range(RM.NDG):
                    m = ma & (db == b)
                    if m.sum() < 20:
                        continue
                    ps = RM.p_single(G[m], col[m], beta[m])
                    if qn == "M":
                        S = np.isnan(ru[m]).mean(); Pb = ps["miss"].mean(); nn = m.sum()
                    else:
                        mf = np.isfinite(ru[m]); nn = mf.sum()
                        if nn < 20:
                            continue
                        S = (ipd[m][mf] > 0).mean(); Pb = ps["i0"][mf].mean()
                    v.append((S - Pb) / (1 - Pb)); e.append(np.sqrt((S * (1 - S) + 1 / nn) / nn) / (1 - Pb))
                c2 = chi2_const(np.array(v), np.array(e))
                if np.isfinite(c2):
                    tot += c2 * (len(v) - 1); dof += len(v) - 1
            res[qn] = tot / max(dof, 1)
        return res
    # shuffle dG within angle bins
    tb = np.clip(np.searchsorted(RM.TH_EDGES, th, "right") - 1, 0, RM.NTH - 1)
    dGs = dG.copy()
    for a in range(RM.NTH):
        ii = np.flatnonzero(tb == a)
        dGs[ii] = dG[rng.permutation(ii)]
    cr, cs = dg_chi2(dG), dg_chi2(dGs)
    if cr["M"] <= 2 and cr["I0"] <= 2:
        w2 = "NO dG DEPENDENCE TO LOSE"
    else:
        lost = all(cs[k] <= 2 for k in ("M", "I0") if cr[k] > 2)
        w2 = "BITES" if lost else "DOES NOT BITE"
    out["TW2"] = dict(real=cr, shuffled=cs, word=w2)
    P(f"[TW2] dG shuffled within angle bins: chi2/dof across dG bins (angle < 4 arcsec, pooled G): real {cr}, shuffled {cs} -> {w2}")
    # ---------------- TW1 width leg (the validation leg is in rw1_validate.py)
    Zf = LB.load_samples()
    fi = LB.field_iso_mask(Zf) & (Zf["half"] == 0)
    Gf, cf, bf = Zf["phot_g_mean_mag"][fi].astype(float), Zf["bp_rp"][fi].astype(float), Zf["beta"][fi]
    rf, ipf = Zf["ruwe"][fi].astype(float), Zf["ipd_frac_multi_peak"][fi].astype(int)
    del Zf
    TU = LB.fit_core(Gf, cf, bf, rf, ipf, rng, upper=True, boot=False)
    m = T["L3_nfin"] >= 1000
    wider = float(np.mean(TU["L3_w"][m] > T["L3_w"][m]))
    out["TW1_width_leg"] = dict(cells=int(m.sum()), share_wider=wider, median_ratio=float(np.nanmedian(TU["L3_w"][m] / T["L3_w"][m])),
                                leg="BITES" if wider >= 0.9 else "DOES NOT BITE")
    IO.atomic_savez(os.path.join(IO.WORK, "tw1_upper_tables.npz"), **{k: v for k, v in TU.items() if k.startswith("L1_")})
    P(f"[TW1 width leg] upper-half core: {out['TW1_width_leg']}")
    out["wall_s"] = time.time() - t0; out["rss_gb"] = IO.rss_gb()
    json.dump(out, open(os.path.join(IO.HERE, "rw1_checks.json"), "w"), indent=1)
    P(f"[done] {time.time() - t0:.0f} s; rss {IO.rss_gb():.2f} GB")


if __name__ == "__main__":
    main()
