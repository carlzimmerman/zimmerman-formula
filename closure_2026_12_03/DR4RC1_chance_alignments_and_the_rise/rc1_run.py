#!/usr/bin/env python3
"""DR4RC1: do residual chance alignments carry the far sample's rise of the DR4 wide-binary excess?
(criteria FROZEN_CRITERIA.md, committed alone first as f51b816ef2)

Q1 chance fraction per bin (R as it stands and with the calibration factor kappa from rc1_control.py), Q2 dose-response
terciles of R inside the wide pool, Q3 forward model (chance pairs planted in the 64 Newton skies at the rate R gives, with
control velocities from the shifted catalogue), Q4 tight rungs, information at fixed Q, twins TCa / TCb / TCc, words.
POST HOC, not blind, information only, no weight for any registered label.  Statistic and machinery: DR4ZX1's (imported,
unchanged).  No network.  kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
No line here says data confirm, support or rule out a theory.
  caffeinate -i nice -n 17 python3 -I -B rc1_run.py
"""
import sys
sys.dont_write_bytecode = True
import csv, json, math, os, time, warnings
import numpy as np
warnings.filterwarnings("ignore", category=RuntimeWarning)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
INP = os.path.join(ROOT, "_external_data", "dr4zx1_inputs")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03", "DR4ZX1_rise_versus_contamination_level"))
import zx1_run as Z  # noqa: E402  (imports ASX1 -> sx1_run / cs1_mocks: socket guard and pipeline hash checks)
sys.path.pop(0)
A = Z.A
from astropy.table import Table  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

EDGES, NB, NCL, R_SKY = Z.EDGES, Z.NB, Z.NCL, Z.R_SKY
TAGS = ["U", "V"]
NTW = 10
SEED_FM, SEED_TW = 20261250000, 20261251000
M_DIFF, S_M = 0.0422 - 0.0016, math.hypot(0.0110, 0.0114)      # DR4ZX1 per-sample R0 (tot); refined from the json below
UX2_V = os.path.join(ROOT, "closure_2026_12_03/DR4UX2_far_pool_30_100_kau/work/ux2_sample_V.csv")
HDR = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. POST HOC, information only."
lines = []


def P(s=""):
    print(s, flush=True); lines.append(s)


def wide_pool(D, S):
    j = np.arange(NCL, NB)
    d, s = D[j], S[j]
    ok = np.isfinite(d) & np.isfinite(s) & (s > 0)
    w = 1 / s[ok] ** 2
    return float(np.sum(w * d[ok]) / np.sum(w)), float(1 / math.sqrt(np.sum(w)))


def tercile_labels(R, s, nsplit=None):
    """terciles of R by rank inside each wide bin (and inside each part of nsplit if given); -1 elsewhere."""
    jb = Z.bin_of(s); lab = np.full(len(s), -1)
    parts = [np.ones(len(s), bool)] if nsplit is None else [nsplit == h for h in range(int(np.nanmax(nsplit)) + 1)]
    for h, pm in enumerate(parts):
        for j in range(NCL, NB):
            ib = np.flatnonzero((jb == j) & np.isfinite(R) & pm)
            if len(ib) < 3:
                continue
            o = np.argsort(R[ib], kind="stable")
            rk = np.empty(len(ib), int); rk[o] = np.arange(len(ib))
            lab[ib] = 3 * h + np.minimum(rk * 3 // len(ib), 2)
    return lab


def main():
    t0 = time.time()
    RES = {"criteria_commit": "f51b816ef2"}
    P("DR4RC1: chance alignments and the rise. " + HDR)
    zx = json.load(open(os.path.join(ROOT, "closure_2026_12_03/DR4ZX1_rise_versus_contamination_level/zx1_results.json")))
    psm = zx["per_sample"]
    Mdiff = psm["V"]["R0"] - psm["U"]["R0"]; sM = math.hypot(psm["V"]["tot"], psm["U"]["tot"])
    assert abs(Mdiff - M_DIFF) < 0.001 and abs(sM - S_M) < 0.001
    P(f"  measured V - U difference in R0 (DR4ZX1): M = {Mdiff:+.4f} +- {sM:.4f}")
    cpops = Z.companion_c(); cdict = dict(zip(TAGS, cpops["C"]))
    ctl = json.load(open(os.path.join(HERE, "rc1_control.json")))
    carr = np.load(os.path.join(HERE, "rc1_control.npz"))
    # ---------------- samples
    smp = {"U": A.load_sample("U", A.CAT_U, A.EXT_U),
           "V": A.load_sample("V", os.path.join(INP, "asx1_sample_V_copy.csv"), A.EXT_V)}
    cats = {"U": A.CAT_U, "V": os.path.join(INP, "asx1_sample_V_copy.csv")}
    ux2 = {}
    for r in csv.DictReader(open(UX2_V)):
        ux2[(int(r["source_id1"]), int(r["source_id2"]))] = float(r["R_chance"])
    asa = Table.read(os.path.join(INP, "asx1_t2b_asa.fits"))
    sid = np.asarray(asa["source_id"], np.int64); oo = np.argsort(sid)
    col = {k: np.ma.filled(np.ma.asarray(asa[k]).astype(float), np.nan) for k in ("astrometric_excess_noise", "ipd_gof_harmonic_amplitude")}

    def look(x, k):
        j = oo[np.clip(np.searchsorted(sid[oo], x), 0, len(sid) - 1)]
        return np.where(sid[j] == x, col[k][j], np.nan)
    for t in TAGS:
        rows = list(csv.DictReader(open(cats[t])))
        sm = smp[t]
        i1 = np.array([int(r["source_id1"]) for r in rows]); i2 = np.array([int(r["source_id2"]) for r in rows])
        R = np.array([float(r["R_chance"]) for r in rows])
        sm["ruwe_max"] = np.array([float(r["ruwe_max"]) for r in rows])
        nmiss = 0
        if t == "V":
            new = np.array([int(r["R_new"]) for r in rows]) == 1
            for k in np.flatnonzero(new):
                v = ux2.get((i1[k], i2[k]))
                if v is None:
                    R[k] = np.nan
                    nmiss += int((sm["s"][k] >= 0.3) & (sm["s"][k] < 30))
                else:
                    R[k] = v
        sm["R"] = R
        for k in col:
            a1, a2 = look(i1, k), look(i2, k)
            sm[k] = np.where(np.isfinite(a1) & np.isfinite(a2), np.maximum(a1, a2), np.nan)
        Q, _ = Z.Q_score([sm["astrometric_excess_noise"], sm["ipd_gof_harmonic_amplitude"], sm["ruwe_max"]], sm["s"])
        sm["Q"] = Q
        inr = (sm["s"] >= 0.3) & (sm["s"] < 30)
        P(f"  sample {t}: {sm['n']:,d} pairs, {int(inr.sum()):,d} at 0.3-30 kAU; R finite there {int(np.isfinite(R[inr]).sum()):,d}"
          + (f"; V rows at 0.3-30 kAU without a DR4UX2 R: {nmiss}" if t == "V" else ""))
        RES.setdefault("n_missing_R", {})[t] = nmiss
    skX, vtX, _ = A.SX.SM.extended_model("thermal")
    modmed = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < A.wbp.VTCAP)]) for lo, hi in zip(EDGES[:-1], EDGES[1:])])
    del skX, vtX
    sky = {}
    for t in TAGS:
        z = np.load(os.path.join(INP, f"asx1_skies_{t}.npz"))
        sky[t] = (z["H0_s"].astype(float), z["H0_v"].astype(float))
    NEWTON = {}

    def measure(t, lab, nlab, key, vt=None, s=None, sky_excl=None, seedtag=None):
        sm = smp[t]
        s_ = sm["s"] if s is None else s; v_ = sm["vt"] if vt is None else vt
        r = Z.rb_cells(s_, v_, lab, nlab, modmed)
        e, n = Z.boot_cells(s_, v_, lab, nlab, modmed, seedtag or (key, TAGS.index(t)))
        NS_ = NEWTON.get((t, key))
        if NS_ is None:
            NS_ = Z.newton_stack(sky[t], lab, nlab, modmed); NEWTON[(t, key)] = NS_
        if sky_excl is None:
            mN, sdN, Rn = np.nanmean(NS_, 0), np.nanstd(NS_, 0, ddof=1), R_SKY
        else:
            kp = np.arange(R_SKY) != sky_excl
            mN, sdN, Rn = np.nanmean(NS_[kp], 0), np.nanstd(NS_[kp], 0, ddof=1), R_SKY - 1
        D = r - mN; S = np.sqrt(e ** 2 + sdN ** 2 / Rn)
        return D, S, n

    # ---------------- baseline (unstratified)
    base, S0 = {}, {}
    for t in TAGS:
        lab0 = np.where((smp[t]["s"] >= 0.3) & (smp[t]["s"] < 30), 0, -1)
        smp[t]["lab0"] = lab0
        D, S, n = measure(t, lab0, 1, "all")
        base[t] = Z.pools(D[0], S[0]); S0[t] = S[0]; base[t]["D"] = D[0]; base[t]["n"] = n[0]
        P(f"  baseline {t}: close {base[t]['C']:+.4f} +- {base[t]['sC']:.4f}, wide {base[t]['W']:+.4f} +- {base[t]['sW']:.4f}, "
          f"level {base[t]['L']:+.4f} +- {base[t]['sL']:.4f}, rise {base[t]['R']:+.4f} +- {base[t]['sR']:.4f}")
    rise_diff = base["V"]["R"] - base["U"]["R"]; s_rise_diff = math.hypot(base["V"]["sR"], base["U"]["sR"])
    RES["baseline"] = {t: {k: base[t][k] for k in ("C", "W", "L", "R", "sC", "sW", "sL", "sR")} for t in TAGS}
    RES["baseline_rise_diff"] = (rise_diff, s_rise_diff)

    # ---------------- Q1
    kap = {t: {nm: ctl[t]["kappa_pool"][nm]["kappa"] for nm in ("close", "wide")} for t in TAGS}
    kape = {t: {nm: ctl[t]["kappa_pool"][nm]["kappa_err"] for nm in ("close", "wide")} for t in TAGS}
    q1 = {}
    P("")
    P("Q1: chance-alignment fraction among kept pairs (mean R = expected fraction as R stands; x kappa = calibrated)")
    for t in TAGS:
        sm = smp[t]; jb = Z.bin_of(sm["s"]); rows = []
        for j in range(NB):
            m = jb == j
            R = sm["R"][m]
            sR = float(np.nansum(R)); n = int(m.sum()); kp = kap[t]["close" if j < NCL else "wide"]
            rows.append(dict(n=n, sumR=sR, meanR=sR / n if n else float("nan"), frac_cal=kp * sR / n if n else float("nan"),
                             kappa_bin=ctl[t]["kappa_bin"][j]["kappa"], kappa_bin_err=ctl[t]["kappa_bin"][j]["kappa_err"],
                             n_R_ge_1e3=int(np.sum(R >= 1e-3)), n_R_ge_1e4=int(np.sum(R >= 1e-4))))
        pool = {}
        for nm, sl in (("close", slice(0, NCL)), ("wide", slice(NCL, NB))):
            n = sum(x["n"] for x in rows[sl]); sR = sum(x["sumR"] for x in rows[sl])
            pool[nm] = dict(n=n, sumR=sR, meanR=sR / n, kappa=kap[t][nm], kappa_err=kape[t][nm], frac_cal=kap[t][nm] * sR / n)
        q1[t] = dict(bins=rows, pools=pool)
        P(f"  {t}: bin | n | sum R | mean R | kappa_bin | calibrated fraction (pool kappa)")
        for j, x in enumerate(rows):
            P(f"    {EDGES[j]:5.2f}-{EDGES[j + 1]:5.2f} | {x['n']:5d} | {x['sumR']:7.3f} | {x['meanR']:.2e} | {x['kappa_bin']:.2f} +- {x['kappa_bin_err']:.2f} | {x['frac_cal']:.2e}")
        for nm, x in pool.items():
            P(f"    {t} {nm} pool: n {x['n']}, sum R {x['sumR']:.3f}, mean R {x['meanR']:.2e}; kappa {x['kappa']:.3f} +- {x['kappa_err']:.3f}; "
              f"calibrated fraction {x['frac_cal']:.2e}")
    RES["Q1"] = q1

    # ---------------- Q2 dose-response
    def trend_of(t, lab, key, vt=None, s=None, sky_excl=None, seedtag=None, nh=1):
        D, S, n = measure(t, lab, 3 * nh, key, vt, s, sky_excl, seedtag)
        out = []
        for h in range(nh):
            Ws = [wide_pool(D[3 * h + k], S[3 * h + k]) for k in range(3)]
            tr = Ws[2][0] - Ws[0][0]; st = math.hypot(Ws[2][1], Ws[0][1])
            out.append(dict(W=Ws, trend=tr, s=st, z=tr / st, n=[int(n[3 * h + k][NCL:].sum()) for k in range(3)]))
        return out
    q2 = {}
    for t in TAGS:
        smp[t]["labT"] = tercile_labels(smp[t]["R"], smp[t]["s"])
        q2[t] = trend_of(t, smp[t]["labT"], "T")[0]
        rmed = [float(np.nanmedian(smp[t]["R"][smp[t]["labT"] == k])) for k in range(3)]
        q2[t]["median_R"] = rmed
    cb = Z.combine([(q2[t]["trend"], q2[t]["s"]) for t in TAGS])
    q2["U+V"] = dict(trend=cb[0], s=cb[1], z=cb[0] / cb[1])
    P("")
    P("Q2: dose-response inside the wide pool (terciles of R at fixed separation; W per tercile; trend = T3 - T1)")
    for t in TAGS:
        x = q2[t]
        P(f"  {t}: W " + " | ".join(f"T{k + 1} {x['W'][k][0]:+.4f} +- {x['W'][k][1]:.4f} [{x['n'][k]}; median R {x['median_R'][k]:.1e}]" for k in range(3))
          + f"; trend {x['trend']:+.4f} +- {x['s']:.4f} (z {x['z']:+.2f})")
    P(f"  U + V: trend {q2['U+V']['trend']:+.4f} +- {q2['U+V']['s']:.4f} (z {q2['U+V']['z']:+.2f})")
    RES["Q2"] = q2

    # ---------------- information: correlation with Q, Q2 at fixed Q
    info = {}
    for t in TAGS:
        sm = smp[t]; jb = Z.bin_of(sm["s"])
        wm = (jb >= NCL) & (jb < NB) & np.isfinite(sm["R"]) & np.isfinite(sm["Q"])
        rho = spearmanr(sm["R"][wm], sm["Q"][wm])
        # within-bin rank correlation, averaged with pair-number weights
        rb = []
        for j in range(NCL, NB):
            m = wm & (jb == j)
            rb.append((spearmanr(sm["R"][m], sm["Q"][m])[0], int(m.sum())))
        rho_w = sum(r * n for r, n in rb) / sum(n for _, n in rb)
        half = np.full(sm["n"], np.nan)
        for j in range(NCL, NB):
            m = wm & (jb == j)
            med = np.median(sm["Q"][m])
            half[m] = (sm["Q"][m] > med).astype(float)
        labH = tercile_labels(sm["R"], sm["s"], nsplit=np.where(np.isfinite(half), half, -1))
        labH[~np.isfinite(half)] = -1
        th = trend_of(t, labH, "TH", nh=2)
        comb = Z.combine([(x["trend"], x["s"]) for x in th])
        info[t] = dict(spearman=float(rho[0]), spearman_p=float(rho[1]), spearman_within_bin=float(rho_w), halves=th, halves_combined=comb)
    info["U+V"] = dict(halves_combined=Z.combine([info[t]["halves_combined"] for t in TAGS]),
                       low_Q=Z.combine([(info[t]["halves"][0]["trend"], info[t]["halves"][0]["s"]) for t in TAGS]),
                       high_Q=Z.combine([(info[t]["halves"][1]["trend"], info[t]["halves"][1]["s"]) for t in TAGS]))
    P("")
    P("Information: R versus DR4ZX1's cleanliness score Q (wide pool)")
    for t in TAGS:
        x = info[t]
        P(f"  {t}: Spearman rho(R, Q) {x['spearman']:+.3f} (p {x['spearman_p']:.1e}); within-bin mean {x['spearman_within_bin']:+.3f}; "
          f"trend in low-Q half {x['halves'][0]['trend']:+.4f} +- {x['halves'][0]['s']:.4f}, high-Q half {x['halves'][1]['trend']:+.4f} +- "
          f"{x['halves'][1]['s']:.4f}; halves combined {x['halves_combined'][0]:+.4f} +- {x['halves_combined'][1]:.4f}")
    x = info["U+V"]
    P(f"  U + V at fixed Q: low-Q {x['low_Q'][0]:+.4f} +- {x['low_Q'][1]:.4f}, high-Q {x['high_Q'][0]:+.4f} +- {x['high_Q'][1]:.4f}, "
      f"combined {x['halves_combined'][0]:+.4f} +- {x['halves_combined'][1]:.4f}")
    RES["info_Q"] = info

    # ---------------- Q3 forward model
    ctlv = {}
    for t in TAGS:
        vv, ss = carr[f"{t}_vt"].astype(float), carr[f"{t}_s"].astype(float)
        jc = Z.bin_of(ss); pools_ = []; merged = []
        for j in range(NB):
            lo = hi = j
            while np.sum((jc >= lo) & (jc <= hi)) < 30 and (lo > 0 or hi < NB - 1):
                lo, hi = max(0, lo - 1), min(NB - 1, hi + 1)
            pools_.append(vv[(jc >= lo) & (jc <= hi)]); merged.append((lo, hi, int(np.sum((jc >= lo) & (jc <= hi)))))
        ctlv[t] = pools_
        RES.setdefault("control_pools", {})[t] = merged

    def plant(t, s_mock, vt_mock, k, kapd, rng, R=None):
        sm = smp[t]; R = sm["R"] if R is None else R
        jb = Z.bin_of(s_mock)
        kp = np.where(Z.bin_of(sm["s"]) < NCL, kapd["close"], kapd["wide"])
        p = np.where(np.isfinite(R), np.minimum(1.0, k * kp * np.nan_to_num(R)), 0.0)
        hit = (rng.random(len(p)) < p) & (jb >= 0) & (jb < NB)
        v = vt_mock.copy()
        for j in range(NB):
            ii = np.flatnonzero(hit & (jb == j))
            if len(ii):
                v[ii] = rng.choice(ctlv[t][j], len(ii))
        return v, int(hit.sum())

    def forward(k, kapd_all, tag):
        out = {}
        for t in TAGS:
            lab0 = smp[t]["lab0"]; dif = []; nh = []
            for i in range(R_SKY):
                s_i, v_i = sky[t][0][i], sky[t][1][i]
                rng = np.random.default_rng(SEED_FM + 100 * TAGS.index(t) + i + (0 if tag == "primary" else 50000 + int(1000 * k)))
                v1, nhit = plant(t, s_i, v_i, k, kapd_all[t], rng)
                r0_ = Z.rb_cells(s_i, v_i, lab0, 1, modmed)[0]; r1_ = Z.rb_cells(s_i, v1, lab0, 1, modmed)[0]
                dif.append(r1_ - r0_); nh.append(nhit)
            dif = np.array(dif)
            Dfm = np.nanmean(dif, 0); mc = np.nanstd(dif, 0, ddof=1) / math.sqrt(R_SKY)
            p = Z.pools(Dfm, S0[t])
            per = [Z.pools(d, S0[t]) for d in dif]
            mcq = {q: float(np.std([x[q] for x in per], ddof=1) / math.sqrt(R_SKY)) for q in ("W", "C", "L", "R")}
            R0 = p["R"] - cdict[t] * p["L"]
            mcR0 = float(np.std([x["R"] - cdict[t] * x["L"] for x in per], ddof=1) / math.sqrt(R_SKY))
            out[t] = dict(D=Dfm.tolist(), mc=mc.tolist(), W=p["W"], C=p["C"], L=p["L"], R=p["R"], R0=R0, mc_pool=mcq, mc_R0=mcR0,
                          n_planted_mean=float(np.mean(nh)), W_per_sky=[x["W"] for x in per])
        out["D"] = out["V"]["R"] - out["U"]["R"]; out["mc_D"] = math.hypot(out["V"]["mc_pool"]["R"], out["U"]["mc_pool"]["R"])
        out["D_R0"] = out["V"]["R0"] - out["U"]["R0"]
        return out
    fm = forward(1.0, kap, "primary")
    fm1 = forward(1.0, {t: {"close": 1.0, "wide": 1.0} for t in TAGS}, "kappa1")
    D, mcD = fm["D"], fm["mc_D"]
    k_tw = 100.0 if D <= 0 else float(np.clip(Mdiff / D, 1, 100))
    fmk = forward(k_tw, kap, "twin")
    P("")
    P("Q3: forward model (chance pairs planted in the 64 Newton skies at p = kappa x R, control velocities from the shifted catalogue)")
    for t in TAGS:
        x = fm[t]
        P(f"  {t}: planted per sky {x['n_planted_mean']:.2f}; Delta_b " + " ".join(f"{d:+.5f}" for d in x["D"]))
        P(f"     W {x['W']:+.5f}, C {x['C']:+.5f}, L {x['L']:+.5f}, rise {x['R']:+.5f} +- {x['mc_pool']['R']:.5f} (MC), R0 {x['R0']:+.5f}; "
          f"measured rise {base[t]['R']:+.4f} +- {base[t]['sR']:.4f}; DR4ZX1 R0 {psm[t]['R0']:+.4f}")
        P(f"     with kappa = 1 (R as it stands): rise {fm1[t]['R']:+.5f}, L {fm1[t]['L']:+.5f}, R0 {fm1[t]['R0']:+.5f}")
    P(f"  D = FM rise V - FM rise U = {D:+.5f} +- {mcD:.5f} (MC); in R0 {fm['D_R0']:+.5f}; measured V - U rise {rise_diff:+.4f} +- {s_rise_diff:.4f}, "
      f"in R0 M = {Mdiff:+.4f} +- {sM:.4f}; D / M = {D / Mdiff:+.3f}")
    P(f"  twin rate k_tw = clip(M / D, 1, 100) = {k_tw:.2f}; FM at k_tw: W U {fmk['U']['W']:+.4f}, V {fmk['V']['W']:+.4f}; rise U {fmk['U']['R']:+.4f}, "
      f"V {fmk['V']['R']:+.4f}; D {fmk['D']:+.4f}")
    strip = lambda d: {k: v for k, v in d.items() if k != "W_per_sky"} if isinstance(d, dict) else d
    RES["Q3"] = dict(primary={k: strip(v) for k, v in fm.items()}, kappa1={k: strip(v) for k, v in fm1.items()},
                     k_tw=k_tw, at_k_tw={k: strip(v) for k, v in fmk.items()})

    # ---------------- Q4 tight rungs
    q4 = {}
    for thr in (None, 1e-3, 1e-4):
        cells = []; row = {}
        for t in TAGS:
            sm = smp[t]; jb = Z.bin_of(sm["s"])
            keep = (sm["lab0"] == 0) & ((jb < NCL) | (np.nan_to_num(sm["R"], nan=1.0) < (thr if thr else np.inf)))
            lab = np.where(keep, 0, -1)
            Dq, Sq, n = measure(t, lab, 1, f"rung{thr}")
            p = Z.pools(Dq[0], Sq[0]); cells.append((t, p))
            y, sy = Z.y_of(p, cdict[t])
            row[t] = dict(L=p["L"], sL=p["sL"], R=p["R"], sR=p["sR"], R0=y, sR0=sy, n_wide=int(n[0][NCL:].sum()), n_close=int(n[0][:NCL].sum()))
        r = Z.r0_of(cells, cdict, None, cpops)
        row["U+V"] = dict(L=Z.combine([(row[t]["L"], row[t]["sL"]) for t in TAGS]), R=Z.combine([(row[t]["R"], row[t]["sR"]) for t in TAGS]),
                          R0=r["R0"], stat=r["stat"], sys=r["sys"], tot=r["tot"])
        q4["none" if thr is None else f"{thr:g}"] = row
    P("")
    P("Q4: tight rungs on the wide pool (close pool unchanged); L, rise, R0 = rise - c L (unstratified)")
    for k_, row in q4.items():
        P(f"  R < {k_}: " + " | ".join(f"{t} [{row[t]['n_wide']} wide] L {row[t]['L']:+.4f}+-{row[t]['sL']:.4f} rise {row[t]['R']:+.4f}+-{row[t]['sR']:.4f} "
                                       f"R0 {row[t]['R0']:+.4f}+-{row[t]['sR0']:.4f}" for t in TAGS)
          + f" | U+V L {row['U+V']['L'][0]:+.4f}+-{row['U+V']['L'][1]:.4f} rise {row['U+V']['R'][0]:+.4f}+-{row['U+V']['R'][1]:.4f} "
            f"R0 {row['U+V']['R0']:+.4f}+-{row['U+V']['tot']:.4f} (stat {row['U+V']['stat']:.4f}, sys {row['U+V']['sys']:.4f})")
    RES["Q4"] = q4

    # ---------------- twins
    tw = {"TCa": [], "TCb": [], "TCc": []}
    for i in range(NTW):
        rd = {}
        for t in TAGS:
            sm = smp[t]; s_i, v_i = sky[t][0][i], sky[t][1][i]
            rng = np.random.default_rng(SEED_TW + 0 * 1000 + 100 * TAGS.index(t) + i)
            v_pl, _ = plant(t, s_i, v_i, k_tw, kap[t], rng)
            Da, Sa, _ = measure(t, sm["lab0"], 1, "all", v_pl, s_i, i, ("twA_all", TAGS.index(t), i))
            Wa = wide_pool(Da[0], Sa[0])
            ta = trend_of(t, sm["labT"], "T", v_pl, s_i, i, ("twA", TAGS.index(t), i))[0]
            tb = trend_of(t, sm["labT"], "T", v_i, s_i, i, ("twB", TAGS.index(t), i))[0]
            rs = np.random.default_rng(4243 + i)
            Rsh = sm["R"].copy(); jb = Z.bin_of(sm["s"])
            for j in range(NB):
                ib = np.flatnonzero(jb == j)
                Rsh[ib] = Rsh[ib][rs.permutation(len(ib))]
            labS = tercile_labels(Rsh, sm["s"])
            tc = trend_of(t, labS, f"S{i}", v_pl, s_i, i, ("twC", TAGS.index(t), i))[0]
            NEWTON.pop((t, f"S{i}"), None)
            rd[t] = dict(Wa=Wa, Wexp=fmk[t]["W"], ta=ta, tb=tb, tc=tc)
        for nm, key in (("TCa", "ta"), ("TCb", "tb"), ("TCc", "tc")):
            c_ = Z.combine([(rd[t][key]["trend"], rd[t][key]["s"]) for t in TAGS])
            e = dict(V=dict(trend=rd["V"][key]["trend"], s=rd["V"][key]["s"], z=rd["V"][key]["z"]),
                     U=dict(trend=rd["U"][key]["trend"], s=rd["U"][key]["s"], z=rd["U"][key]["z"]),
                     UV=dict(trend=c_[0], s=c_[1], z=c_[0] / c_[1]))
            if nm == "TCa":
                e["W"] = {t: dict(W=rd[t]["Wa"][0], s=rd[t]["Wa"][1], Wexp=rd[t]["Wexp"]) for t in TAGS}
                e["pass"] = bool(all(abs(rd[t]["Wa"][0] - rd[t]["Wexp"]) < 2 * rd[t]["Wa"][1] for t in TAGS) and e["V"]["z"] >= 2 and e["UV"]["z"] >= 2)
            else:
                e["pass"] = bool(abs(e["V"]["z"]) < 2 and abs(e["UV"]["z"]) < 2)
            tw[nm].append(e)
        P(f"  twin seed {i}: TCa z V {tw['TCa'][-1]['V']['z']:+.2f} UV {tw['TCa'][-1]['UV']['z']:+.2f} W U {rd['U']['Wa'][0]:+.4f} (exp {rd['U']['Wexp']:+.4f}) "
          f"V {rd['V']['Wa'][0]:+.4f} (exp {rd['V']['Wexp']:+.4f}) -> {tw['TCa'][-1]['pass']}; TCb z V {tw['TCb'][-1]['V']['z']:+.2f} UV "
          f"{tw['TCb'][-1]['UV']['z']:+.2f} -> {tw['TCb'][-1]['pass']}; TCc z V {tw['TCc'][-1]['V']['z']:+.2f} UV {tw['TCc'][-1]['UV']['z']:+.2f} -> {tw['TCc'][-1]['pass']}")
    score = {nm: sum(x["pass"] for x in v) for nm, v in tw.items()}
    passed = {nm: score[nm] >= 8 for nm in score}
    RES["twins"] = dict(reads=tw, score=score, passed=passed)

    # ---------------- words
    sMp = math.hypot(sM, mcD)
    words = {}
    for nm, z in (("V", q2["V"]["z"]), ("U+V", q2["U+V"]["z"])):
        if abs(D - Mdiff) < sMp and z >= 3:
            w = "CHANCE ALIGNMENTS CARRY THE FAR SAMPLE'S RISE"
        elif D >= Mdiff / 3 or 2 <= z < 3:
            w = "CHANCE ALIGNMENTS CARRY PART OF IT"
        else:
            w = "CHANCE ALIGNMENTS DO NOT CARRY IT"
        if w.endswith("RISE") and not all(passed.values()):
            pass
        words[nm] = w if all(passed.values()) else f"NO WORD (twin failed: " + ", ".join(f"{k} {score[k]}/10" for k in score) + f"); the rule alone gives {w}"
    RES["words"] = words
    RES["word_inputs"] = dict(D=D, mc_D=mcD, M=Mdiff, sigma_M=sM, sigma_M_prime=sMp, z_V=q2["V"]["z"], z_UV=q2["U+V"]["z"])
    P("")
    for nm, w in words.items():
        P(f"WORD ({nm}): {w}")
    P(f"  inputs: D {D:+.5f} +- {mcD:.5f}, M {Mdiff:+.4f} +- {sM:.4f} (M/3 {Mdiff / 3:+.4f}); trend z V {q2['V']['z']:+.2f}, U+V {q2['U+V']['z']:+.2f}; "
      f"twins " + ", ".join(f"{k} {score[k]}/10 {'PASS' if passed[k] else 'FAIL'}" for k in score))
    # ---------------- information only (DEPARTURES D-RC1-02): the frozen TCa cap (k <= 100) gave a planted effect too small
    # to see; here the rate k_carry at which the forward model's V - U rise difference equals M (no cap), and TCa at that
    # rate.  Does not replace the frozen TCa; no word depends on it.
    ks = [300.0, 1000.0, 3000.0, 10000.0, 30000.0]
    Dk = []
    for k_ in ks:
        f_ = forward(k_, kap, "info")
        Dk.append((k_, f_["D"], f_["V"]["R"], f_["U"]["R"], f_["V"]["L"], f_["U"]["L"]))
        P(f"  info: FM at k = {k_:g}: D {f_['D']:+.4f}; rise V {f_['V']['R']:+.4f}, U {f_['U']['R']:+.4f}; L V {f_['V']['L']:+.4f}, U {f_['U']['L']:+.4f}; "
          f"planted per sky V {f_['V']['n_planted_mean']:.0f}, U {f_['U']['n_planted_mean']:.0f}")
    reach = [x for x in Dk if x[1] >= Mdiff]
    info2 = dict(scan=Dk)
    if reach:
        lo_ = max([x for x in Dk if x[1] < Mdiff], key=lambda x: x[0], default=(1.0, D))
        hi_ = min(reach, key=lambda x: x[0])
        k_c = float(math.exp(np.interp(Mdiff, [lo_[1], hi_[1]], [math.log(lo_[0]), math.log(hi_[0])])))
        fkc = forward(k_c, kap, "info")
        ta_ = []
        for i in range(NTW):
            rd = {}
            for t in TAGS:
                sm = smp[t]; s_i, v_i = sky[t][0][i], sky[t][1][i]
                rng = np.random.default_rng(SEED_TW + 9000 + 100 * TAGS.index(t) + i)
                v_pl, _ = plant(t, s_i, v_i, k_c, kap[t], rng)
                Da, Sa, _ = measure(t, sm["lab0"], 1, "all", v_pl, s_i, i, ("twI_all", TAGS.index(t), i))
                rd[t] = dict(W=wide_pool(Da[0], Sa[0]), tr=trend_of(t, sm["labT"], "T", v_pl, s_i, i, ("twI", TAGS.index(t), i))[0])
            c_ = Z.combine([(rd[t]["tr"]["trend"], rd[t]["tr"]["s"]) for t in TAGS])
            ok_ = all(abs(rd[t]["W"][0] - fkc[t]["W"]) < 2 * rd[t]["W"][1] for t in TAGS) and rd["V"]["tr"]["z"] >= 2 and c_[0] / c_[1] >= 2
            ta_.append(dict(zV=rd["V"]["tr"]["z"], zUV=c_[0] / c_[1], W={t: (rd[t]["W"][0], rd[t]["W"][1], fkc[t]["W"]) for t in TAGS}, pass_=bool(ok_)))
            P(f"  info TCa at k_carry {k_c:.0f}, seed {i}: z V {ta_[-1]['zV']:+.2f}, UV {ta_[-1]['zUV']:+.2f}; W U {rd['U']['W'][0]:+.4f} (exp {fkc['U']['W']:+.4f}), "
              f"V {rd['V']['W'][0]:+.4f} (exp {fkc['V']['W']:+.4f}) -> {ok_}")
        info2.update(k_carry=k_c, fm={t: {q: fkc[t][q] for q in ("W", "C", "L", "R", "R0", "n_planted_mean")} for t in TAGS}, D=fkc["D"],
                     reads=ta_, score=sum(x["pass_"] for x in ta_), trend_z_ge2_V=sum(x["zV"] >= 2 for x in ta_),
                     trend_z_ge3_V=sum(x["zV"] >= 3 for x in ta_))
        P(f"  info TCa at k_carry {k_c:.0f} (FM D {fkc['D']:+.4f}): frozen pass mark met in {info2['score']}/10; V trend >= 2 sigma in "
          f"{info2['trend_z_ge2_V']}/10, >= 3 sigma in {info2['trend_z_ge3_V']}/10")
    RES["info_TCa_carry"] = info2
    RES["wall_s"] = time.time() - t0
    P(f"wall {RES['wall_s']:.0f} s. " + HDR)

    def dflt(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, np.integer):
            return int(o)
        return float(o)

    def strip2(o):
        if isinstance(o, dict):
            return {str(k): strip2(v) for k, v in o.items() if k not in ("aR", "aL", "var", "D_arr")}
        if isinstance(o, (list, tuple)):
            return [strip2(v) for v in o]
        return o
    json.dump(strip2(RES), open(os.path.join(HERE, "rc1_results.json"), "w"), indent=1, default=dflt)
    open(os.path.join(HERE, "rc1_results.out"), "w").write("\n".join(lines) + "\n")
    np.savez(os.path.join(HERE, "rc1_q2_cells.npz"), **{f"{t}_labT_W": np.array([q2[t]["W"][k][0] for k in range(3)]) for t in TAGS})


if __name__ == "__main__":
    main()
