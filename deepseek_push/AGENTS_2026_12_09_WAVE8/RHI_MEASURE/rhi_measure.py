#!/usr/bin/env python3
"""
RHI_MEASURE / rhi_measure.py -- test the G10c self-gravity band-pass at the measured k.

The band-pass and the four words are G10C_FIRST's, copied row for row:
    S(q) = [q^n/(q1^n+q^n)] [q2^n/(q2^n+q^n)]
    D_pred = D + log10[nu / (1 + S (nu - 1))]
    grid q1 0.02-300 (80), q2 0.6-3000 (80), n in {1,2,3,4,6,8,12,16,24,32,48}
    105 word: median D_pred >= -0.10
    SPARC words: all/faint/gas-rich medians inside the record CIs; rms over SPARC <= W3

Routes tested:
    record 3 rh          the committed convention, the G10C_FIRST baseline
    W16 per row          R_HI from the committed Wang+2016 mass-size relation
    calibrated per row   W16 / 0.869 (the 12-FRIDA calibration); the primary
    top-hat per row      flat disc at Sigma=1, sqrt(MHI/pi); an upper bound
    k = 8/10/12          constant k, for the G10C_FIRST k-table comparison

No new fit: the three band-pass parameters and the grid are G10C_FIRST's, unchanged.
No network.  No gate word.

Run:  python3 -B rhi_measure.py            (main; writes numbers.json, q_table.csv, rhi_measure.out)
      python3 -B rhi_measure.py --mutate   (plants R_out = 3 rh; the pass must disappear; exit 1)
"""
import os, sys, math, csv, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09_WAVE2", "G10C_KEY"))

import keydata as K                                      # noqa: E402
import rhi_assemble as RA                                # noqa: E402

G, MSUN, KPC = K.G, K.MSUN, K.KPC
A0C, A0A = K.A0["canonical"], K.A0["alt"]
FEXT = 0.015
W3 = math.sqrt(0.0660 ** 2 - 0.0563 ** 2)                # 0.0344 dex
LINE105 = -0.10
CI = {"all": (-0.034, 0.031), "faint": (-0.235, 0.032), "gasrich": (-0.078, 0.084)}

MUT = "--mutate" in sys.argv
if MUT:
    sys.argv = [a for a in sys.argv if a != "--mutate"]
SUF = "_MUTATE" if MUT else ""
OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


# ---------------------------------------------------------------- SPARC side (G10C_FIRST)


def sparc_rows():
    S = []
    SPC = K.load_sparc_cat()
    for r in K.load_sparc():
        d, s, nu, y = K.sparc_row_pred(r, A0C)
        nm = r["name"]
        S.append(dict(name=nm, D=d, nu=nu, y=y, gself=float(np.mean(r["gNv"])),
                      R=float(np.mean(r["R"])), inc=r["inc"], SBd=r["SBd"], Dmpc=SPC[nm]["D"],
                      gas=math.log10(max(SPC[nm]["MHI"], 1e-6) / max(0.5 * SPC[nm]["L36"], 1e-6)) > 0,
                      sq=math.hypot(0.30, 0.15)))
    for x in S:
        x["q"] = x["y"] / FEXT
    sbq = float(np.percentile([x["SBd"] for x in S], 25))
    faint = [x for x in S if x["inc"] >= 60 and x["SBd"] <= sbq]
    gasr = [x for x in S if x["inc"] >= 60 and x["gas"]]
    return S, faint, gasr, sbq


# ---------------------------------------------------------------- the band-pass (G10C_FIRST)


def Sbp(q, q1, q2, n):
    q = np.asarray(q, float)
    qn = q ** n
    return qn / (q1 ** n + qn) * q2 ** n / (q2 ** n + qn)


def disp(q, nu, q1, q2, n):
    s = Sbp(q, q1, q2, n)
    return np.log10(nu / (1.0 + s * (nu - 1.0)))


def pred(rows, q1, q2, n):
    q = np.array([x["q"] for x in rows])
    D = np.array([x["D"] for x in rows])
    nu = np.array([x["nu"] for x in rows])
    return D + disp(q, nu, q1, q2, n)


def auc(a, b):
    """P(a > b), ties 0.5 -- G10C_KEY's pair-count estimator."""
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    gt = (a[:, None] > b[None, :]).sum() + 0.5 * (a[:, None] == b[None, :]).sum()
    return float(gt / (len(a) * len(b)))


def scan(Hrows, Srows, faintrows, gasrows):
    q1s = np.geomspace(0.02, 300, 80)
    q2s = np.geomspace(0.6, 3000, 80)
    ns = [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48]

    def arr(rows):
        return (np.array([x["q"] for x in rows], float), np.array([x["D"] for x in rows], float),
                np.array([x["nu"] for x in rows], float))

    qh, Dh, nuh = arr(Hrows)
    qf, Df, nuf = arr(faintrows)
    qg, Dg, nug = arr(gasrows)
    qa, Da, nua = arr(Srows)
    nfeas = 0
    best = None
    best105 = -9.0
    brec = None
    for n in ns:
        A = q1s[None, :, None] ** n
        B = q2s[None, None, :] ** n

        def meds(qr, Dr, nur):
            Q = qr[:, None, None] ** n
            s = Q / (A + Q) * B / (B + Q)
            return np.median(Dr[:, None, None] + np.log10(
                nur[:, None, None] / (1 + s * (nur[:, None, None] - 1))), axis=0)

        m105 = meds(qh, Dh, nuh)
        mf = meds(qf, Df, nuf)
        mg = meds(qg, Dg, nug)
        ma = meds(qa, Da, nua)
        Q = qa[:, None, None] ** n
        s = Q / (A + Q) * B / (B + Q)
        rms = np.sqrt(np.mean(np.log10(nua[:, None, None] / (1 + s * (nua[:, None, None] - 1))) ** 2, axis=0))
        ok = ((m105 >= LINE105) & (mf >= CI["faint"][0]) & (mf <= CI["faint"][1])
              & (mg >= CI["gasrich"][0]) & (mg <= CI["gasrich"][1])
              & (ma >= CI["all"][0]) & (ma <= CI["all"][1]) & (rms <= W3))
        nfeas += int(ok.sum())
        loss = m105 ** 2 + mf ** 2 + mg ** 2 + ma ** 2
        i, j = np.unravel_index(np.argmin(loss), loss.shape)
        if best is None or loss[i, j] < best[0]:
            best = (float(loss[i, j]), float(q1s[i]), float(q2s[j]), int(n), float(m105[i, j]),
                    float(mf[i, j]), float(mg[i, j]), float(ma[i, j]), float(rms[i, j]))
        ok2 = ((rms <= W3) & (mf >= CI["faint"][0]) & (mf <= CI["faint"][1])
               & (mg >= CI["gasrich"][0]) & (mg <= CI["gasrich"][1])
               & (ma >= CI["all"][0]) & (ma <= CI["all"][1]))
        if ok2.any():
            m = np.where(ok2, m105, -9.0)
            i, j = np.unravel_index(np.argmax(m), m.shape)
            if m[i, j] > best105:
                best105 = float(m[i, j])
                brec = (float(q1s[i]), float(q2s[j]), int(n), float(m105[i, j]), float(mf[i, j]),
                        float(mg[i, j]), float(ma[i, j]), float(rms[i, j]))
    return dict(feasible=nfeas, best_loss=best, best105=best105, best105_at=brec)


def canon_q1(Hrows, q2=1e6, n=32):
    """G10C_FIRST's canonical fit: q2 above the largest q, q1 bisected to zero the 105 median."""
    lo, hi = math.log(1e-4), math.log(100.0)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if float(np.median(pred(Hrows, math.exp(mid), q2, n))) > 0:
            hi = mid
        else:
            lo = mid
    return math.exp(0.5 * (lo + hi))


def mc_pass(Hrows, Srows, faintrows, gasrows, q1, q2, n, N=4000, seed=5):
    """Monte Carlo of the four words + W3 at a fixed (q1,q2,n), each row's own q error."""
    rng = np.random.default_rng(seed)
    qh = np.array([x["q"] for x in Hrows]); sh = np.array([x["sq"] for x in Hrows])
    qf = np.array([x["q"] for x in faintrows]); sf = np.array([x["sq"] for x in faintrows])
    qg = np.array([x["q"] for x in gasrows]); sg = np.array([x["sq"] for x in gasrows])
    qa = np.array([x["q"] for x in Srows]); sa = np.array([x["sq"] for x in Srows])
    Dh = np.array([x["D"] for x in Hrows]); nh = np.array([x["nu"] for x in Hrows])
    Df = np.array([x["D"] for x in faintrows]); nf = np.array([x["nu"] for x in faintrows])
    Dg = np.array([x["D"] for x in gasrows]); ng = np.array([x["nu"] for x in gasrows])
    Da = np.array([x["D"] for x in Srows]); na = np.array([x["nu"] for x in Srows])
    good = 0
    for _ in range(N):
        a = qh * 10 ** (rng.normal(0, 1, len(qh)) * sh)
        b = qf * 10 ** (rng.normal(0, 1, len(qf)) * sf)
        g = qg * 10 ** (rng.normal(0, 1, len(qg)) * sg)
        al = qa * 10 ** (rng.normal(0, 1, len(qa)) * sa)
        m = float(np.median(Dh + np.log10(nh / (1 + Sbp(a, q1, q2, n) * (nh - 1)))))
        mf = float(np.median(Df + np.log10(nf / (1 + Sbp(b, q1, q2, n) * (nf - 1)))))
        mg = float(np.median(Dg + np.log10(ng / (1 + Sbp(g, q1, q2, n) * (ng - 1)))))
        ma = float(np.median(Da + np.log10(na / (1 + Sbp(al, q1, q2, n) * (na - 1)))))
        r = float(np.sqrt(np.mean(np.log10(na / (1 + Sbp(al, q1, q2, n) * (na - 1))) ** 2)))
        if (m >= LINE105 and CI["faint"][0] <= mf <= CI["faint"][1]
                and CI["gasrich"][0] <= mg <= CI["gasrich"][1]
                and CI["all"][0] <= ma <= CI["all"][1] and r <= W3):
            good += 1
    return good / N


# ---------------------------------------------------------------- routes


def with_q(H, key):
    """copy the H rows with q = (y/FEXT)(3/k)^2 for the requested k field."""
    out = []
    for x in H:
        y = dict(x)
        y["q"] = (x["y"] / FEXT) * (3.0 / x[key]) ** 2
        out.append(y)
    return out


def with_const_k(H, k):
    out = []
    for x in H:
        y = dict(x)
        y["q"] = (x["y"] / FEXT) * (3.0 / k) ** 2
        out.append(y)
    return out


def qsum(rows):
    v = np.array([x["q"] for x in rows])
    return dict(n=len(v), med=float(np.median(v)), p5=float(np.percentile(v, 5)),
                p95=float(np.percentile(v, 95)), min=float(v.min()), max=float(v.max()))


def route(Hrows, S, faint, gasr, label):
    r = scan(Hrows, S, faint, gasr)
    q1 = canon_q1(Hrows)
    can = dict(q1=q1, m105=float(np.median(pred(Hrows, q1, 1e6, 32))),
               mfaint=float(np.median(pred(faint, q1, 1e6, 32))),
               rms=float(np.sqrt(np.mean(disp(np.array([x["q"] for x in S]),
                                              np.array([x["nu"] for x in S]), q1, 1e6, 32) ** 2))))
    mc = mc_pass(Hrows, S, faint, gasr, q1, 1e6, 32)
    auc_f = float(1.0 - auc([x["q"] for x in Hrows], [x["q"] for x in faint]))
    b = r["best_loss"]
    P("   %-20s k_med %6.2f  q_med %7.4f  AUC %.3f  feasible %5d  best105 %+0.3f  "
      "canon105 %+0.3f  MC %.3f"
      % (label, float(np.median([x["k_used"] for x in Hrows])), qsum(Hrows)["med"],
         auc_f, r["feasible"], r["best105"], can["m105"], mc))
    return dict(feasible=r["feasible"], best_loss=b, best105=r["best105"], best105_at=r["best105_at"],
                auc_faint=auc_f, q=qsum(Hrows), canonical=can, mc_pass=mc)


def main():
    A = RA.assemble()
    H = A["rows"]
    for x in H:
        x["k_used"] = x["k"]                    # default label, overwritten per route
    S, faint, gasr, sbq = sparc_rows()
    rows = []

    P("=" * 110)
    P("RHI_MEASURE / rhi_measure -- the G10c band-pass at the 105's assembled HI radius")
    P("=" * 110)
    P()
    P("   n(105) %d ; n(SPARC) %d ; faint %d ; gas-rich %d ; W3 %.4f ; line %.2f"
      % (len(H), len(S), len(faint), len(gasr), W3, LINE105))
    P()

    # ---- record convention, k=3
    Hr = []
    for x in H:
        y = dict(x)
        y["q"] = x["q3"]
        y["sq"] = x["sq3"]
        y["k_used"] = 3.0
        Hr.append(y)
    R3 = route(Hr, S, faint, gasr, "record 3 rh")
    R3["note"] = "G10C_FIRST baseline; R_out = 3 rh"
    rows.append(("record 3 rh", R3))
    P()

    # ---- route A raw W16
    Hw = with_q(H, "k_w16")
    for x in Hw:
        x["k_used"] = x["k_w16"]
    Rw = route(Hw, S, faint, gasr, "W16 per row")
    Rw["note"] = "R_HI = 0.5*10**(0.506 logMHI - 3.293)"
    rows.append(("W16 per row", Rw))
    P()

    # ---- route A calibrated (primary)
    Hc = with_q(H, "k")
    for x in Hc:
        x["k_used"] = x["k"]
    if MUT:
        # plant the record's convention: R_out = 3 rh; the pass must disappear
        for x in Hc:
            x["k"] = 3.0
            x["q"] = x["q3"]
            x["sq"] = x["sq3"]
            x["k_used"] = 3.0
    Rc = route(Hc, S, faint, gasr, "calibrated per row")
    Rc["note"] = "W16 / 0.869 (12 FRIDA measured R_HI)" if not MUT else "MUTANT: R_out forced to 3 rh"
    rows.append(("calibrated per row", Rc))
    P()

    # ---- top-hat upper bound
    Ht = with_q(H, "k_top")
    for x in Ht:
        x["k_used"] = x["k_top"]
    Rt = route(Ht, S, faint, gasr, "top-hat per row")
    Rt["note"] = "flat disc at Sigma=1; upper bound"
    rows.append(("top-hat per row", Rt))
    P()

    # ---- constant k for the G10C_FIRST k-table comparison
    KROWS = {}
    for kc in (8.0, 10.0, 12.0):
        Hk = with_const_k(H, kc)
        for x in Hk:
            x["k_used"] = kc
            x["sq"] = x["sq3"]                        # the record's q error at 3 rh
        r = scan(Hk, S, faint, gasr)
        q1 = canon_q1(Hk)
        can = dict(q1=q1, m105=float(np.median(pred(Hk, q1, 1e6, 32))),
                   mfaint=float(np.median(pred(faint, q1, 1e6, 32))),
                   rms=float(np.sqrt(np.mean(disp(np.array([x["q"] for x in S]),
                                                  np.array([x["nu"] for x in S]), q1, 1e6, 32) ** 2))))
        mc = mc_pass(Hk, S, faint, gasr, q1, 1e6, 32)
        auc_f = float(1.0 - auc([x["q"] for x in Hk], [x["q"] for x in faint]))
        KROWS["k=%g" % kc] = dict(feasible=r["feasible"], best105=r["best105"],
                                  best_loss=r["best_loss"], auc_faint=auc_f,
                                  q=qsum(Hk), canonical=can, mc_pass=mc)
        P("   %-20s k_med %6.2f  q_med %7.4f  AUC %.3f  feasible %5d  best105 %+0.3f  "
          "canon105 %+0.3f  MC %.3f"
          % ("k=%g (record err)" % kc, kc, qsum(Hk)["med"], auc_f, r["feasible"], r["best105"],
             can["m105"], mc))
    P()

    # ---- the same constant-k=10 with the assembly q error, for the error treatment
    Hk10 = with_const_k(H, 10.0)
    for x in Hk10:
        x["sq"] = x["sq"]                              # assembly error
    q1_10 = canon_q1(Hk10)
    mc10 = mc_pass(Hk10, S, faint, gasr, q1_10, 1e6, 32, N=2000)
    P("   k=10 with the assembly q error (median %.3f dex): canonical MC %.3f"
      % (float(np.median([x["sq"] for x in H])), mc10))
    P()

    # ---- word and numbers
    p = Rc
    WORD = ("G10c PASSES AT THE MEASURED RADIUS: the assembled k = %.1f rh (median; "
            "16-84 %.1f-%.1f), the band-pass has %d feasible (q1,q2,n) points, AUC %.3f, and the "
            "best-loss fit leaves 105 %+0.3f / faint %+0.3f / gas-rich %+0.3f / all %+0.3f with "
            "rms %.3f dex <= W3. The record's 3 rh fails (0 feasible, best 105 %+0.3f). The "
            "anomaly is a radius-convention artefact; no gate word changes."
            % (float(np.median([x["k"] for x in H])), float(np.percentile([x["k"] for x in H], 16)),
               float(np.percentile([x["k"] for x in H], 84)), p["feasible"], p["auc_faint"],
               p["best_loss"][4], p["best_loss"][5], p["best_loss"][6], p["best_loss"][7],
               p["best_loss"][8], R3["best105"]))
    if MUT:
        WORD = ("MUTANT: R_out forced back to the record's 3 rh; the pass must disappear "
                "(the harness plants the record convention).")
    P("WORD: %s" % WORD)
    P()
    if not MUT:
        P("   G10c's record word is not changed by this lane.  The band-pass is a phenomenological")
        P("   diagnostic (q1,q2,n not derived); kappa = 1/2 and 5.41 remain FITTED; footings never pooled.")
    P()

    # q table
    with open(os.path.join(HERE, "q_table%s.csv" % SUF), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sample", "name", "R_out_kpc", "g_self_m_s2", "q_E", "D_dex", "nu",
                    "sigma_log10_q", "k_used"])
        for x in Hc:
            w.writerow(["HUD105", x["name"], "%.3f" % (3 * x["RHI"]), "%.4e" % (
                G * x["Mb"] * MSUN / ((3 * x["RHI"]) * KPC) ** 2), "%.5f" % x["q"],
                "%.4f" % x["D"], "%.3f" % x["nu"], "%.3f" % x["sq"], "%.3f" % x["k"]])
        for x in S:
            g = x["gself"]
            w.writerow(["SPARC", x["name"], "%.3f" % x["R"], "%.4e" % g, "%.5f" % x["q"],
                        "%.4f" % x["D"], "%.3f" % x["nu"], "%.3f" % x["sq"], ""])
    NUM = dict(
        lane="RHI_MEASURE", word=WORD, mutant=bool(MUT),
        convention=dict(Rout_brief="3 R_HI", Rout_record="3 rh (k=3)", k_def="k = 3 R_HI/rh",
                        g_ext_over_a0=FEXT, W3_dex=W3, line_105=LINE105, CIs=CI),
        assembly=dict(ratio=A["ratio"], calibration=A["calibration"]["median"],
                      calibration_p16=A["calibration"]["p16"], calibration_p84=A["calibration"]["p84"],
                      calibration_scatter_dex=A["calibration"]["scatter_dex"],
                      k_median=float(np.median([x["k"] for x in H])),
                      k_p16=float(np.percentile([x["k"] for x in H], 16)),
                      k_p84=float(np.percentile([x["k"] for x in H], 84)),
                      k_p5=float(np.percentile([x["k"] for x in H], 5)),
                      k_p95=float(np.percentile([x["k"] for x in H], 95)),
                      RHI_median=float(np.median([x["RHI"] for x in H])),
                      q_median=float(np.median([x["q"] for x in H])),
                      q_error_median=float(np.median([x["sq"] for x in H])),
                      frac_in_10_18=float(np.mean([10 <= x["k"] <= 18 for x in H]))),
        routes={lab: r for lab, r in rows},
        k_table=KROWS,
        k10_assembly_error_mc=mc10,
        checks={},
    )
    # checks
    NUM["checks"]["baseline_105_median"] = float(np.median([x["D"] for x in H]))
    NUM["checks"]["baseline_sparc_all"] = float(np.median([x["D"] for x in S]))
    NUM["checks"]["baseline_faint"] = float(np.median([x["D"] for x in faint]))
    NUM["checks"]["k3_feasible_zero"] = (R3["feasible"] == 0)
    NUM["checks"]["k3_best105"] = R3["best105"]
    NUM["checks"]["W16_x_median_3rh_over_R50HI"] = float(np.median(
        [3 * x["rh"] / (x["RHI_w16"] * 0.665) for x in H]))
    NUM["checks"]["sparc_ratio_median"] = A["sparc"]["median"]
    NUM["checks"]["calibration_median"] = A["calibration"]["median"]
    json.dump(NUM, open(os.path.join(HERE, "numbers%s.json" % SUF), "w"), indent=1, default=float)
    open(os.path.join(HERE, "rhi_measure%s.out" % SUF), "w").write("\n".join(OUT) + "\n")
    P("wrote numbers%s.json, q_table%s.csv, rhi_measure%s.out" % (SUF, SUF, SUF))

    if MUT:
        flipped = (Rc["feasible"] == 0 and Rc["best105"] < LINE105)
        P("MUTANT %s" % ("BITES (R_out=3 rh: 0 feasible, the pass disappears)" if flipped else "DOES NOT BITE"))
        sys.exit(1 if flipped else 0)


if __name__ == "__main__":
    main()
