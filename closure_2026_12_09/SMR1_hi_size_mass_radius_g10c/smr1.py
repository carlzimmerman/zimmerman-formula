#!/usr/bin/env python3
"""
SMR1 / smr1.py -- G10c's band-pass at each HUD's own Wang+2016 HI size-mass radius,
with the 0.06 dex intrinsic scatter propagated per row, both footings (never pooled).

Frozen in FROZEN_CRITERIA.md (committed 834b1aa056 before this file read anything new).
The grader, grid, CIs, W3 and alt-footing convention are G10C_FIRST's, as copied by
RHI_MEASURE's rhi_measure.py; the 105 rows come from RHI_MEASURE's rhi_assemble.assemble().

Run:  python3 -B smr1.py            -> smr1.out, numbers.json, rows.csv
      python3 -B smr1.py --mutate   -> plants R_out = 3 rh in route P; exit 1 when the mutant bites
No network.  No gate word.  kappa = 1/2 and 5.41 FITTED.
"""
import os, sys, math, csv, json, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
RHM = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09_WAVE8", "RHI_MEASURE")
sys.path.insert(0, RHM)
sys.path.insert(0, os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09_WAVE2", "G10C_KEY"))
import keydata as K                      # noqa: E402
import rhi_assemble as RA                # noqa: E402

MUT = "--mutate" in sys.argv
SUF = "_MUTATE" if MUT else ""
A0C, A0A = K.A0["canonical"], K.A0["alt"]
FEXT = 0.015
W3 = math.sqrt(0.0660 ** 2 - 0.0563 ** 2)
LINE105 = -0.10
CI = {"all": (-0.034, 0.031), "faint": (-0.235, 0.032), "gasrich": (-0.078, 0.084)}
SIG_W16 = 0.06
NR, NQ, NF = 300, 300, 4000
Q1S = np.geomspace(0.02, 300, 80)
Q2S = np.geomspace(0.6, 3000, 80)
NS = [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48]
RESOLVED8 = ["AGC 122966", "AGC 219533", "AGC 248945", "AGC 334315", "AGC 749290",
             "AGC 238764", "AGC 749251", "AGC 748738"]
KIN5 = RESOLVED8[:5]
OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


# ------------------------------------------------------------------ rows
def hud_rows():
    A = RA.assemble()
    H = A["rows"]
    for x in H:
        x["nualt"] = float(K.nu(x["y"] * A0C / A0A))
        x["Dalt"] = x["D_N"] - math.log10(x["nualt"])
        x["q3"] = x["y"] / FEXT
    return A, H


def sparc_rows():
    SPC = K.load_sparc_cat()
    RHI = RA.read_sparc_rhi()
    S = []
    for r in K.load_sparc():
        d, s, nu, y = K.sparc_row_pred(r, A0C)
        da, s2, nua, y2 = K.sparc_row_pred(r, A0A)
        nm = r["name"]
        S.append(dict(name=nm, D=d, Dalt=da, nu=nu, nualt=nua, y=y, q=y / FEXT,
                      R=float(np.mean(r["R"])), inc=r["inc"], SBd=r["SBd"],
                      gas=math.log10(max(SPC[nm]["MHI"], 1e-6) / max(0.5 * SPC[nm]["L36"], 1e-6)) > 0,
                      sq=math.hypot(0.30, 0.15),
                      RHI=RHI.get(nm, {}).get("RHI", 0.0), MHI=RHI.get(nm, {}).get("MHI", 0.0)))
    sbq = float(np.percentile([x["SBd"] for x in S], 25))
    faint = [x for x in S if x["inc"] >= 60 and x["SBd"] <= sbq]
    gasr = [x for x in S if x["inc"] >= 60 and x["gas"]]
    return S, faint, gasr


def cis(foot, S, faint, gasr):
    if foot == "canonical":
        return CI
    out = {}
    for k, rows in (("all", S), ("faint", faint), ("gasrich", gasr)):
        sh = float(np.median([x["Dalt"] for x in rows]) - np.median([x["D"] for x in rows]))
        out[k] = (CI[k][0] + sh, CI[k][1] + sh)
    return out


# ------------------------------------------------------------------ grader (G10C_FIRST, vectorized)
def _meds(q, D, nu, n):
    A = Q1S[None, :, None] ** n
    B = Q2S[None, None, :] ** n
    Q = q[:, None, None] ** n
    s = Q / (A + Q) * B / (B + Q)
    corr = np.log10(nu[:, None, None] / (1 + s * (nu[:, None, None] - 1)))
    return np.median(D[:, None, None] + corr, axis=0), corr


def sparc_mask(qa, Da, nua, qf, Df, nuf, qg, Dg, nug, ci):
    """per n: the SPARC side (three CIs + W3) as a boolean (80,80) mask, plus medians for the loss"""
    out = []
    for n in NS:
        mf, _ = _meds(qf, Df, nuf, n)
        mg, _ = _meds(qg, Dg, nug, n)
        ma, corr = _meds(qa, Da, nua, n)
        rms = np.sqrt(np.mean(corr ** 2, axis=0))
        ok = ((mf >= ci["faint"][0]) & (mf <= ci["faint"][1]) & (mg >= ci["gasrich"][0])
              & (mg <= ci["gasrich"][1]) & (ma >= ci["all"][0]) & (ma <= ci["all"][1]) & (rms <= W3))
        out.append((ok, mf, mg, ma, rms))
    return out


def scan105(qh, Dh, nuh, SM, full=True):
    nfeas, best, best105, brec = 0, None, -9.0, None
    for n, (ok2, mf, mg, ma, rms) in zip(NS, SM):
        m105, _ = _meds(qh, Dh, nuh, n)
        ok = ok2 & (m105 >= LINE105)
        nfeas += int(ok.sum())
        if not full:
            if nfeas:
                return dict(feasible=nfeas)
            continue
        loss = m105 ** 2 + mf ** 2 + mg ** 2 + ma ** 2
        i, j = np.unravel_index(np.argmin(loss), loss.shape)
        if best is None or loss[i, j] < best[0]:
            best = (float(loss[i, j]), float(Q1S[i]), float(Q2S[j]), n, float(m105[i, j]),
                    float(mf[i, j]), float(mg[i, j]), float(ma[i, j]), float(rms[i, j]))
        if ok2.any():
            m = np.where(ok2, m105, -9.0)
            i, j = np.unravel_index(np.argmax(m), m.shape)
            if m[i, j] > best105:
                best105 = float(m[i, j])
                brec = (float(Q1S[i]), float(Q2S[j]), n)
    return dict(feasible=nfeas, best_loss=best, best105=best105, best105_at=brec)


def arr(rows, key, foot):
    dk, nk = ("D", "nu") if foot == "canonical" else ("Dalt", "nualt")
    return (np.array([x[key] for x in rows], float), np.array([x[dk] for x in rows], float),
            np.array([x[nk] for x in rows], float))


def auc_hi(a, b):
    a, b = np.asarray(a), np.asarray(b)
    gt = (a[:, None] > b[None, :]).sum() + 0.5 * (a[:, None] == b[None, :]).sum()
    return float(1.0 - gt / (len(a) * len(b)))       # P(q_105 < q_faint)


def Sbp(q, q1, q2, n):
    qn = q ** n
    return qn / (q1 ** n + qn) * q2 ** n / (q2 ** n + qn)


def canon_q1(qh, Dh, nuh, q2=1e6, n=32):
    lo, hi = math.log(1e-4), math.log(100.0)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if float(np.median(Dh + np.log10(nuh / (1 + Sbp(qh, math.exp(mid), q2, n) * (nuh - 1))))) > 0:
            hi = mid
        else:
            lo = mid
    return math.exp(0.5 * (lo + hi))


def word(feas, f_R):
    if feas >= 1 and f_R >= 0.84:
        return "PASSES"
    if feas == 0 and f_R <= 0.16:
        return "FAILS"
    return "UNDECIDED"


# ------------------------------------------------------------------ main
def main():
    t0 = time.time()
    A, H = hud_rows()
    S, faint, gasr = sparc_rows()
    byname = {x["name"]: x for x in H}
    P("=" * 100)
    P("SMR1 -- G10c at each HUD's own Wang+2016 HI size-mass radius; 0.06 dex scatter per row; both footings")
    P("=" * 100)
    P("   n105 %d  SPARC %d  faint %d  gas-rich %d  W3 %.4f  line %.2f  %s"
      % (len(H), len(S), len(faint), len(gasr), W3, LINE105, "MUTANT" if MUT else ""))

    # radii and q per route
    for x in H:
        x["R_w16"] = x["RHI_w16"]
        x["R_cal"] = x["RHI"]
    # K5 / K6 convention checks on SPARC
    sp = [s for s in S if s["RHI"] > 0 and s["MHI"] > 0]
    lr = np.array([math.log10(0.5 * 10 ** (0.506 * math.log10(s["MHI"] * 1e9) - 3.293) / s["RHI"]) for s in sp])
    cS_all = np.array([s["R"] / s["RHI"] for s in sp])
    cS = float(np.median(cS_all))
    K5 = dict(n=len(sp), median_dex=float(np.median(lr)), rms_dex=float(np.std(lr)),
              mad_sigma_dex=float(1.4826 * np.median(np.abs(lr - np.median(lr)))))
    K6 = dict(n=len(sp), c_S=cS, p16=float(np.percentile(cS_all, 16)), p84=float(np.percentile(cS_all, 84)))
    P()
    P("K5  W16 on SPARC (same 1 Msun/pc^2 isophote): n %d, median log10(R_W16/RHI) %+.3f dex, rms %.3f, MAD-sigma %.3f"
      % (K5["n"], K5["median_dex"], K5["rms_dex"], K5["mad_sigma_dex"]))
    P("K6  SPARC grading radius / RHI: c_S median %.3f (16-84 %.3f-%.3f)" % (cS, K6["p16"], K6["p84"]))

    def set_route(rows, rkey, mult):
        for x in rows:
            Rout = mult * x[rkey] if rkey else 3.0 * x["rh"]
            x["Rout"] = Rout
            x["qr"] = x["q3"] * (3.0 * x["rh"] / Rout) ** 2

    ROUTES = [("K1 record 3 rh", None, 3.0), ("P  raw W16, 3 R_HI", "R_w16", 3.0),
              ("S1 calibrated, 3 R_HI", "R_cal", 3.0), ("L  like-for-like, c_S R_HI", "R_w16", cS)]
    NUM = dict(lane="SMR1", mutant=MUT, K5=K5, K6=K6, routes={}, footings={})

    # ------------- central scans, both footings
    SMs = {}
    for foot in ("canonical", "alt"):
        ci = cis(foot, S, faint, gasr)
        qa, Da, nua = arr(S, "q", foot)
        qf, Df, nuf = arr(faint, "q", foot)
        qg, Dg, nug = arr(gasr, "q", foot)
        SMs[foot] = (ci, sparc_mask(qa, Da, nua, qf, Df, nuf, qg, Dg, nug, ci))
        P()
        P("-- footing %s  CIs all %s faint %s gas %s" % (foot, tuple(round(v, 4) for v in ci["all"]),
                                                        tuple(round(v, 4) for v in ci["faint"]),
                                                        tuple(round(v, 4) for v in ci["gasrich"])))
        for lab, rkey, mult in ROUTES:
            if MUT and lab.startswith("P"):
                set_route(H, None, 3.0)
            else:
                set_route(H, rkey, mult)
            qh, Dh, nuh = arr(H, "qr", foot)
            r = scan105(qh, Dh, nuh, SMs[foot][1])
            r["auc"] = auc_hi(qh, [x["q"] for x in faint])
            r["k_med"] = float(np.median([x["Rout"] / x["rh"] for x in H]))
            r["q_med"] = float(np.median(qh))
            r["Rout_med"] = float(np.median([x["Rout"] for x in H]))
            b = r["best_loss"]
            P("   %-28s R_out med %6.2f kpc  k %6.2f  q_med %7.4f  AUC %.3f  feasible %5d  best105 %+.3f  "
              "bestloss 105 %+.3f faint %+.3f gas %+.3f all %+.3f rms %.4f"
              % (lab, r["Rout_med"], r["k_med"], r["q_med"], r["auc"], r["feasible"], r["best105"],
                 b[4], b[5], b[6], b[7], b[8]))
            NUM["routes"]["%s|%s" % (foot, lab)] = r

    # ------------- controls (canonical)
    c = NUM["routes"]
    k1 = c["canonical|K1 record 3 rh"]
    k2 = c["canonical|S1 calibrated, 3 R_HI"]
    k3 = c["canonical|P  raw W16, 3 R_HI"]
    cal = A["calibration"]
    ctrl = dict(
        K1=(k1["feasible"] == 0 and round(k1["best105"], 3) == -0.566 and round(k1["auc"], 3) == 0.714),
        K2=(k2["feasible"] == 3915 and round(k2["auc"], 3) == 1.000 and round(k2["best_loss"][8], 4) == 0.0266),
        K3=(MUT or k3["feasible"] == 3043),
        K4=(round(cal["median"], 3) == 0.869 and round(cal["scatter_dex"], 3) == 0.024))
    P()
    P("CONTROLS  K1 %s (feasible %d, best105 %+.4f, AUC %.4f)  K2 %s (feasible %d, AUC %.4f, rms %.5f)  "
      "K3 %s (feasible %d)  K4 %s (ratio %.4f, scatter %.4f)"
      % (ctrl["K1"], k1["feasible"], k1["best105"], k1["auc"], ctrl["K2"], k2["feasible"], k2["auc"],
         k2["best_loss"][8], ctrl["K3"], k3["feasible"], ctrl["K4"], cal["median"], cal["scatter_dex"]))
    NUM["controls"] = ctrl
    if not all(ctrl.values()):
        P("HARNESS BROKEN: a known-answer control failed -> NOT EVALUABLE")
        NUM["word"] = "NOT EVALUABLE"
        json.dump(NUM, open(os.path.join(HERE, "numbers%s.json" % SUF), "w"), indent=1, default=float)
        open(os.path.join(HERE, "smr1%s.out" % SUF), "w").write("\n".join(OUT) + "\n")
        sys.exit(2)

    # ------------- Monte Carlo, routes P, S1 and L, both footings
    for foot in ("canonical", "alt"):
        ci, SM = SMs[foot]
        FW = {}
        for lab, rkey, mult in ROUTES[1:]:
            if MUT and lab.startswith("P"):
                set_route(H, None, 3.0)
            else:
                set_route(H, rkey, mult)
            qh, Dh, nuh = arr(H, "qr", foot)
            sq = np.array([x["sq"] for x in H])
            # MC-R: radius scatter only, SPARC central; re-scan
            rng = np.random.default_rng(20261209)
            if MUT and lab.startswith("P"):
                pr = sum(1 for _ in range(NR) if scan105(qh, Dh, nuh, SM, full=False)["feasible"] > 0)
            else:
                pr = 0
                for _ in range(NR):
                    d = rng.normal(0, SIG_W16, len(qh))
                    pr += scan105(qh * 10 ** (-2 * d), Dh, nuh, SM, full=False)["feasible"] > 0
            f_R = pr / NR
            # MC-Q: + record q errors on both sides; SPARC re-masked per draw
            rng = np.random.default_rng(20261210)
            qa, Da, nua = arr(S, "q", foot)
            qf, Df, nuf = arr(faint, "q", foot)
            qg, Dg, nug = arr(gasr, "q", foot)
            sa = np.array([x["sq"] for x in S])
            idx = {x["name"]: i for i, x in enumerate(S)}
            fi = np.array([idx[x["name"]] for x in faint])
            gi = np.array([idx[x["name"]] for x in gasr])
            pq = 0
            for _ in range(NQ):
                d = 0.0 if (MUT and lab.startswith("P")) else rng.normal(0, SIG_W16, len(qh))
                qhd = qh * 10 ** (-2 * d + rng.normal(0, 1, len(qh)) * sq)
                qad = qa * 10 ** (rng.normal(0, 1, len(qa)) * sa)
                SMd = sparc_mask(qad, Da, nua, qad[fi], Df, nuf, qad[gi], Dg, nug, ci)
                pq += scan105(qhd, Dh, nuh, SMd, full=False)["feasible"] > 0
            f_Q = pq / NQ
            # MC-F: RHI_MEASURE-style fixed parameters (canonical q2=1e6, n=32, q1 bisected)
            q1 = canon_q1(qh, Dh, nuh)
            rng = np.random.default_rng(5)
            sqh = np.hypot(sq, 0.0 if (MUT and lab.startswith("P")) else 2 * SIG_W16)
            good = 0
            for _ in range(NF):
                a = qh * 10 ** (rng.normal(0, 1, len(qh)) * sqh)
                b = qf * 10 ** (rng.normal(0, 1, len(qf)) * sa[fi])
                g = qg * 10 ** (rng.normal(0, 1, len(qg)) * sa[gi])
                al = qa * 10 ** (rng.normal(0, 1, len(qa)) * sa)
                m = np.median(Dh + np.log10(nuh / (1 + Sbp(a, q1, 1e6, 32) * (nuh - 1))))
                mf = np.median(Df + np.log10(nuf / (1 + Sbp(b, q1, 1e6, 32) * (nuf - 1))))
                mg = np.median(Dg + np.log10(nug / (1 + Sbp(g, q1, 1e6, 32) * (nug - 1))))
                corr = np.log10(nua / (1 + Sbp(al, q1, 1e6, 32) * (nua - 1)))
                ma = np.median(Da + corr)
                r = np.sqrt(np.mean(corr ** 2))
                if (m >= LINE105 and ci["faint"][0] <= mf <= ci["faint"][1]
                        and ci["gasrich"][0] <= mg <= ci["gasrich"][1]
                        and ci["all"][0] <= ma <= ci["all"][1] and r <= W3):
                    good += 1
            f_F = good / NF
            feas = NUM["routes"]["%s|%s" % (foot, lab)]["feasible"]
            w = word(feas, f_R)
            tag = "ROBUST" if f_Q >= 0.5 else "FRAGILE"
            FW[lab] = dict(feasible=feas, f_R=f_R, pass_R=pr, f_Q=f_Q, pass_Q=pq, f_F=f_F, q1_canon=q1,
                           word=w, tag=tag)
            P("MC %-9s %-28s feasible %5d  f_R %.3f (%d/%d)  f_Q %.3f (%d/%d)  f_F %.3f  -> %s, %s   [%.0fs]"
              % (foot, lab, feas, f_R, pr, NR, f_Q, pq, NQ, f_F, w, tag, time.time() - t0))
        NUM["footings"][foot] = FW

    # ------------- the 8 resolved rows
    P()
    P("THE 8 RESOLVED HUDs (MP2019 VLA/WSRT; no per-object R_HI on disk -> range check)")
    R8 = {}
    set_route(H, "R_w16", 3.0)
    for nm in RESOLVED8:
        x = byname[nm]
        R8[nm] = dict(rh=x["rh"], logMHI=x["logMHI"], R_w16=x["R_w16"], R_cal=x["R_cal"],
                      in_range=bool(8.0 <= x["R_w16"] <= 18.0), kin=nm in KIN5)
        P("   %-11s rh %4.1f  logMHI %5.2f  R_HI,W16 %5.2f  R_HI,cal %5.2f kpc  %s  %s"
          % (nm, x["rh"], x["logMHI"], x["R_w16"], x["R_cal"], "kinematic" if nm in KIN5 else "excluded ",
             "in [8,18]" if R8[nm]["in_range"] else "outside [8,18]"))
    nin = sum(R8[n]["in_range"] for n in KIN5)
    agree = "AGREE" if nin == 5 else ("DISAGREE" if nin == 0 else "PARTIAL")
    P("   agreement (5 kinematic, range check): %d/5 inside 8-18 kpc -> %s" % (nin, agree))
    H8 = [byname[n] for n in RESOLVED8]
    H5 = [byname[n] for n in KIN5]
    R8res = {}
    for foot in ("canonical", "alt"):
        SM = SMs[foot][1]
        for lab, rows, Rfix in (("R8-a 8 rows, W16 3R_HI", H8, None), ("R8-b 5 kin, R_out 3x8 kpc", H5, 8.0),
                                ("R8-b 5 kin, R_out 3x18 kpc", H5, 18.0)):
            for x in rows:
                Rout = 3.0 * (Rfix if Rfix else x["R_w16"])
                x["qr"] = x["q3"] * (3.0 * x["rh"] / Rout) ** 2
            qh, Dh, nuh = arr(rows, "qr", foot)
            r = scan105(qh, Dh, nuh, SM)
            R8res["%s|%s" % (foot, lab)] = dict(feasible=r["feasible"], best105=r["best105"],
                                               median_D=float(np.median(Dh)), q_med=float(np.median(qh)))
            P("   %-9s %-28s n %d  q_med %7.4f  feasible %5d  best105 %+.3f"
              % (foot, lab, len(rows), float(np.median(qh)), r["feasible"], r["best105"]))
    NUM["resolved8"] = dict(rows=R8, agreement=agree, n_in_range=nin, grades=R8res)

    # ------------- words
    P()
    for foot in ("canonical", "alt"):
        fw = NUM["footings"][foot]["P  raw W16, 3 R_HI"]
        P("WORD %-9s (route P, raw W16 at 3 R_HI): G10c %s, %s  [feasible %d, f_R %.3f, f_Q %.3f, f_F %.3f]"
          % (foot, fw["word"], fw["tag"], fw["feasible"], fw["f_R"], fw["f_Q"], fw["f_F"]))
        fl = NUM["footings"][foot]["L  like-for-like, c_S R_HI"]
        P("     %-9s (route L, like-for-like c_S R_HI): %s, %s  [feasible %d, f_R %.3f]"
          % (foot, fl["word"], fl["tag"], fl["feasible"], fl["f_R"]))
    P("Information only. The record's G10c word is unchanged (Carl's decision). kappa = 1/2, 5.41 FITTED.")
    NUM["word"] = {f: NUM["footings"][f]["P  raw W16, 3 R_HI"]["word"] for f in ("canonical", "alt")}

    if not MUT:
        with open(os.path.join(HERE, "rows.csv"), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["AGC", "rh_kpc", "logMHI", "R_HI_w16_kpc", "R_HI_cal_kpc", "k_w16", "q_3rh",
                        "q_P", "q_L", "D_can", "D_alt", "resolved"])
            for x in H:
                w.writerow([x["name"], x["rh"], x["logMHI"], "%.3f" % x["R_w16"], "%.3f" % x["R_cal"],
                            "%.3f" % (3 * x["R_w16"] / x["rh"]), "%.5f" % x["q3"],
                            "%.5f" % (x["q3"] * (x["rh"] / x["R_w16"]) ** 2),
                            "%.5f" % (x["q3"] * (3 * x["rh"] / (cS * x["R_w16"])) ** 2),
                            "%.4f" % x["D"], "%.4f" % x["Dalt"], "yes" if x["name"] in RESOLVED8 else ""])
    json.dump(NUM, open(os.path.join(HERE, "numbers%s.json" % SUF), "w"), indent=1, default=float)
    open(os.path.join(HERE, "smr1%s.out" % SUF), "w").write("\n".join(OUT) + "\n")
    P("wrote numbers%s.json, smr1%s.out  [%.0fs]" % (SUF, SUF, time.time() - t0))
    if MUT:
        bites = all(NUM["footings"][f]["P  raw W16, 3 R_HI"]["word"] == "FAILS" for f in ("canonical", "alt"))
        P("MUTANT %s" % ("BITES (R_out = 3 rh: route P FAILS on both footings)" if bites else "DOES NOT BITE"))
        sys.exit(1 if bites else 0)


if __name__ == "__main__":
    main()
