#!/usr/bin/env python3
"""DR4BT1 aggregation: reads scratch bt1_raw.pkl (bt1_run.py); applies the frozen statistics, checks, twins and words
(FROZEN_CRITERIA.md); writes bt1_results.json / bt1_results.out here.
POST HOC, information only; statistical errors only; no registered label changes. kappa = 1/2 FITTED; footings never pooled.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, pickle
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SCR = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/bt1")
FOOT = ("canonical", "alt")
REG = {"canonical": (1.1375, 0.0475), "alt": (1.1575, 0.0487)}
LAD_MEAS = {"canonical": {"V1": 0.0825, "V3": 0.0018, "V3_single": -0.0325}, "alt": {"V1": 0.0600, "V3": 0.0053, "V3_single": -0.0300}}
BINS = ["2-3", "3-5", "5-7", "7-10", "10-15", "15-20", "20-30"]
R_BL = 16
OUT = []


def P(s=""):
    print(s); OUT.append(s)


def wls(D, E, A, Q):
    X = np.vstack([np.ones_like(A, float), A, Q]).T
    W = 1 / np.asarray(E) ** 2
    C = np.linalg.inv(X.T @ (X * W[:, None]))
    beta = C @ (X.T @ (W * np.asarray(D)))
    return float(beta[1]), float(beta[2]), float(math.sqrt(C[1, 1])), float(math.sqrt(C[2, 2]))


def main():
    raw = pickle.load(open(os.path.join(SCR, "bt1_raw.pkl"), "rb"))
    res, out = raw["res"], {}
    P("DR4BT1 -- acceleration or astrometric quality? POST HOC, INFORMATION ONLY; statistical errors only; no registered label changes;")
    P("kappa = 1/2 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing. Nothing here says the data confirm, support or rule out a theory.")
    m = raw["meta"]
    P(f"pairs {m['n']}; RUWE_max tercile edges {m['qe'][0]:.4f} {m['qe'][1]:.4f}; gN tercile edges {m['ge'][0]:.3e} {m['ge'][1]:.3e} m/s^2 "
      f"(= {m['ge'][0] / 9.36e-11:.2f} / {m['ge'][1] / 9.36e-11:.2f} a0 canonical, {m['ge'][0] / 1.13e-10:.2f} / {m['ge'][1] / 1.13e-10:.2f} a0 alt); "
      f"R = {m['R']} Newton + noise mocks; bare law + noise R = {R_BL}; companion template R = 16")
    # ---------------- checks
    hc = json.load(open(os.path.join(ROOT, "closure_2026_12_03/DR4HC1_hidden_companion_diagnostics/hc1_results.json")))["table"]["h2_t1"]
    t1 = raw["subs"]["t1"]["all"]
    d_t1 = t1["meas"] - t1["NN"]["w"]
    K3 = bool(round(t1["meas"], 4) == round(hc["meas"], 4) and round(t1["err"], 4) == round(hc["err"], 4) and abs(d_t1 - hc["delta"]) <= 0.002)
    K2b = all(v <= 1e-9 for v in raw["K2b"].values())
    checks = dict(K1=raw["K1"], K2a=raw["K2a"], K2b=K2b, K3=K3, K4=raw["K4"])
    P(f"Checks: K1 {raw['K1']}; K2 sub-sample estimator = full {raw['K2a']}, bare-law route = ARA5 M1_ArmA (max diff {raw['K2b']}) {K2b}; "
      f"K3 cleanest third {t1['meas']:+.4f} +- {t1['err']:.4f}, Delta {d_t1:+.4f} vs HC1 {hc['meas']:+.4f} +- {hc['err']:.4f}, {hc['delta']:+.4f}: {K3}; K4 {raw['K4']}")
    out["checks"] = checks
    # ---------------- B1
    bA, bQ, sA, sQ, chi2, cells = raw["B1"]
    E = np.array([math.hypot(c["err"], c["nn_mc"]) for c in cells]); A = np.array([c["a"] for c in cells]); Q = np.array([c["q"] for c in cells])
    D = np.array([c["meas"] - c["nn"] for c in cells])
    P("\n== B1: 3 x 3 cells (a = 0 highest gN ... 2 lowest gN; q = 0 lowest RUWE ... 2 highest). Weighted mean r_b over the kept s-bins.")
    P("   a q    n   measured +- err    N+noise   Delta (pull)     | bare law excess can / alt | law+noise - N+n can / alt | companion tmpl - N+n")
    B1t = []
    for i, c in enumerate(cells):
        cx = raw["cellx"][i]
        lw = {f: raw["law"][f]["cells"][i] for f in FOOT}
        bn = {f: cx["BLn"][f]["w"] - c["nn"] for f in FOOT}
        ct = cx["CT"]["w"] - c["nn"]
        B1t.append(dict(a=c["a"], q=c["q"], n=c["n"], meas=c["meas"], err=c["err"], nn=c["nn"], nn_mc=c["nn_mc"], delta=float(D[i]), sig=float(E[i]),
                        law=lw, law_noise=bn, companion=ct, bins=[None if not np.isfinite(x) else float(x) for x in c["rb"]]))
        P(f"   {c['a']} {c['q']} {c['n']:5d} {c['meas']:+.4f} +- {c['err']:.4f} {c['nn']:+.4f}  {D[i]:+.4f} ({D[i] / E[i]:+.2f}) | "
          f"{lw['canonical']:+.4f} / {lw['alt']:+.4f} | {bn['canonical']:+.4f} / {bn['alt']:+.4f} | {ct:+.4f}")
    slopes = dict(meas=dict(bA=bA, sA=sA, zA=bA / sA, bQ=bQ, sQ=sQ, zQ=bQ / sQ, chi2=chi2, dof=6))
    for f in FOOT:
        la = wls([raw["law"][f]["cells"][i] for i in range(9)], E, A, Q)
        ln = wls([B1t[i]["law_noise"][f] for i in range(9)], E, A, Q)
        slopes["law_" + f] = dict(bA=la[0], bQ=la[1], d_A=(la[0] - bA) / sA, d_Q=(la[1] - bQ) / sQ)
        slopes["law_noise_" + f] = dict(bA=ln[0], bQ=ln[1], d_A=(ln[0] - bA) / sA, d_Q=(ln[1] - bQ) / sQ)
    ct = wls([B1t[i]["companion"] for i in range(9)], E, A, Q)
    slopes["companion"] = dict(bA=ct[0], bQ=ct[1], d_A=(ct[0] - bA) / sA, d_Q=(ct[1] - bQ) / sQ)
    P(f"Fit Delta = c0 + b_A a + b_Q q (weights 1/err^2, chi2 {chi2:.2f} for 6 dof):")
    P(f"   measured: b_A {bA:+.4f} +- {sA:.4f} ({bA / sA:+.2f} sigma); b_Q {bQ:+.4f} +- {sQ:.4f} ({bQ / sQ:+.2f} sigma)")
    for k in ("law_canonical", "law_alt", "law_noise_canonical", "law_noise_alt", "companion"):
        s = slopes[k]
        P(f"   {k:20s} predicted b_A {s['bA']:+.4f} (measured is {-s['d_A']:+.2f} sigma from it); b_Q {s['bQ']:+.4f} (measured {-s['d_Q']:+.2f} sigma from it)")
    out["B1"] = dict(cells=B1t, slopes=slopes)
    # ---------------- B2 / B3
    P("\n== B2 / B3: thirds by RUWE_max (t1 cleanest, strict = t1 and not over-luminous by HC1's H1, t3 top)")
    out["B2B3"] = {}
    for k in ("t1", "strict", "t3", "all"):
        rows = raw["subs"][k]; r0 = rows["all"]
        dd = r0["meas"] - r0["NN"]["w"]; ee = math.hypot(r0["err"], r0["NN"]["w_mc"])
        o = dict(n=r0["n"], meas=r0["meas"], err=r0["err"], nn=r0["NN"]["w"], delta=dd, pull=dd / ee, bins=r0["rb"], bins_sig=r0["sg"],
                 bins_nn=r0["NN"]["bins"], foot={})
        P(f"[{k}] n {r0['n']}; weighted r_b {r0['meas']:+.4f} +- {r0['err']:.4f}; Newton + noise {r0['NN']['w']:+.4f}; Delta {dd:+.4f} = {dd / ee:+.2f} sigma")
        P("   bins measured  " + " ".join(f"{x:+.4f}" if x == x else "  nan  " for x in r0["rb"]))
        P("   bins +- err    " + " ".join(f"{x:.4f} " if x == x else "  nan  " for x in r0["sg"]))
        P("   bins N+noise   " + " ".join(f"{x:+.4f}" for x in r0["NN"]["bins"]))
        accr = []
        for t in range(3):
            ra = rows[f"acc{t}"]
            accr.append(dict(a=t, n=ra["n"], meas=ra["meas"], err=ra["err"], nn=ra["NN"]["w"], law={f: ra["law"][f]["w"] for f in FOOT},
                             law_noise={f: ra["BLn"][f]["w"] for f in FOOT}))
        P("   by acceleration tercile (a 0 high gN -> 2 low gN): " + "; ".join(
            f"a{x['a']} n {x['n']} {x['meas']:+.4f} +- {x['err']:.4f} (N+n {x['nn']:+.4f}; law excess {x['law']['canonical']:+.4f} / {x['law']['alt']:+.4f})" for x in accr))
        o["by_acc"] = accr
        for f in FOOT:
            g, sg, kap = raw["dgam"][f][k]
            gn = np.array([x["NN_g"][f][k][0] for x in res]); gl = np.array([x["BL_g"][f][k][0] for x in res if "BL_g" in x][:R_BL])
            gnm, gnmc = float(gn.mean()), float(gn.std(ddof=1) / math.sqrt(len(gn)))
            glm, glmc = float(gl.mean()), float(gl.std(ddof=1) / math.sqrt(len(gl)))
            greg, sreg = REG[f]
            nest = (g - greg) / math.sqrt(sg ** 2 - sreg ** 2) if sg > sreg else float("nan")
            lw = r0["law"][f]["w"]
            d_rb_law = (r0["meas"] - (r0["NN"]["w"] + lw)) / r0["err"]
            d_rb_ln = (r0["meas"] - r0["BLn"][f]["w"]) / math.hypot(r0["err"], r0["BLn"][f]["w_mc"])
            o["foot"][f] = dict(gamma=g, sig_fit=sg, kappa=kap, g_newton=gnm, g_newton_mc=gnmc, g_law=glm, g_law_mc=glmc,
                                z_newton=(g - gnm) / math.hypot(sg, gnmc), z_law=(g - glm) / math.hypot(sg, glmc),
                                z_pooled_nested=nest, z_pooled_sigfit=(g - greg) / sg, law_rb_w=lw, law_rb_bins=r0["law"][f]["bins"],
                                rb_z_law=d_rb_law, rb_z_law_noise=d_rb_ln, law_noise_rb_w=r0["BLn"][f]["w"])
            x = o["foot"][f]
            P(f"   [{f}] gamma {g:.4f} +- {sg:.4f}; Newton + noise {gnm:.4f}: {x['z_newton']:+.2f} sigma; bare law + noise {glm:.4f}: {x['z_law']:+.2f} sigma; "
              f"pooled {greg}: {nest:+.2f} sigma (nested) / {x['z_pooled_sigfit']:+.2f} (sigma_fit alone); r_b bare-law excess {lw:+.4f} -> measured is "
              f"{d_rb_law:+.2f} sigma from Newton+noise+law excess ({d_rb_ln:+.2f} from law + noise mocks {r0['BLn'][f]['w']:+.4f})")
            P("      bare-law predicted r_b bins " + " ".join(f"{v:+.4f}" for v in r0["law"][f]["bins"]))
        out["B2B3"][k] = o
    # ---------------- B4
    P("\n== B4: permutation nulls (500 each); measured slopes with the 16-realisation prediction")
    b16 = raw["B1_16"]
    nq = np.array(raw["perms"]["Q"]); na = np.array(raw["perms"]["A"])
    pQ = (1 + np.sum(nq[:, 1] >= b16[1])) / (len(nq) + 1); pA = (1 + np.sum(na[:, 0] >= b16[0])) / (len(na) + 1)
    out["B4"] = dict(bA16=b16[0], bQ16=b16[1], nullQ=dict(n=len(nq), bQ_mean=float(nq[:, 1].mean()), bQ_sd=float(nq[:, 1].std(ddof=1)), p=float(pQ),
                                                        bA_mean=float(nq[:, 0].mean()), bA_sd=float(nq[:, 0].std(ddof=1))),
                     nullA=dict(n=len(na), bA_mean=float(na[:, 0].mean()), bA_sd=float(na[:, 0].std(ddof=1)), p=float(pA),
                                bQ_mean=float(na[:, 1].mean()), bQ_sd=float(na[:, 1].std(ddof=1))))
    P(f"   null Q (R shuffled within acceleration terciles): measured b_Q {b16[1]:+.4f}; null {nq[:, 1].mean():+.4f} +- {nq[:, 1].std(ddof=1):.4f}; "
      f"one-sided p = {pQ:.4f} ({int(np.sum(nq[:, 1] >= b16[1]))} of {len(nq)} at or above)")
    P(f"   null A (gN shuffled within RUWE terciles): measured b_A {b16[0]:+.4f}; null {na[:, 0].mean():+.4f} +- {na[:, 0].std(ddof=1):.4f}; "
      f"one-sided p = {pA:.4f} ({int(np.sum(na[:, 0] >= b16[0]))} of {len(na)} at or above)")
    # ---------------- B5
    P("\n== B5: what RUWE_max tracks (Spearman) and the matched comparison")
    P("   " + "; ".join(f"{k} rho {v[0]:+.3f} (p {v[1]:.1e})" for k, v in raw["corr"].items()))
    dds = []
    for i, row in enumerate(raw["matched"]):
        b, t = row["bottom"], row["top"]
        dd = (t["meas"] - t["nn"]) - (b["meas"] - b["nn"]); se = math.hypot(t["err"], b["err"])
        dds.append((dd, se))
        if i == 0:
            P(f"   seed 7: n {b['n']} / {t['n']}; medians log10 gN/a0_can {b['med_log_gN']:.3f} / {t['med_log_gN']:.3f}, s {b['med_s']:.2f} / {t['med_s']:.2f} kAU, "
              f"Mt {b['med_Mt']:.3f} / {t['med_Mt']:.3f}; Delta bottom {b['meas'] - b['nn']:+.4f} +- {b['err']:.4f}, top {t['meas'] - t['nn']:+.4f} +- {t['err']:.4f}")
    P("   DD (top - bottom) seeds 7-16: " + " ".join(f"{d:+.3f}({d / s:+.1f}s)" for d, s in dds) + f"; mean {np.mean([d for d, _ in dds]):+.4f}, mean z {np.mean([d / s for d, s in dds]):+.2f}")
    out["B5"] = dict(corr=raw["corr"], matched=raw["matched"], DD=dds)
    # ---------------- B6
    P("\n== B6: the two ladder facts, predicted by each reading (R = 32 mock skies; shift = gamma(rung) - gamma(V0), mean +- realisation SD)")
    out["B6"] = {}
    for f in FOOT:
        g0n = np.array([x["NN_g"][f]["all"][0] for x in res[:32]])
        sh = {}
        sh["companion"] = dict(V1=np.array([x["B6c_V0"][f]["V1"][0] - x["B6c_V0"][f]["V0"][0] for x in res[:32]]),
                               V3=np.array([x["B6c_V3"][f]["V3"][0] - x["B6c_V0"][f]["V0"][0] for x in res[:32]]))
        sh["boost"] = dict(V1=np.array([x["BL_g"][f]["V1"][0] - x["BL_g"][f]["all"][0] for x in res[:32]]),
                           V3=np.array([x["B6b_V3"][f]["V3"][0] - x["BL_g"][f]["all"][0] for x in res[:32]]))
        sh["newton_noise"] = dict(V1=np.array([x["B6n_V0"][f]["V1"][0] for x in res[:32]]) - g0n,
                                  V3=np.array([x["B6n_V3"][f]["V3"][0] for x in res[:32]]) - g0n)
        dl = raw["dgam_lad"][f]
        own = dict(V1=dl["V1"][0] - dl["V0"][0], V3=dl["V3"][0] - dl["V0"][0])
        o = dict(measured=LAD_MEAS[f], own_fit_shifts=own, readings={})
        P(f"   [{f}] measured V1 {LAD_MEAS[f]['V1']:+.4f}, V3 seed mean {LAD_MEAS[f]['V3']:+.4f} (single seed {LAD_MEAS[f]['V3_single']:+.4f}); "
          f"this lane's fit path on the data: V1 {own['V1']:+.4f}, V3 {own['V3']:+.4f}")
        for rd, v in sh.items():
            rr = {}
            for rung in ("V1", "V3"):
                mu_, sd_ = float(v[rung].mean()), float(v[rung].std(ddof=1))
                z = (LAD_MEAS[f][rung] - mu_) / sd_
                rr[rung] = dict(mean=mu_, sd=sd_, z=z, reproduces=bool(abs(z) <= 2))
            o["readings"][rd] = rr
            P(f"      {rd:13s} V1 {rr['V1']['mean']:+.4f} +- {rr['V1']['sd']:.4f} (measured at {rr['V1']['z']:+.2f} SD)  V3 {rr['V3']['mean']:+.4f} +- {rr['V3']['sd']:.4f} "
              f"(measured at {rr['V3']['z']:+.2f} SD) -> reproduces both: {rr['V1']['reproduces'] and rr['V3']['reproduces']}")
        out["B6"][f] = o
    # ---------------- twins
    P("\n== Twins (single mocks, cells from the real R and gN)")
    tw = {}
    for k, v in raw["twin_fits"].items():
        zA, zQ = v[0] / v[2], v[1] / v[3]
        ok = {"T1": zA >= 2 and abs(zQ) < 2, "T2m": zQ >= 3 and abs(zA) < 2, "T2": zQ >= 2 and abs(zA) < 2}[k]
        tw[k] = dict(bA=v[0], sA=v[2], bQ=v[1], sQ=v[3], zA=zA, zQ=zQ, passed=bool(ok))
        P(f"   {k}: b_A {v[0]:+.4f} +- {v[2]:.4f} ({zA:+.2f}); b_Q {v[1]:+.4f} +- {v[3]:.4f} ({zQ:+.2f}) -> {'PASS' if ok else 'FAIL'}{' (information, does not gate)' if k == 'T2' else ''}")
    out["twins"] = tw
    # ---------------- words
    P("\n== Words (frozen rule, per footing)")
    words = {}
    zA, zQ = bA / sA, bQ / sQ
    pull_clean = out["B2B3"]["t1"]["pull"]
    gate = all(checks.values()) and tw["T1"]["passed"] and tw["T2m"]["passed"]
    for f in FOOT:
        dA = slopes["law_" + f]["d_A"]
        if zA >= 2 and abs(zQ) < 2 and pull_clean >= 2:
            w = "EXCESS FOLLOWS ACCELERATION"
        elif zQ >= 3 and zA < 2 and dA >= 2 and abs(pull_clean) < 2:
            w = "EXCESS FOLLOWS ASTROMETRIC QUALITY"
        elif zA >= 2 and zQ >= 2:
            w = "BOTH"
        else:
            w = "NO POWER"
        wf = w if gate else f"NO WORD (check / twin failed; the rule alone would give {w})"
        words[f] = dict(word=wf, rule_word=w, zA=zA, zQ=zQ, d_A=dA, cleanest_pull=pull_clean)
        P(f"   [{f}] {wf}: z_A {zA:+.2f}, z_Q {zQ:+.2f}, bare-law slope distance d_A {dA:+.2f}, cleanest-third r_b pull {pull_clean:+.2f}")
    out["words"] = words
    json.dump(out, open(os.path.join(HERE, "bt1_results.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "bt1_results.out"), "w").write("\n".join(OUT) + "\n")


if __name__ == "__main__":
    main()
