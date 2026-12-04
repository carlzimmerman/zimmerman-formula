#!/usr/bin/env python3
"""DR4FA2 twins on mock skies only (criteria FROZEN_CRITERIA.md, d9e9e793fa, section 8).  No data Delta is formed: the
data's vtilde enters no statistic (only the catalogues' non-velocity columns, the conditioned skies and planted factors).
POST HOC, information only.  One run.
  caffeinate -i nice -n 17 python3 -I -B fa2_twins.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fa2_lib as L  # noqa: E402
sys.path.pop(0)

TW = list(range(10))
CAL = list(range(54, 64))
DELTA = 0.205
lines = []


def P(s=""):
    print(s, flush=True); lines.append(s)


def main():
    t0 = time.time()
    P("DR4FA2 twins (mock skies only; POST HOC, information only). " + L.HDR)
    S = L.setup(P)
    R0, cells, smp = S["R0"], S["cells"], S["smp"]
    VT = {t: R0[t]["VT"] for t in L.TAGS}
    SK = {t: R0[t]["SK"] for t in L.TAGS}
    M = {t: R0[t]["q"]["M"] for t in L.TAGS}
    m = {t: R0[t]["q"]["m"] for t in L.TAGS}
    d = {t: R0[t]["q"]["d"] for t in L.TAGS}
    RES = dict(criteria="d9e9e793fa", K1=S["k1"], K2=S["k2"])

    def D_of(vt, excl, tag, cc=None):
        cc = cells if cc is None else cc
        return L.dUV(cc["U"], vt["U"], VT["U"], cc["V"], vt["V"], VT["V"], 30, excl, excl, True, tag)

    # ---------------- T-N: Newton skies, plus the full overall rule with the checks a sky can run
    zmask = {}
    for t in L.TAGS:
        st = smp[t]["star"]
        zmask[t] = np.abs(st["parallax1"] - st["parallax2"]) / np.hypot(st["parallax_error1"], st["parallax_error2"]) < 1.5
    TN = []
    for k in TW:
        vt = {t: VT[t][k] for t in L.TAGS}
        r = D_of(vt, k, f"TN{k}")
        checks = {}
        for nm, msk in (("E1a", {t: smp[t]["R"] < 1e-3 for t in L.TAGS}), ("E1b", {t: smp[t]["R"] < 1e-4 for t in L.TAGS}),
                        ("E5", zmask)):
            cc = {t: np.where(msk[t], cells[t], -1) for t in L.TAGS}
            rx = D_of(vt, k, f"TN{k}{nm}", cc)
            kept = {t: int((S["wide"][t] & msk[t]).sum()) for t in L.TAGS}
            sd, _ = L.rand_sd(S, vt, VT, kept, excl=k)
            checks[nm] = dict(kind="E", label=nm, DX=rx["val"], sX=rx["sig"], base=r["val"], sd_rand=sd, gate=True)
        a, p = L.q4_pair(S, vt["U"], VT["U"], vt["V"], VT["V"], k, k, True, f"TN{k}")
        checks["Q4"] = dict(kind="APP", label="matched apparent m", DX=p["val"], sX=p["sig"], base=a["val"], gate=True)
        w, _ = L.overall_word(r["val"], r["sig"], {n: c for n, c in checks.items() if n != "Q4"} | {"Q4": checks["Q4"]},
                              dict(TN=True, TTP6=True, APP=True, PZ=True))
        TN.append(dict(sky=k, D=r["val"], sig=r["sig"], z=r["z"], ncell=r["ncell"], word=w))
        P(f"  T-N sky {k}: D_UV {r['val']:+.4f} +- {r['sig']:.4f} (z {r['z']:+.2f}, {r['ncell']} cells); overall rule: {w}")
    tn_z = sum(abs(x["z"]) < 2 for x in TN); tn_w = sum(not x["word"].startswith("NO WORD") for x in TN)
    tn_ok = tn_z >= 9 and tn_w <= 1
    P(f"T-N: |z| < 2 in {tn_z}/10 (need >= 9); a word other than NO WORD in {tn_w}/10 (need <= 1): {'PASS' if tn_ok else 'FAIL'}")
    sig_N = float(np.mean([x["sig"] for x in TN]))
    P(f"  Q1 precision on Newton skies: mean sigma(D_UV) {sig_N:.4f}; SD of D_UV over the 10 skies {np.std([x['D'] for x in TN], ddof=1):.4f}")
    RES["TN"] = dict(reads=TN, n_z=tn_z, n_word=tn_w, passed=tn_ok, mean_sigma=sig_N)

    # ---------------- T-TP6 per footing
    RES["TTP6"] = {}
    ttp_ok = True
    for foot in ("canonical", "alt"):
        diffs = []
        for k in CAL:
            vt0 = {t: VT[t][k] for t in L.TAGS}
            vt1 = {t: VT[t][k] * L.tp6_factor(M[t], SK[t][k], foot) for t in L.TAGS}
            diffs.append(D_of(vt1, k, f"TP6c{foot}{k}")["val"] - D_of(vt0, k, f"TP6c{foot}{k}")["val"])
        e = float(np.mean(diffs))
        reads = []
        for k in TW:
            vt1 = {t: VT[t][k] * L.tp6_factor(M[t], SK[t][k], foot) for t in L.TAGS}
            r = D_of(vt1, k, f"TP6{foot}{k}")
            reads.append(dict(sky=k, D=r["val"], sig=r["sig"], zr=(r["val"] - e) / r["sig"]))
        n = sum(abs(x["zr"]) < 2 for x in reads)
        ok = n >= 9
        ttp_ok &= ok
        P(f"T-TP6 {foot} (ginf {L.TP6_GINF[foot]}, a0 {L.A0[foot]:.3g}): e_TP6 = {e:+.4f} (SEM {np.std(diffs, ddof=1) / np.sqrt(len(diffs)):.4f}); "
          f"|D - e| / sigma < 2 in {n}/10 (need >= 9): {'PASS' if ok else 'FAIL'}; D: " + ", ".join(f"{x['D']:+.3f}" for x in reads))
        RES["TTP6"][foot] = dict(e=e, cal_diffs=diffs, reads=reads, n=n, passed=ok)

    # ---------------- T-APP
    def app_read(k, tag):
        vt1 = {t: VT[t][k] * L.app_factor(m[t]) for t in L.TAGS}
        a, p = L.q4_pair(S, vt1["U"], VT["U"], vt1["V"], VT["V"], k, k, True, tag)
        ok = a["z"] >= 2 and p["z"] < 2 and p["val"] <= a["val"] / 2
        return dict(sky=k, Dabs=a["val"], sabs=a["sig"], Dapp=p["val"], sapp=p["sig"], reads_app=bool(ok))
    ta = [app_read(k, f"TAPP{k}") for k in TW]
    tac = [app_read(k, f"TAPPc{k}") for k in CAL]
    n = sum(x["reads_app"] for x in ta); nc = sum(x["reads_app"] for x in tac)
    app_ok = n >= 8
    P(f"T-APP (beta {L.BETA_APP:.4f} per mag above G 13): reads 'carried by apparent faintness' in {n}/10 (need >= 8): "
      f"{'PASS' if app_ok else 'FAIL'}; power on calibration skies {nc}/10")
    for x in ta:
        P(f"    sky {x['sky']}: D_abs,sub {x['Dabs']:+.4f} +- {x['sabs']:.4f}; D_app {x['Dapp']:+.4f} +- {x['sapp']:.4f}")
    RES["TAPP"] = dict(reads=ta, cal=tac, n=n, n_cal=nc, passed=app_ok, beta=L.BETA_APP)

    # ---------------- T-PZ
    t1 = time.time()
    bs = sorted(set(L.GRID + [DELTA]))
    REFB = {}
    for b in bs:
        for t in L.TAGS:
            o, SKb, VTb, un, s = L.reference(smp[t], t, {"b": b})
            q = L.quantities(s, o)
            REFB[(t, b)] = dict(VT=VTb, cells=L.cells2(q["lg"], S["eg"], q["Mabs"], S["ea"], S["wide"][t]), un=un)
    P(f"  T-PZ references at {len(bs)} shifts built ({time.time() - t1:.0f} s)")
    TP = []
    for k in TW:
        raw = {}
        for t in L.TAGS:
            seed = L.SEED_TPZ + k + 10000 * L.SIDX[t]
            _, GLs = L.transformed2(smp[t], 1.0, DELTA, DELTA)
            oc, orw, _ = L.sky2(GLs, L.PZ.base_draws(GLs, seed), np.random.default_rng([seed, 77, 0]), 1.0, DELTA, DELTA,
                                *L.PZ.WIN[t], full=True)
            raw[t] = orw
        Ds, sDs = [], []
        for b in bs:
            vt = {}
            for t in L.TAGS:
                rw = raw[t]; g = smp[t]["raw"]
                vt[t] = L.PZ.observe(rw["p1"] + b, rw["p2"] + b, rw["dE"], rw["dN"], rw["th"], g["g1"], g["g2"])["vt"]
            r = L.dUV(REFB[("U", b)]["cells"], vt["U"], REFB[("U", b)]["VT"], REFB[("V", b)]["cells"], vt["V"], REFB[("V", b)]["VT"],
                      30, None, None, True, f"TPZ{k}_{b}")
            Ds.append(r["val"]); sDs.append(r["sig"])
        Ds, sDs = np.array(Ds), np.array(sDs)
        cr = crossing(np.array(bs), Ds, sDs)
        i0 = bs.index(0.0); idl = bs.index(DELTA)
        rec = cr["delta0"] is not None and abs(cr["delta0"] - DELTA) <= 2 * cr["sigma"] and abs(Ds[idl] / sDs[idl]) < 2
        TP.append(dict(sky=k, D=Ds.tolist(), sD=sDs.tolist(), cross=cr, z0=float(Ds[i0] / sDs[i0]), zdelta=float(Ds[idl] / sDs[idl]),
                       recovered=bool(rec)))
        P(f"  T-PZ twin {k}: D(0) {Ds[i0]:+.4f} (z {Ds[i0] / sDs[i0]:+.2f}); D(+{DELTA}) {Ds[idl]:+.4f} (z {Ds[idl] / sDs[idl]:+.2f}); crossing "
          + (f"{cr['delta0']:+.3f} +- {cr['sigma']:.3f}" if cr["delta0"] is not None else "none") + f"; recovered {rec}")
    n = sum(x["recovered"] for x in TP); pw = sum(x["z0"] >= 2 for x in TP)
    pz_ok = n >= 8
    P(f"T-PZ (planted +{DELTA} mas): recovered in {n}/10 (need >= 8): {'PASS' if pz_ok else 'FAIL'}; power (D(0)/sigma >= 2) {pw}/10")
    RES["TPZ"] = dict(shifts=bs, reads=TP, n=n, power=pw, passed=pz_ok)

    # ---------------- T-Q5
    def q5_read(k, kind):
        vt = {t: VT[t][k].copy() for t in L.TAGS}
        if kind == "step":
            vt["V"] = vt["V"] * L.STEP_F
        elif kind == "trend":
            vt = {t: vt[t] * (1 + L.TREND_K * d[t]) for t in L.TAGS}
        st = L.q5_stats(S, vt, VT, excl=k, tag=f"TQ5{kind}{k}")
        return L.q5_eval(st)
    Q5 = {}
    for kind in ("newton", "step", "trend"):
        Q5[kind] = [q5_read(k, kind) for k in TW]
    nN = sum(x["word"] == "NOT SEPARATED" for x in Q5["newton"])
    nS = sum(x["word"] == "STEP AT 250 PC" for x in Q5["step"])
    nT = sum(x["word"] != "STEP AT 250 PC" for x in Q5["trend"]); nTs = sum(x["word"] == "SMOOTH TREND" for x in Q5["trend"])
    q5_ok = nN >= 9 and nS >= 8 and nT >= 8
    P(f"T-Q5: Newton NOT SEPARATED {nN}/10 (need >= 9); step x {L.STEP_F} on V reads STEP {nS}/10 (need >= 8); trend "
      f"(1 + {L.TREND_K} d) reads not STEP {nT}/10 (need >= 8), SMOOTH TREND {nTs}/10 (power): {'PASS' if q5_ok else 'FAIL'}")
    for kind in Q5:
        for x in Q5[kind][:3]:
            P(f"    {kind}: d01 {x['d01'][0]:+.3f}+-{x['d01'][1]:.3f} d12 {x['d12'][0]:+.3f}+-{x['d12'][1]:.3f} d23 {x['d23'][0]:+.3f}+-{x['d23'][1]:.3f} "
              f"d03 {x['d03'][0]:+.3f}+-{x['d03'][1]:.3f} C {x['C'][0]:+.3f}+-{x['C'][1]:.3f} -> {x['word']}")
    RES["TQ5"] = dict(reads=Q5, nN=nN, nS=nS, nT=nT, nT_smooth=nTs, passed=q5_ok)

    RES["gates"] = dict(TN=tn_ok, TTP6=ttp_ok, APP=app_ok, PZ=pz_ok, Q5=q5_ok)
    P(f"\nGATES: T-N {tn_ok}, T-TP6 {ttp_ok}, T-APP {app_ok}, T-PZ {pz_ok}, T-Q5 {q5_ok}. wall {time.time() - t0:.0f} s. " + L.HDR)
    json.dump(RES, open(os.path.join(L.HERE, "fa2_twins.json"), "w"), indent=1, default=L.jdump)
    open(os.path.join(L.HERE, "fa2_twins.out"), "w").write("\n".join(lines) + "\n")


def crossing(bs, D, sD):
    cand = []
    for i in range(len(bs) - 1):
        if D[i] == 0:
            cand.append(bs[i])
        elif D[i] * D[i + 1] < 0:
            cand.append(bs[i] + (bs[i + 1] - bs[i]) * D[i] / (D[i] - D[i + 1]))
    if not cand:
        return dict(delta0=None, sigma=None)
    d0 = float(min(cand, key=abs))
    msk = np.abs(bs - d0) <= 0.1 + 1e-9
    if msk.sum() < 2:
        return dict(delta0=d0, sigma=np.inf)
    slope = np.polyfit(bs[msk], D[msk], 1)[0]
    return dict(delta0=d0, sigma=float(np.interp(d0, bs, sD) / abs(slope)), slope=float(slope), n_cross=len(cand))


if __name__ == "__main__":
    main()
