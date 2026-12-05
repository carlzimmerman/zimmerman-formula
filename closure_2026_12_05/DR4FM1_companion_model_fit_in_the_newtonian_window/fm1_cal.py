#!/usr/bin/env python3
"""DR4FM1 mock-sky calibration of the whole chain (criteria section 10): E1, K0, C1-C7, N95, power.
Mock skies only; no data velocity.  Writes fm1_cal.json / fm1_cal.out.
POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import glob, json, math, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fm1_lib as F  # noqa: E402
import fm1_emu as M  # noqa: E402
import fm1_second as S2  # noqa: E402

TL = list(F.TEMPLATES)
TRUTH = dict(f=1.0, muP=5.03, gq=0.0, bbl=0.2, ms=0.958, zp=0.036, alpha=1.39, es=1.1, nd=0.01)


def main():
    t0 = time.time()
    lines = [F.HDR, "DR4FM1 mock-sky calibration (criteria section 10). Mock skies only.", ""]
    out = {"hdr": F.HDR}
    E = M.Emu()
    out["n_des"] = E.N; out["templates_loaded"] = list(E.dT)
    # E1
    REP, _ = M.load_stats("REP")
    rv = REP.var(0, ddof=1)
    ratio = E.resvar / rv
    out["E1"] = dict(median=float(np.median(ratio)), max=float(np.max(ratio)), argmax=int(np.argmax(ratio)),
                     n_rep=len(REP), ratio=ratio.tolist())
    out["E1"]["pass"] = bool(np.median(ratio) <= 1.25 and np.max(ratio) <= 2.0)
    lines.append(f"E1 emulator: DES residual var / REP var: median {np.median(ratio):.3f}, max {np.max(ratio):.3f} "
                 f"(stat {int(np.argmax(ratio))}); {'PASS' if out['E1']['pass'] else 'FAIL'}")
    # K0
    k0 = [json.loads(str(np.load(f)["meta"])) for f in sorted(glob.glob(os.path.join(F.WORK, "stats", "K0_*.npz")))]
    k0res = {}; k0ok = True
    if k0:
        keys = sorted({k[4:] for k in k0[0] if k.startswith("td1_")})
        for key in keys:
            a = np.array([d.get("td1_" + key, np.nan) for d in k0]); b = np.array([d.get("fm1_" + key, np.nan) for d in k0])
            m = np.isfinite(a) & np.isfinite(b)
            dlt = b[m].mean() - a[m].mean(); se = math.sqrt(a[m].var(ddof=1) / m.sum() + b[m].var(ddof=1) / m.sum())
            k0res[key] = (float(dlt), float(se))
            k0ok &= abs(dlt) < 2 * se
            lines.append(f"K0 {key}: fm1 - td1 median ln vt = {dlt:+.4f} +- {se:.4f}")
    else:
        k0ok = False
    out["K0"] = dict(res=k0res, n=len(k0), pass_=bool(k0ok))
    lines.append(f"K0 neutral copy vs td1_lib.sky_cx ({len(k0)} skies): {'PASS' if k0ok else 'FAIL'}")
    lines.append("")
    # chain on mocks
    fams = ["M0", "MHI", "MLO", "MMS", "MND"] + ["MP_" + T for T in TL]
    res = {}
    for fam in fams:
        SS, MM = M.load_stats(fam)
        res[fam] = []
        for i in range(len(SS)):
            c = M.chain(E, SS[i], TL)
            res[fam].append(c)
        lines.append(f"chain done on {fam}: {len(SS)} skies ({time.time() - t0:.0f}s)")
    out["chain"] = res
    # N95 from M0 (V2 counts)
    n2 = np.array([c["valid"]["n2"] for c in res["M0"]])
    N95 = int(np.ceil(np.quantile(n2, 0.95)))
    out["N95"] = N95

    def vpass(c):
        return c["valid"]["p"] >= 0.05 and c["valid"]["n2"] <= N95 and c["valid"]["zmax"] <= 4

    lines.append(f"N95 (95th percentile of the count of |z| > 2 over M0) = {N95}; M0 counts {n2.tolist()}")
    for fam in fams:
        pr = np.mean([vpass(c) for c in res[fam]])
        out.setdefault("vpass", {})[fam] = float(pr)
        lines.append(f"validation pass rate {fam}: {pr:.2f}  (V1 p median {np.median([c['valid']['p'] for c in res[fam]]):.3f})")
    out["C6"] = bool(out["vpass"]["M0"] >= 0.80)
    lines.append(f"C6 validation on M0 >= 80 %: {'PASS' if out['C6'] else 'FAIL'}")
    lines.append("")
    # C1-C5 per template
    tab = {}
    allpass = out["E1"]["pass"] and out["K0"]["pass_"] and out["C6"]
    lines.append("| template | family | mean A | sigma-bar | mean/sigma-bar | frac |z|>=2 | cover | line | pass |")
    lines.append("|---|---|---|---|---|---|---|---|---|")
    for T in TL:
        tab[T] = {}
        for fam, truth in [("M0", 0.0), ("MHI", 0.0), ("MLO", 0.0), ("MMS", 0.0), ("MND", 0.0), ("MP_" + T, 1.0)]:
            A = np.array([c["wide"]["A"][T]["A"] for c in res[fam]]); sA = np.array([c["wide"]["A"][T]["sA"] for c in res[fam]])
            sb = float(sA.mean()); mA = float(A.mean())
            fz = float(np.mean(np.abs(A / sA) >= 2)); cov = float(np.mean(np.abs(A - truth) <= sA))
            if fam == "M0":
                line = "C1"; ok = abs(mA) <= 0.5 * sb and np.sum(np.abs(A / sA) >= 2) <= 4 and 0.46 <= cov <= 0.90
            elif fam.startswith("MP_"):
                line = "C5"; ok = abs(mA - 1) <= 0.6 * sb and 0.38 <= cov <= 0.98
            else:
                line = {"MHI": "C2", "MLO": "C2", "MMS": "C3", "MND": "C4"}[fam]; ok = abs(mA - truth) <= 1.0 * sb
            tab[T][fam] = dict(meanA=mA, sbar=sb, frac2=fz, cover=cov, line=line, ok=bool(ok), medsA=float(np.median(sA)))
            allpass &= bool(ok)
            lines.append(f"| {T} | {fam} | {mA:+.3f} | {sb:.3f} | {(mA - truth) / sb:+.2f} | {fz:.2f} | {cov:.2f} | {line} | {'PASS' if ok else 'FAIL'} |")
    out["lines"] = tab
    # power
    lines.append("")
    out["power"] = {}
    for T in TL:
        p3 = 3 * tab[T]["M0"]["medsA"]
        out["power"][T] = p3
        lines.append(f"power {T}: smallest A separated from 0 at 3 sigma = {p3:.3f} (3 x median sigma_A on M0)")
    # nuisance recovery (information)
    lines.append("")
    for fam in ["M0", "MHI", "MLO", "MMS", "MND"]:
        th = np.array([[c["theta"][k] for k in F.PNAMES] for c in res[fam]])
        lines.append(f"theta-hat mean on {fam}: " + ", ".join(f"{k} {v:.3f}" for k, v in zip(F.PNAMES, th.mean(0))))
    lines.append("truth M0: " + ", ".join(f"{k} {TRUTH[k]}" for k in F.PNAMES) + "; MMS ms 1.04; MHI f 1.5, muP 4.6, gq -0.5; "
                 "MLO f 0.75, muP 5.4, gq +0.5; MND +0.04 (d/250) mas/yr")
    # C7 second implementation
    lines.append("")
    sec = S2.Second()
    out["C7"] = {}
    for T in TL:
        d = []; sb1 = []
        for fam in ("M0", "MP_" + T):
            SS, MM = M.load_stats(fam)
            for i in range(len(SS)):
                a2, s2 = sec.chain(SS[i], [T])[T]
                a1 = res[fam][i]["wide"]["A"][T]["A"]; s1 = res[fam][i]["wide"]["A"][T]["sA"]
                d.append(a1 - a2); sb1.append(s1)
        d = np.array(d); sb = float(np.mean(sb1))
        ok = abs(d.mean()) <= 0.1 * sb and d.std(ddof=1) <= 0.3 * sb
        out["C7"][T] = dict(mean=float(d.mean()), sd=float(d.std(ddof=1)), sbar=sb, n=len(d), ok=bool(ok))
        allpass &= bool(ok)
        lines.append(f"C7 {T}: mean(A1-A2) {d.mean():+.4f} ({d.mean() / sb:+.3f} sbar), SD {d.std(ddof=1):.4f} "
                     f"({d.std(ddof=1) / sb:.3f} sbar), n {len(d)}: {'PASS' if ok else 'FAIL'}")
    out["all_pass"] = bool(allpass)
    lines.append("")
    lines.append(f"ALL CALIBRATION LINES PASS: {allpass}")
    lines.append(f"wall {time.time() - t0:.0f}s, rss {F.rss_gb():.2f} GB")
    lines.append("kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
    open(os.path.join(F.HERE, "fm1_cal.json"), "w").write(M.jdump(out))
    open(os.path.join(F.HERE, "fm1_cal.out"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
