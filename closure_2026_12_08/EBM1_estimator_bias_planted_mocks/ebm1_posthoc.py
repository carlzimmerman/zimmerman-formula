#!/usr/bin/env python3
"""EBM1 post hoc readings (written after the graded numbers were seen; information only, no word).
P1: his gamma-equivalent with the zero point averaged over the two no-companion Newton seeds (N_fh00, K3).
P2: realised scatter of our estimator over the nine no-kick cells against its quoted sigma_fit.
P3: his real Tier 1 profile in the four widest bins against each planted truth's profile (chi2 over 4 bins).
python3 -I -B ebm1_posthoc.py > ebm1_posthoc.out"""
import json, math
m = json.load(open("ebm1_mocks.json")); w = json.load(open("ebm1.json")); mu = json.load(open("ebm1_MUTATE.json"))
C = m["cells"]; PL = {"canonical": ("B_can", 1.1375), "alt": ("B_alt", 1.1575)}
c0a, c0b = C["N_fh00"]["C_wide"], m["info"]["K3_seed2_N_fh00"]["C_wide"]
c0 = 0.5 * (c0a + c0b); e0 = C["N_fh00"]["C_wide_err"] / math.sqrt(2)
print(f"P1 zero point: seeds {c0a:.4f}, {c0b:.4f} -> {c0:.4f} +- {e0:.4f} (frozen: {c0a:.4f}, one seed)")
for f, (tb, pb) in PL.items():
    S = (C[tb + "_fh00"]["C_wide"] - c0) / (pb - 1)
    g = lambda c: 1 + (c - c0) / S
    err = lambda ce: math.sqrt(ce ** 2 + e0 ** 2) / S
    print(f"  {f}: S' {S:.4f}")
    for t in ("N", tb):
        print("   ", t, " ".join(f"{fh}:{g(C[f'{t}_fh{fh}']['C_wide']):.4f}+-{err(C[f'{t}_fh{fh}']['C_wide_err']):.4f}" for fh in ("10", "20", "30", "40")))
        k = mu["cells"][f"MUTATE_{t}_fh10"]; print(f"      kick off at 0.10: {g(k['C_wide']):.4f} +- {err(k['C_wide_err']):.4f}")
    r = m["I1_his_real_tier1"]; gr, er = g(r["C_wide"]), err(r["C_wide_err"])
    print(f"    his real Tier 1: {gr:.4f} +- {er:.4f}")
    for t, p in (("N", 1.0), (tb, pb)):
        gm, em = g(C[f"{t}_fh10"]["C_wide"]), err(C[f"{t}_fh10"]["C_wide_err"])
        print(f"      against truth {t} at f_h 0.10 ({gm:.4f}): {(gr - gm) / math.hypot(er, em):+.2f} sigma")
# P2
dev, sig = [], []
for f, (tb, pb) in PL.items():
    o = w["ours"]
    for nm, p in (("N_fh00", 1.0), ("K3_seed2_N_fh00", 1.0), ("I2_a300_fh00", 1.0), ("I3_ecc1p3_fh00", 1.0), (tb + "_fh00", pb)):
        dev.append(o[nm][f]["g"] - p); sig.append(o[nm][f]["s"])
    for t, p in (("N", 1.0), (tb, pb)):
        x = mu["cells"][f"MUTATE_{t}_fh10"]["ours"][f]; dev.append(x["g"] - p); sig.append(x["s"])
    n = len(dev); mean = sum(dev) / n; sd = math.sqrt(sum((d - mean) ** 2 for d in dev) / (n - 1))
    print(f"P2 {f}: {n} no-kick cells, mean deviation {mean:+.4f}, sd {sd:.4f}, mean quoted sigma_fit {sum(sig)/n:.4f}, ratio {sd/(sum(sig)/n):.2f}")
    dev, sig = [], []
# P3
real = [(r["C"], e) for r, e in zip(m["K0"]["rows"][6:], (0.0195, 0.0225, 0.0201, 0.0351))]
print("P3 real Tier 1 C in the four widest bins:", [x[0] for x in real], "errors (his table):", [x[1] for x in real])
for nm in ("N_fh00", "N_fh10", "N_fh20", "B_can_fh00", "B_can_fh10", "B_can_fh20", "B_alt_fh00", "B_alt_fh10", "B_alt_fh20"):
    b = C[nm]["bins"][6:]
    chi = sum(((rc - x["C"]) / math.hypot(re, x["C_err"])) ** 2 for (rc, re), x in zip(real, b))
    pulls = [round((rc - x["C"]) / math.hypot(re, x["C_err"]), 2) for (rc, re), x in zip(real, b)]
    print(f"  {nm:11s} mock C {[round(x['C'], 3) for x in b]}  chi2 {chi:5.1f} over 4 bins  pulls {pulls}")
# P4 (frozen zero point): the real pairs through each estimator against the mock cells, in sigma
print("P4 real pairs against mock cells, frozen zero point (sigma = difference / quadrature sum of both errors)")
for f, (tb, pb) in PL.items():
    hr, hs = w["footings"][f]["I1"]["his_g_real"], w["footings"][f]["I1"]["his_s_real"]
    orr, os_ = w["footings"][f]["I1"]["ours_on_D1"], w["footings"][f]["I1"]["ours_s_on_D1"]
    for t in ("N", tb):
        for fh in ("00", "10", "20"):
            c = w["footings"][f]["cells"][f"{t}_fh{fh}"] if f"{t}_fh{fh}" in w["footings"][f].get("cells", {}) else None
            o = w["ours"][f"{t}_fh{fh}"][f]
            hg = 1 + (C[f"{t}_fh{fh}"]["C_wide"] - C["N_fh00"]["C_wide"]) / ((C[tb + "_fh00"]["C_wide"] - C["N_fh00"]["C_wide"]) / (pb - 1))
            he = C[f"{t}_fh{fh}"]["C_wide_err"] / ((C[tb + "_fh00"]["C_wide"] - C["N_fh00"]["C_wide"]) / (pb - 1))
            print(f"  {f:9s} {t}_fh{fh}: his real {hr:.4f} vs mock {hg:.4f}+-{he:.4f}: {(hr - hg) / math.hypot(hs, he):+.2f} | ours real {orr:.4f} vs mock {o['g']:.4f}+-{o['s']:.4f}: {(orr - o['g']) / math.hypot(os_, o['s']):+.2f}")
