#!/usr/bin/env python3
"""NEON03 amendment A3 (POST HOC, decided after the main numbers; not graded): an order-of-magnitude reading of the
stress a K-coupled term puts into a decelerating skin, at the coefficient l_need of Part D.
Usage: nice -n 19 python3 -I -B neon03_A3_skin_posthoc.py neon03.json neon03_A3.json > neon03_A3.out
On a static face K = 0 and the term exerts no stress (KA-T). Where the clock stops, from the stream speed v_k to rest
over a length delta, |K_rr| ~ v_k / (c delta), and the term's stress is of order |Pi^rr| |K_rr| (L ~ Pi^ab K_ab), with
Pi^ab = dL/dK_ab at unit coefficient times l_need. Graded against nothing; compared with the edge tension W(R_k).
P is taken at its law-face value (it falls to 0 across the skin), so this is an upper estimate for that factor.
delta = 0.11 pc, ACT2's skin as quoted by OUT1 RESULT.md section 2 (a K-term would itself change the skin).
Written by Claude (Opus 5.5) on an idea proposed by Gemini's model "Neon". kappa = 1/2 and 5.41 FITTED."""
import os, sys, json
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
main = json.load(open(sys.argv[1]))
mp.mp.dps = 40
G = mp.mpf("6.6743e-11"); c = mp.mpf("299792458"); MSUN = mp.mpf("1.98892e30"); PCm = mp.mpf("3.0856775814913673e16")
Bpl = mp.mpf("0.3"); DELTA = mp.mpf("0.11") * PCm
FOOT = {"canonical": mp.mpf("9.3603e-11"), "alt": mp.mpf("1.1312e-10")}
rows = json.load(open(os.path.join(REPO, "closure_2026_11_28", "OUT1_outlet_in_the_action", "out1_numbers.json")))["rows"]
out = []
print("NEON03 A3 (POST HOC, not graded): skin stress of K-coupled terms at l_need, delta = 0.11 pc")
for row, cell in zip(rows, main["D"]):
    assert row["footing"] == cell["footing"] and row["k"] == cell["k"] and row["logMb"] == cell["logMb"]
    fo = row["footing"]; a0 = FOOT[fo]; M = mp.mpf(10)**mp.mpf(row["logMb"]) * MSUN
    rM = mp.sqrt(G * M / a0); Rk = mp.mpf(row["x_k"]) * rM
    Mb = lambda x: M * x**3 / (x * x + (Bpl * rM)**2)**mp.mpf(1.5)
    def gl(x):
        gN = G * Mb(x) / x**2; return (gN + mp.sqrt(gN * gN + 4 * gN * a0)) / 2
    Qph = lambda x: gl(x) * x * x / G - Mb(x)
    s = lambda x: G * Qph(x) / (a0 * x * x)
    rho = lambda x: mp.diff(Qph, x) / (4 * mp.pi * x * x)
    Pm = lambda x: a0 * s(x) / (4 * mp.pi * G)
    W = a0**2 * (-s(Rk) - mp.log(1 - s(Rk))) / (4 * mp.pi * G)
    vk = mp.mpf(row["v_k_kms"]) * 1000
    Krr = vk / (c * DELTA)
    # |Pi^rr| at unit coefficient (SI pressure per metre of coefficient), law face
    unit = {"K1": a0**2 * s(Rk)**2 / (4 * mp.pi * G), "K2": rho(Rk) * c**2, "K3": a0**2 * s(Rk)**2 / (4 * mp.pi * G),
            "K4": abs(mp.diff(Pm, Rk)) * c**2, "K5": a0 * s(Rk) * gl(Rk) / (4 * mp.pi * G),
            "K6": a0 * s(Rk) * gl(Rk) / (4 * mp.pi * G)}
    res = {}
    for k_, u in unit.items():
        l = mp.mpf(cell["terms"][k_]["l_need_pc"]) * PCm
        res[k_] = float(l * u * Krr / W)
    out.append(dict(footing=fo, k=row["k"], logMb=row["logMb"], sigma_skin_over_W=res))
    print(f"{fo[:5]} k{row['k']} {row['logMb']:>5} | " + " ".join(f"{k_} {v:.2g}" for k_, v in res.items()))
for fo in ("canonical", "alt"):
    cc = [x for x in out if x["footing"] == fo]
    print(f"  {fo:9s} " + "; ".join(f"{k_} {min(x['sigma_skin_over_W'][k_] for x in cc):.2g}-{max(x['sigma_skin_over_W'][k_] for x in cc):.2g}"
                                    for k_ in ("K1", "K2", "K3", "K4", "K5", "K6")))
json.dump(dict(lane="NEON03", amendment="A3 POST HOC", delta_pc=0.11, cells=out), open(sys.argv[2], "w"), indent=1)
