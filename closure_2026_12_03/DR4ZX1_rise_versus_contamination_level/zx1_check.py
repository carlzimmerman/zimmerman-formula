#!/usr/bin/env python3
"""DR4ZX1 second path (criteria section 8): U + V's R0 at the central c, recomputed with separate code.

Own vtilde (SI constants here, from the catalogues' v_perp_kms, masses, separations), own ranks (scipy.stats.rankdata),
own quintiles (np.quantile edges), own medians, own Newton means from the sky arrays, own bootstrap (seed 4242, 200),
own pooling algebra, own c from DR4TR1's json.  Model medians per bin: DR4UX1's modmed_W (same extended thermal model).
Imports nothing from zx1_run.py or ASX1.  Pass: |Delta R0| < 0.002 and sigma_stat within 20 % of the main path.
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
  python3 -I -B zx1_check.py
"""
import csv, json, math, os
import numpy as np
from scipy.stats import rankdata
from astropy.table import Table

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
INP = os.path.join(ROOT, "_external_data", "dr4zx1_inputs")
G_SI, MSUN_KG, AU_M = 6.6743e-11, 1.98841e30, 1.495978707e11
E = np.array([0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0])
CAT = {"U": os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv"),
       "V": os.path.join(INP, "asx1_sample_V_copy.csv")}
ERR = {"U": (0.0063, 0.0090), "V": (0.0081, 0.0073)}


def main():
    mm = np.array(json.load(open(os.path.join(ROOT, "closure_2026_12_03/DR4UX1_union_rise_with_separation/ux1_results.json")))["modmed_W"])[:12]
    tr = json.load(open(os.path.join(ROOT, "closure_2026_12_03/DR4TR1_hidden_triples_forward_model/tr1_results.json")))["pops"]["C"]["rb"]
    cc = {}
    for i, t in enumerate("UV"):
        a, b = tr[2 * i]["mean"], tr[2 * i + 1]["mean"]
        wa, wb = ERR[t][0] ** -2, ERR[t][1] ** -2
        cc[t] = (b - a) / ((wa * a + wb * b) / (wa + wb))
    T = Table.read(os.path.join(INP, "asx1_t2b_asa.fits"))
    amap = {int(s): (float(x), float(y)) for s, x, y in zip(T["source_id"], T["astrometric_excess_noise"], T["ipd_gof_harmonic_amplitude"])}
    ys, vs = [], []
    out = []
    for t in "UV":
        rows = list(csv.DictReader(open(CAT[t])))
        s = np.array([float(r["sep_kAU"]) for r in rows])
        m = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in rows])
        vt = np.array([float(r["v_perp_kms"]) for r in rows]) * 1e3 / np.sqrt(G_SI * m * MSUN_KG / (s * 1e3 * AU_M))
        ru = np.array([float(r["ruwe_max"]) for r in rows])
        aen = np.array([max(amap[int(r["source_id1"])][0], amap[int(r["source_id2"])][0]) for r in rows])
        ipd = np.array([max(amap[int(r["source_id1"])][1], amap[int(r["source_id2"])][1]) for r in rows])
        b = np.digitize(s, E) - 1
        q = np.full(len(s), -1)
        for j in range(12):
            ix = np.where(b == j)[0]
            Q = sum((rankdata(x[ix]) - 1) / (len(ix) - 1) for x in (aen, ipd, ru)) / 3
            ed = np.quantile(Q, [0.2, 0.4, 0.6, 0.8])
            q[ix] = np.searchsorted(ed, Q, side="left")
        z = np.load(os.path.join(INP, f"asx1_skies_{t}.npz"))
        Ss, Sv = z["H0_s"].astype(float), z["H0_v"].astype(float)
        rng = np.random.default_rng(4242)
        for k in range(5):
            D = np.zeros(12); V = np.zeros(12)
            for j in range(12):
                x = vt[(q == k) & (b == j) & (vt < 6.0)]
                r = np.median(x) / mm[j] - 1
                bs = np.std([np.median(x[rng.integers(0, len(x), len(x))]) for _ in range(200)], ddof=1) / mm[j]
                nr = []
                for i in range(64):
                    bi = np.digitize(Ss[i], E) - 1
                    y = Sv[i][(q == k) & (bi == j) & (Sv[i] < 6.0)]
                    nr.append(np.median(y) / mm[j] - 1)
                D[j] = r - np.mean(nr); V[j] = bs ** 2 + np.var(nr, ddof=1) / 64
            w = 1 / V
            cl, wd = slice(0, 5), slice(5, 12)
            coefR = np.concatenate([-w[cl] / w[cl].sum(), w[wd] / w[wd].sum()])
            coefL = w / w.sum()
            a = coefR - cc[t] * coefL
            ys.append(float(a @ D)); vs.append(float(a ** 2 @ V))
            out.append(f"  {t} Q{k + 1}: L {coefL @ D:+.4f}, R {coefR @ D:+.4f}, y {a @ D:+.4f} +- {math.sqrt(a ** 2 @ V):.4f}")
    wy = 1 / np.array(vs)
    R0 = float(np.sum(wy * np.array(ys)) / wy.sum()); sR0 = float(1 / math.sqrt(wy.sum()))
    main_ = json.load(open(os.path.join(HERE, "zx1_results.json")))["primary"]
    ok = abs(R0 - main_["R0"]) < 0.002 and abs(sR0 / main_["stat"] - 1) < 0.2
    out.insert(0, f"DR4ZX1 second path: c_U {cc['U']:.3f}, c_V {cc['V']:.3f}")
    out.append(f"R0 second path {R0:+.4f} +- {sR0:.4f} (stat); main {main_['R0']:+.4f} +- {main_['stat']:.4f}; diff {R0 - main_['R0']:+.5f}, "
               f"error ratio {sR0 / main_['stat']:.3f} -> SECOND PATH {'PASS' if ok else 'FAIL'}")
    out.append("kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.")
    print("\n".join(out))
    open(os.path.join(HERE, "zx1_check.out"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
