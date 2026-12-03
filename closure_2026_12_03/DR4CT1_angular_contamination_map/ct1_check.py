#!/usr/bin/env python3
"""DR4CT1 second path (FROZEN_CRITERIA.md section 8): recompute the P0 cells (sample x distance slice x s-bin) from the stored
per-pair data and the 64 stored Newton skies with this file's own loops, median and bootstrap stream, refit constant / theta /
s / d (quadratic) with numpy lstsq, compare cell by cell and D_ts with ct1_results.json; and the mutated-cell twin TM.
  caffeinate -i nice -n 17 python3 -I -B ct1_check.py <work dir>
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
No line here says data confirm, support or rule out a theory."""
import sys
sys.dont_write_bytecode = True
import json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
S_EDGES = [0.3, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0]
DSL = [0.0, 125.0, 190.0, 250.0, 310.0, 375.0, 440.0, 500.01]
VTCAP = 6.0


def main():
    work = sys.argv[1]
    z = np.load(os.path.join(work, "ct1_data.npz"))
    mm = z["modmed"]
    main_res = json.load(open(os.path.join(HERE, "ct1_results.json")))
    L = []
    P = lambda s_="": (print(s_, flush=True), L.append(s_))
    P("DR4CT1 second path: P0 cells and the decoupling test recomputed independently (POST HOC, information only).")
    rows, flags = [], []
    mine = {}
    for t in ("U", "V"):
        s, v, d, th = z[f"{t}_s"], z[f"{t}_v"], z[f"{t}_d"], z[f"{t}_th"]
        sk = np.load(os.path.join(work, f"ct1_skies_{t}.npz"))
        Ss, Vs = sk["s"].astype(float), sk["v"].astype(float)
        Rn = Ss.shape[0]
        ns, nd = len(S_EDGES) - 1, len(DSL) - 1
        Dm = np.full(nd * ns, np.nan); Sm = np.full(nd * ns, np.nan); Nm = np.zeros(nd * ns, int)
        rng = np.random.default_rng(99_000 + (t == "V"))
        for i in range(nd):
            ind = (d >= DSL[i]) & (d < DSL[i + 1])
            for j in range(ns):
                k = i * ns + j
                sel = ind & (s >= S_EDGES[j]) & (s < S_EDGES[j + 1]) & (v < VTCAP)
                x = v[sel] / mm[j]
                Nm[k] = len(x)
                if len(x) < 2:
                    continue
                rd = float(np.percentile(x, 50)) - 1
                bs = [np.percentile(x[rng.integers(0, len(x), len(x))], 50) for _ in range(200)]
                rm = []
                for q in range(Rn):
                    sq, vq = Ss[q], Vs[q]
                    selq = ind & (sq >= S_EDGES[j]) & (sq < S_EDGES[j + 1]) & (vq < VTCAP)
                    rm.append(np.percentile(vq[selq] / mm[j], 50) - 1 if selq.any() else np.nan)
                rm = np.array(rm)
                Dm[k] = rd - np.nanmean(rm)
                Sm[k] = math.sqrt(np.std(bs, ddof=1) ** 2 + np.nanvar(rm, ddof=1) / Rn)
                if len(x) >= 100:
                    rows.append((Dm[k], Sm[k], np.median(np.log10(s[sel])), np.median(np.log10(th[sel])), np.median(np.log10(d[sel]))))
        mine[t] = (Dm, Sm, Nm)
        tab = main_res["P0_table"][t]
        for k in range(len(Dm)):
            if Nm[k] >= 100:
                dd = abs(Dm[k] - tab["D"][k]) / tab["sigma"][k]
                if dd > 0.25 or Nm[k] != tab["n"][k]:
                    flags.append((t, k, dd))
    P(f"  cells compared (>= 100 pairs): {len(rows)}; cells disagreeing by > 0.25 sigma or in count: {len(flags)} {flags}")
    y = np.array([r[0] for r in rows]); sg = np.array([r[1] for r in rows])
    w = 1 / sg

    def chi(cols):
        X = np.column_stack(cols)
        b = np.linalg.lstsq(X * w[:, None], y * w, rcond=None)[0]
        return float(np.sum(((y - X @ b) * w) ** 2))
    one = np.ones(len(y))
    res = {"const": chi([one])}
    for nm, i in (("s", 2), ("theta", 3), ("d", 4)):
        x = np.array([r[i] for r in rows]); x = x - x.mean()
        res[nm] = chi([one, x, x * x])
    dts = res["s"] - res["theta"]
    dts_main = main_res["rule"]["Dts"]
    ok = (len(flags) == 0) and abs(dts - dts_main) <= 3 and np.sign(dts) == np.sign(dts_main)
    P(f"  chi2: constant {res['const']:.1f}, s {res['s']:.1f}, theta {res['theta']:.1f}, d {res['d']:.1f}")
    P(f"  D_ts second path {dts:+.2f} vs main {dts_main:+.2f}: {'PASS' if ok else 'FAIL'}")
    # TM: mutate the largest P0 cell of V in a copy of the main table by +5 sigma; the comparison must flag exactly it
    tab = main_res["P0_table"]["V"]
    kk = int(np.argmax(tab["n"]))
    mut = list(tab["D"]); mut[kk] += 5 * tab["sigma"][kk]
    Dm, Sm, Nm = mine["V"]
    fl = [k for k in range(len(Dm)) if Nm[k] >= 100 and abs(Dm[k] - mut[k]) / tab["sigma"][k] > 0.25]
    tm = fl == [kk]
    P(f"  TM: V cell {kk} shifted by +5 sigma; flagged {fl}: {'PASS' if tm else 'FAIL'}")
    json.dump(dict(chi2=res, Dts=dts, Dts_main=dts_main, flags=flags, passed=bool(ok), TM=dict(cell=kk, flagged=fl, passed=bool(tm))),
              open(os.path.join(HERE, "ct1_check.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "ct1_check.out"), "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
