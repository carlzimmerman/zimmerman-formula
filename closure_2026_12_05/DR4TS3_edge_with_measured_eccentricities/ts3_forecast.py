#!/usr/bin/env python3
"""DR4TS3 forecast (criteria FROZEN_CRITERIA.md, b017deb89a, sections 2-4). Mock skies only; no data vtilde is read.
Per law: family means of E, K, D_E and the median shift (per sample and combined with DR4TS2's fixed weights), sigma_fore,
the known answers KA1-KA3 and the KA0 comparison with DR4TS2's forecast, and the separation of every boost reading from C.
  caffeinate -i nice -n 17 python3 -I -B ts3_forecast.py
POST HOC, information only. Registered Gaia DR4 wide-binary label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, signal, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ts3_lib as Y  # noqa: E402
sys.path.pop(0)
X = Y.X
lines = []
TS2F = json.load(open(os.path.join(Y.TS2, "ts2_forecast.json")))
W = {k: TS2F["weights"][k] for k in ("E", "K", "dmed")}
SQ2 = math.sqrt(2)


def P(s=""):
    print(s, flush=True); lines.append(s)


def edge_vals(ed, vt):
    E, K, dm = ed.value(vt)
    return dict(E=E, K=K, dmed=dm)


def comb(k, a, b):
    return W[k]["U"] * a + W[k]["V"] * b


def per_sky(per, k):
    """combined per-sky value of statistic k ('DE' = E_U - E_V) from per[t] = list of dicts."""
    n = min(len(per["U"]), len(per["V"]))
    if k == "DE":
        return np.array([per["U"][i]["E"] - per["V"][i]["E"] for i in range(n)])
    return np.array([comb(k, per["U"][i][k], per["V"][i][k]) for i in range(n)])


def ref_noise(wide, VR, vt):
    vals = [edge_vals(X.Edge(wide, VR[8 * j: 8 * j + 8]), vt) for j in range(4)]
    return {k: float(np.std([v[k] for v in vals], ddof=1) / 2) for k in ("E", "K", "dmed")}


def summ(v):
    return dict(mean=float(v.mean()), sd=float(v.std(ddof=1)), sem=float(v.std(ddof=1) / math.sqrt(len(v))), n=len(v))


def main():
    signal.signal(signal.SIGTERM, Y.on_sigterm)
    t0 = time.time()
    P("DR4TS3 forecast (mock skies only; no data vtilde). " + Y.HDR)
    P(f"free disk {Y.guard('forecast'):.1f} GB")
    wide = {t: Y.wide_mask(t) for t in Y.TAGS}
    out = {"weights": W, "laws": Y.LAWS, "law": {}}
    for law in Y.LAW_ORDER:
        per, sref = {}, {}
        for t in Y.TAGS:
            VR = Y.load_vt(law, t, "REF")
            ed = X.Edge(wide[t], VR)
            per[t] = {}
            for fam in Y.FAM_ORDER[1:]:
                VT = Y.load_vt(law, t, fam)
                per[t][fam] = [edge_vals(ed, VT[k]) for k in range(VT.shape[0])]
                if fam == "N":
                    sref[t] = ref_noise(wide[t], VR, VT[0])
        fam = {}
        for f in Y.FAM_ORDER[1:]:
            pf = {t: per[t][f] for t in Y.TAGS}
            fam[f] = {}
            for k in ("E", "K", "dmed", "DE"):
                v = per_sky(pf, k)
                d = summ(v)
                h = len(v) // 2
                d.update(half1=float(v[:h].mean()), half2=float(v[h:].mean()),
                         sem_half=float(math.hypot(v[:h].std(ddof=1) / math.sqrt(h), v[h:].std(ddof=1) / math.sqrt(len(v) - h))),
                         first12=float(v[:12].mean()))
                for t in Y.TAGS:
                    if k != "DE":
                        d[t] = float(np.mean([x[k] for x in per[t][f]]))
                fam[f][k] = d
        # sigma_fore
        sf = {}
        for k in ("E", "K", "dmed"):
            s = {t: math.hypot(np.std([x[k] for x in per[t]["N"]], ddof=1), sref[t][k]) for t in Y.TAGS}
            sf[k] = dict(U=s["U"], V=s["V"], comb=math.sqrt(sum((W[k][t] * s[t]) ** 2 for t in Y.TAGS)))
        sf["DE"] = dict(comb=math.hypot(fam["N"]["DE"]["sd"], math.hypot(sref["U"]["E"], sref["V"]["E"])))
        # known answers
        ka1 = {k: dict(mean=fam["N"][k]["mean"], sem=fam["N"][k]["sem"], null=(SQ2 if k == "E" else 0.0)) for k in ("E", "K", "DE")}
        for k in ka1:
            ka1[k]["pass_"] = bool(abs(ka1[k]["mean"] - ka1[k]["null"]) <= 2.5 * ka1[k]["sem"])
        k10 = fam["K10"]
        ka2 = dict(dmed=k10["dmed"]["mean"], E_over_sqrt2=k10["E"]["mean"] / SQ2, K=k10["K"]["mean"], DE=k10["DE"]["mean"], DE_sem=k10["DE"]["sem"])
        ka2["pass"] = dict(dmed=bool(abs(ka2["dmed"] - 0.10) < 0.01), E=bool(abs(ka2["E_over_sqrt2"] - 1.10) < 0.025),
                           K=bool(abs(ka2["K"]) < 0.03), DE=bool(abs(ka2["DE"]) <= 2.5 * ka2["DE_sem"]))
        ka3 = {}
        for f in ("BLc", "BLa"):
            e = fam[f]["E"]
            ka3[f] = dict(half1=e["half1"], half2=e["half2"], sem_half=e["sem_half"], agree=bool(abs(e["half1"] - e["half2"]) <= 2.5 * e["sem_half"]),
                          sign=bool(np.sign(e["mean"] - fam["N"]["E"]["mean"]) == np.sign(fam[f]["dmed"]["mean"] - fam["N"]["dmed"]["mean"])))
        ka3ok = all(r["agree"] and r["sign"] for r in ka3.values())
        gate = dict(E=bool(ka1["E"]["pass_"] and ka2["pass"]["dmed"] and ka2["pass"]["E"] and ka3ok),
                    K=bool(ka1["K"]["pass_"] and ka2["pass"]["K"]),
                    DE=bool(ka1["DE"]["pass_"] and ka2["pass"]["DE"] and ka3ok))
        sep = {k: {B: {Cn: abs(fam[B][k]["mean"] - fam[Cn][k]["mean"]) / sf[k]["comb"] for Cn in ("C", "HI", "LO")} for B in Y.READ_B}
               for k in Y.STATS}
        out["law"][law] = dict(alpha=Y.LAWS[law], fam=fam, sfore=sf, sref=sref, ka1=ka1, ka2=ka2, ka3=ka3, gate=gate, sep=sep)
        # print
        P("")
        P(f"=== law {law} (alpha {Y.LAWS[law]}) ===")
        P(f"  sigma_fore: E {sf['E']['comb']:.4f}  K {sf['K']['comb']:.4f}  D_E {sf['DE']['comb']:.4f}  dmed {sf['dmed']['comb']:.4f}")
        P("  family        E (U / V)                  K                  D_E                 median shift")
        for f in Y.FAM_ORDER[1:]:
            d = fam[f]
            P(f"  {f:5s} ({d['E']['n']:2d})  {d['E']['mean']:.4f} +- {d['E']['sem']:.4f} ({d['E']['U']:.4f} / {d['E']['V']:.4f})  "
              f"{d['K']['mean']:+.4f} +- {d['K']['sem']:.4f}  {d['DE']['mean']:+.4f} +- {d['DE']['sem']:.4f}  {d['dmed']['mean']:+.4f}")
        P("  KA1 " + "; ".join(f"{k} {v['mean']:+.4f} +- {v['sem']:.4f} vs {v['null']:.4f} {'PASS' if v['pass_'] else 'FAIL'}" for k, v in ka1.items()))
        P(f"  KA2 dmed {ka2['dmed']:+.4f}, E/sqrt2 {ka2['E_over_sqrt2']:.4f}, K {ka2['K']:+.4f}, D_E {ka2['DE']:+.4f} +- {ka2['DE_sem']:.4f}: {ka2['pass']}")
        P("  KA3 " + "; ".join(f"{f} halves {r['half1']:.4f} / {r['half2']:.4f} (SEM {r['sem_half']:.4f}) agree {r['agree']}, sign {r['sign']}" for f, r in ka3.items()))
        P(f"  gate {gate}")
        for k in Y.STATS:
            P(f"  separation {k:2s}: " + "; ".join(f"{B} {sep[k][B]['C']:.2f} (HI {sep[k][B]['HI']:.2f}, LO {sep[k][B]['LO']:.2f})" for B in Y.READ_B))
        if law == "thermal":
            ts2 = TS2F["fam"]
            P("  KA0 forecast part (thermal vs DR4TS2's forecast; BLc and K10 on their first 12 skies):")
            mx = 0.0
            for f in ("N", "C", "HI", "LO", "TP6c", "TP6a", "BLc", "BLa", "K10"):
                for k in ("E", "K"):
                    mine = fam[f][k]["first12"] if f in ("BLc", "K10") else fam[f][k]["mean"]
                    mx = max(mx, abs(mine - ts2[f][k]["comb"]["mean"]))
            out["ka0_forecast_maxdiff"] = mx
            P(f"    max |difference| of family means (E, K): {mx:.2e}")
    json.dump(out, open(os.path.join(Y.HERE, "ts3_forecast.json"), "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    P(f"wall {time.time() - t0:.0f} s; max resident {Y.maxrss_gb():.2f} GB. " + Y.HDR)
    open(os.path.join(Y.HERE, "ts3_forecast.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
