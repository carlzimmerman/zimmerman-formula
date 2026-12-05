#!/usr/bin/env python3
"""DR4TS3 data run (criteria FROZEN_CRITERIA.md, b017deb89a, sections 3-6). Run ONCE, after the forecast is committed.
Per eccentricity law: the data's E, K, D_E and median shift against that law's reference, errors, twins TW-E / TW-D, the
frozen words, the summary line and the information grid. KA0's data part: the thermal E and K equal DR4TS2's.
  caffeinate -i nice -n 17 python3 -I -B ts3_data.py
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
X, PZ = Y.X, Y.PZ
lines = []
NBOOT, NHALF = 200, 100
SEED_BOOT, SEED_HALF = 20261206100, 20261206200
F = json.load(open(os.path.join(Y.HERE, "ts3_forecast.json")))
W = F["weights"]


def P(s=""):
    print(s, flush=True); lines.append(s)


def word(Td, sd, fam, B, Cn, k):
    mB, sB = fam[B][k]["mean"], fam[B][k]["sem"]
    mC, sC = fam[Cn][k]["mean"], fam[Cn][k]["sem"]
    if abs(mB - mC) / sd < 2:
        return "NO POWER (data error)", None, None
    zB = (Td - mB) / math.hypot(sd, sB)
    zC = (Td - mC) / math.hypot(sd, sC)
    if abs(zB) < 2 and abs(zC) >= 2:
        return "AS A BOOST PREDICTS", zB, zC
    if abs(zC) < 2 and abs(zB) >= 2:
        return "AS COMPANIONS PREDICT", zB, zC
    if abs(zB) < 2 and abs(zC) < 2:
        return "BETWEEN (within 2 sigma of both)", zB, zC
    tt = (Td - mC) / (mB - mC)
    if 0 <= tt <= 1:
        return "BETWEEN", zB, zC
    return ("BETWEEN (outside both, beyond the boost side)" if tt > 1 else "BETWEEN (outside both, beyond the companion side)"), zB, zC


def main():
    signal.signal(signal.SIGTERM, Y.on_sigterm)
    t0 = time.time()
    P("DR4TS3 DATA RUN (once). " + Y.HDR)
    P(f"free disk {Y.guard('data'):.1f} GB")
    vt, wide = {}, {}
    for t in Y.TAGS:
        sm = Y.load_sample(t)
        rw = sm["raw"]
        o = PZ.observe(rw["p1"], rw["p2"], rw["dE"], rw["dN"], rw["th"], rw["g1"], rw["g2"])
        vt[t] = np.asarray(o["vt"], float)
        wide[t] = sm["wide"]
        del sm, o
    res = {}
    for law in Y.LAW_ORDER:
        L_ = F["law"][law]
        fam, sf, gate, sep = L_["fam"], L_["sfore"], L_["gate"], L_["sep"]
        val, boot, sref, half = {}, {}, {}, {}
        for t in Y.TAGS:
            VR = Y.load_vt(law, t, "REF")
            ed = X.Edge(wide[t], VR)
            E, K, dm = ed.value(vt[t])
            val[t] = dict(E=E, K=K, dmed=dm)
            rng = np.random.default_rng([SEED_BOOT, Y.TAGS.index(t)])
            n = len(ed.ix)
            B = [ed.value(vt[t], rng.integers(0, n, n)) for _ in range(NBOOT)]
            boot[t] = dict(E=float(np.std([b[0] for b in B], ddof=1)), K=float(np.std([b[1] for b in B], ddof=1)),
                           dmed=float(np.std([b[2] for b in B], ddof=1)))
            vals = []
            for j in range(4):
                e2 = X.Edge(wide[t], VR[8 * j: 8 * j + 8])
                vals.append(e2.value(vt[t]))
            sref[t] = dict(E=float(np.std([v[0] for v in vals], ddof=1) / 2), K=float(np.std([v[1] for v in vals], ddof=1) / 2),
                           dmed=float(np.std([v[2] for v in vals], ddof=1) / 2))
            rh = np.random.default_rng([SEED_HALF, Y.TAGS.index(t)])
            wix = np.flatnonzero(wide[t])
            hh = []
            for j in range(NHALF):
                pm = rh.permutation(len(wix))
                m1 = np.zeros(len(vt[t]), bool); m1[wix[pm[: len(wix) // 2]]] = True
                m2 = np.zeros(len(vt[t]), bool); m2[wix[pm[len(wix) // 2:]]] = True
                a1, b1 = X.Edge(m1, VR).value(vt[t]), X.Edge(m2, VR).value(vt[t])
                hh.append((a1[0], b1[0], a1[1], b1[1]))
            half[t] = np.array(hh)
        # combined values and errors
        cv = {}
        for k in ("E", "K", "dmed"):
            sd = {t: math.hypot(boot[t][k], sref[t][k]) for t in Y.TAGS}
            cv[k] = dict(val=W[k]["U"] * val["U"][k] + W[k]["V"] * val["V"][k], sig=math.sqrt(sum((W[k][t] * sd[t]) ** 2 for t in Y.TAGS)),
                         sig_boot=math.sqrt(sum((W[k][t] * boot[t][k]) ** 2 for t in Y.TAGS)), U=val["U"][k], V=val["V"][k], sU=sd["U"], sV=sd["V"])
        sdU, sdV = math.hypot(boot["U"]["E"], sref["U"]["E"]), math.hypot(boot["V"]["E"], sref["V"]["E"])
        cv["DE"] = dict(val=val["U"]["E"] - val["V"]["E"], sig=math.hypot(sdU, sdV), sig_boot=math.hypot(boot["U"]["E"], boot["V"]["E"]))
        # twins
        tw = {}
        for k, i1, i2 in (("E", 0, 1), ("K", 2, 3)):
            v = W[k]["U"] * (half["U"][:, i1] - half["U"][:, i2]) + W[k]["V"] * (half["V"][:, i1] - half["V"][:, i2])
            r = v.std(ddof=1) / (2 * cv[k]["sig_boot"])
            tw[k] = dict(mean=float(v.mean()), se=float(v.std(ddof=1) / math.sqrt(len(v))), ratio=float(r))
        v = (half["U"][:, 0] - half["V"][:, 0]) - (half["U"][:, 1] - half["V"][:, 1])
        tw["DE"] = dict(mean=float(v.mean()), se=float(v.std(ddof=1) / math.sqrt(len(v))), ratio=float(v.std(ddof=1) / (2 * cv["DE"]["sig_boot"])))
        for k in tw:
            tw[k]["pass_"] = bool(abs(tw[k]["mean"]) <= 2.5 * tw[k]["se"] and 0.7 <= tw[k]["ratio"] <= 1.4)
        # words
        words = {}
        for k in Y.STATS:
            words[k] = {}
            for Bn in Y.READ_B:
                fr, zB, zC = word(cv[k]["val"], cv[k]["sig"], fam, Bn, "C", k)
                if sep[k][Bn]["C"] < 2:
                    fr = "NO POWER"
                info = {Cn: (word(cv[k]["val"], cv[k]["sig"], fam, Bn, Cn, k)[0] if sep[k][Bn][Cn] >= 2 else "NO POWER") for Cn in ("HI", "LO")}
                final = fr if (gate[k] and tw[k]["pass_"]) else "NO WORD (check failed)"
                words[k][Bn] = dict(word=final, frozen_rule=fr, zB=zB, zC=zC, sep=sep[k][Bn]["C"], HI=info["HI"], LO=info["LO"])
        # grid
        grid = {}
        for cell in Y.POPS + Y.READ_B:
            z = {}
            for k in ("dmed", "E", "K", "DE"):
                z[k] = (cv[k]["val"] - fam[cell][k]["mean"]) / math.hypot(cv[k]["sig"], fam[cell][k]["sem"])
            grid[cell] = dict(z=z, reproduces=bool(all(abs(x) < 2 for x in z.values())))
        res[law] = dict(val=val, boot=boot, sref=sref, comb=cv, twins=tw, words=words, grid=grid)
        P("")
        P(f"=== law {law} (alpha {Y.LAWS[law]}) ===")
        for k in ("E", "K", "DE", "dmed"):
            c = cv[k]
            P(f"  data {k:4s} {c['val']:+.4f} +- {c['sig']:.4f}" + (f"   U {c['U']:+.4f} +- {c['sU']:.4f}   V {c['V']:+.4f} +- {c['sV']:.4f}" if "U" in c else ""))
        P("  twins " + "; ".join(f"{k} mean {r['mean']:+.4f} +- {r['se']:.4f}, SD ratio {r['ratio']:.2f} {'PASS' if r['pass_'] else 'FAIL'}" for k, r in tw.items()))
        for k in Y.STATS:
            for Bn, r in words[k].items():
                zs = "" if r["zB"] is None else f" (z_B {r['zB']:+.2f}, z_C {r['zC']:+.2f})"
                P(f"  {k:2s} {Bn:5s} mu_B {fam[Bn][k]['mean']:+.4f}, mu_C {fam['C'][k]['mean']:+.4f}, sep {r['sep']:.2f}: {r['word']}{zs}"
                  + (f" [frozen rule alone: {r['frozen_rule']}]" if r["word"] != r["frozen_rule"] else "") + f"; HI: {r['HI']}; LO: {r['LO']}")
        P("  grid (z of median shift, E, K, D_E; reproduces iff all |z| < 2):")
        for cell, g in grid.items():
            P(f"    {cell:5s} " + "  ".join(f"{k} {g['z'][k]:+6.2f}" for k in ("dmed", "E", "K", "DE")) + f"   {'REPRODUCES' if g['reproduces'] else '-'}")
    # KA0 data part
    ts2 = json.load(open(os.path.join(Y.TS2, "ts2_data.json")))["comb"]
    d0 = max(abs(res["thermal"]["comb"]["E"]["val"] - ts2["E"]["val"]), abs(res["thermal"]["comb"]["K"]["val"] - ts2["K"]["val"]))
    ka0 = dict(maxdiff=d0, pass_=bool(d0 < 1e-4))
    P("")
    P(f"KA0 data part: thermal E, K vs DR4TS2's ({ts2['E']['val']:.4f}, {ts2['K']['val']:+.4f}): max |diff| {d0:.2e}: {'PASS' if ka0['pass_'] else 'FAIL'}")
    # summary line
    summ = {}
    for k in Y.STATS:
        diff = []
        for Bn in Y.READ_B:
            ws = {law: res[law]["words"][k][Bn]["word"] for law in Y.LAW_ORDER}
            if len(set(ws.values())) > 1:
                diff.append((Bn, ws))
        summ[k] = "ROBUST TO THE ECCENTRICITY LAW" if not diff else "DEPENDS ON THE ECCENTRICITY LAW"
        P(f"SUMMARY {k}: {summ[k]}" + ("" if not diff else " -- " + "; ".join(f"{Bn}: " + ", ".join(f"{l} = {w}" for l, w in ws.items()) for Bn, ws in diff)))
    overall = "ROBUST TO THE ECCENTRICITY LAW" if all(v.startswith("ROBUST") for v in summ.values()) else "DEPENDS ON THE ECCENTRICITY LAW"
    P(f"SUMMARY overall: {overall}")
    json.dump(dict(header=Y.HDR, res=res, ka0=ka0, summary=summ, overall=overall), open(os.path.join(Y.HERE, "ts3_data.json"), "w"), indent=1,
              default=lambda o: o.item() if hasattr(o, "item") else str(o))
    P(f"wall {time.time() - t0:.0f} s; max resident {Y.maxrss_gb():.2f} GB. " + Y.HDR)
    open(os.path.join(Y.HERE, "ts3_data.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
