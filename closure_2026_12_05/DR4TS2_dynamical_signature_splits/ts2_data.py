#!/usr/bin/env python3
"""DR4TS2 data run (criteria FROZEN_CRITERIA.md, b49e8c18df, sections 2, 6, 7). Run ONCE, after the forecast is committed.
Every graded statistic on the data (U, V, combined with the forecast's fixed weights), bootstrap and reference errors, the
twins TW-S, TW-E, TW-A, and the frozen words against the forecast's readings.
  caffeinate -i nice -n 17 python3 -I -B ts2_data.py
POST HOC, information only. Registered Gaia DR4 wide-binary label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, signal, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ts2_lib as X  # noqa: E402
sys.path.pop(0)
L = X.L
lines = []
ALLK = X.GRADED + X.INFO
NBOOT, NSH, NHALF, NSHA = 200, 100, 100, 20
SEED_BOOT, SEED_TW = 20261205900, 20261205950


def P(s=""):
    print(s, flush=True); lines.append(s)


def word(Td, sd, B, Cn, fam, k):
    mB, sB = fam[B][k]["comb"]["mean"], fam[B][k]["comb"]["sem"]
    mC, sC = fam[Cn][k]["comb"]["mean"], fam[Cn][k]["comb"]["sem"]
    dmu = abs(mB - mC)
    if dmu / sd < 2:
        return "NO POWER (data error)", None, None
    zB = (Td - mB) / math.hypot(sd, sB)
    zC = (Td - mC) / math.hypot(sd, sC)
    if abs(zB) < 2 and abs(zC) >= 2:
        return "AS A BOOST PREDICTS", zB, zC
    if abs(zC) < 2 and abs(zB) >= 2:
        return "AS COMPANIONS PREDICT", zB, zC
    if abs(zB) < 2 and abs(zC) < 2:
        return "BETWEEN (within 2 sigma of both)", zB, zC
    t = (Td - mC) / (mB - mC)
    if 0 <= t <= 1:
        return "BETWEEN", zB, zC
    return ("BETWEEN (outside both, beyond the boost side)" if t > 1 else "BETWEEN (outside both, beyond the companion side)"), zB, zC


def main():
    signal.signal(signal.SIGTERM, X.on_sigterm)
    t0 = time.time()
    P("DR4TS2 DATA RUN (once). " + X.HDR)
    P(f"free disk {X.guard('data'):.1f} GB")
    F = json.load(open(os.path.join(X.HERE, "ts2_forecast.json")))
    wts, fam, gate, sep, sfore = F["weights"], F["fam"], F["gate"], F["sep"], F["sfore"]
    smp = L.load()
    data, boot, sref, tw = {}, {}, {}, {}
    for t in X.TAGS:
        o, _ = L.transformed2(smp[t])
        # non-velocity quantities exactly as load_samples forms them
        qq = L.quantities(smp[t], o)
        c = smp[t]["c"]
        R, Z = X.gal_RZ(c["l_gal"], c["b_gal"], o["dist"])
        s0 = c["sep_kAU"]
        Qt = dict(lg=qq["lg"], q=np.minimum(o["M1"], o["M2"]) / np.maximum(o["M1"], o["M2"]), absZ=np.abs(Z), R=R,
                  wide=(s0 >= 2.0) & (s0 < 30.0), close=(s0 >= 0.3) & (s0 < 2.0), pa=np.asarray(c["pa_deg"], float),
                  n=len(s0), l=np.asarray(c["l_gal"], float), b=np.asarray(c["b_gal"], float), d=o["dist"])
        vt = np.asarray(o["vt"], float)
        cp = X.cos_psi(np.asarray(o["dE"], float), np.asarray(o["dN"], float), Qt["pa"])
        VR, ER, NR = X.load_family(t, "REF")
        CR = X.cos_psi(ER, NR, Qt["pa"][None, :])
        objs = X.build_objs(Qt, VR, CR)
        data[t] = X.stats_all(objs, vt, cp)
        rng = np.random.default_rng([SEED_BOOT, X.TAGS.index(t)])
        B = [X.stats_all(objs, vt, cp, rng) for _ in range(NBOOT)]
        boot[t] = {k: float(np.std([b[k] for b in B], ddof=1)) for k in ALLK}
        sref[t] = X.ref_noise(Qt, VR, CR, vt, cp)
        P(f"[{t}] data computed; wide pairs {int(Qt['wide'].sum())}; A4 band pairs {data[t]['n_A4']}")
        # twins
        rt = np.random.default_rng([SEED_TW, X.TAGS.index(t)])
        tws = {k: [] for k in ("T1", "T3", "T5")}
        cw = X.cells_of(Qt, "wide")
        for k, test in (("T1", "S1"), ("T3", "S3"), ("T5", "S5")):
            lab0 = X.labels(Qt, test)
            for j in range(NSH):
                lab = lab0.copy()
                for cc in range(5):
                    ix = np.flatnonzero(cw == cc)
                    lab[ix] = lab0[ix][rt.permutation(len(ix))]
                tws[k].append(X.Split(cw, lab, VR).value(vt))
        halves = {"E": [], "K": []}
        wix = np.flatnonzero(Qt["wide"])
        for j in range(NHALF):
            pm = rt.permutation(len(wix))
            m1 = np.zeros(Qt["n"], bool); m1[wix[pm[: len(wix) // 2]]] = True
            m2 = np.zeros(Qt["n"], bool); m2[wix[pm[len(wix) // 2:]]] = True
            e1, k1, _ = X.Edge(m1, VR).value(vt)
            e2, k2, _ = X.Edge(m2, VR).value(vt)
            halves["E"].append(e1 - e2); halves["K"].append(k1 - k2)
        sha = []
        for j in range(NSHA):
            pa = Qt["pa"].copy()
            pm = rt.permutation(len(wix))
            pa[wix] = Qt["pa"][wix][pm]
            cps = X.cos_psi(np.asarray(o["dE"], float), np.asarray(o["dN"], float), pa)
            CRs = X.cos_psi(ER, NR, pa[None, :])
            sha.append(X.Angle(Qt["wide"], VR, CRs).value(vt, cps)["A4"])
        tw[t] = dict(split=tws, halves=halves, angle=sha)
        del o, VR, ER, NR, CR, objs
    # combine
    comb = {}
    for k in ALLK:
        w = wts[k]
        val = sum(w[t] * data[t][k] for t in X.TAGS)
        sd = {t: math.hypot(boot[t][k], sref[t][k]) for t in X.TAGS}
        sig = math.sqrt(sum((w[t] * sd[t]) ** 2 for t in X.TAGS))
        sb = math.sqrt(sum((w[t] * boot[t][k]) ** 2 for t in X.TAGS))
        comb[k] = dict(val=val, sig=sig, sig_boot=sb, U=data["U"][k], V=data["V"][k], sU=sd["U"], sV=sd["V"])
    # twin verdicts
    twv = {}
    for k in ("T1", "T3", "T5"):
        v = np.array([wts[k]["U"] * a + wts[k]["V"] * b for a, b in zip(tw["U"]["split"][k], tw["V"]["split"][k])])
        se = v.std(ddof=1) / math.sqrt(len(v))
        ratio = v.std(ddof=1) / comb[k]["sig_boot"]
        twv[k] = dict(mean=float(v.mean()), se=float(se), sd=float(v.std(ddof=1)), ratio=float(ratio),
                      pass_=bool(abs(v.mean()) <= 2.5 * se and 0.7 <= ratio <= 1.4))
    for k in ("E", "K"):
        v = np.array([wts[k]["U"] * a + wts[k]["V"] * b for a, b in zip(tw["U"]["halves"][k], tw["V"]["halves"][k])])
        se = v.std(ddof=1) / math.sqrt(len(v))
        ratio = v.std(ddof=1) / (2 * comb[k]["sig_boot"])
        twv[k] = dict(mean=float(v.mean()), se=float(se), sd=float(v.std(ddof=1)), ratio=float(ratio),
                      pass_=bool(abs(v.mean()) <= 2.5 * se and 0.7 <= ratio <= 1.4))
    v = np.array([wts["A4"]["U"] * a + wts["A4"]["V"] * b for a, b in zip(tw["U"]["angle"], tw["V"]["angle"])])
    se = v.std(ddof=1) / math.sqrt(len(v))
    twv["A4"] = dict(mean=float(v.mean()), se=float(se), sd=float(v.std(ddof=1)), pass_=bool(abs(v.mean()) <= 2.5 * se))
    # words
    words = {}
    for k in X.GRADED:
        words[k] = {}
        for Bn in X.READINGS[k]:
            frozen, zB, zC = word(comb[k]["val"], comb[k]["sig"], Bn, "C", fam, k)
            if not sep[k][Bn]["power"]:
                frozen = "NO POWER"
            info = {Cn: word(comb[k]["val"], comb[k]["sig"], Bn, Cn, fam, k)[0] if sep[k][Bn][Cn] >= 2 else "NO POWER" for Cn in ("HI", "LO")}
            final = frozen
            if not gate[k]:
                final = "NO WORD (check failed)"
            elif not twv[k]["pass_"]:
                final = "NO WORD (twin failed)"
            words[k][Bn] = dict(word=final, frozen_rule=frozen, zB=zB, zC=zC, sep_fore=sep[k][Bn]["C"], HI=info["HI"], LO=info["LO"],
                                muB=fam[Bn][k]["comb"]["mean"], muC=fam["C"][k]["comb"]["mean"])
    # print
    P("")
    P("DATA (combined with the forecast's fixed weights; U and V beside; errors = bootstrap (200) with the reference noise):")
    for k in ALLK:
        c = comb[k]
        P(f"  {k:8s} {c['val']:+.4f} +- {c['sig']:.4f}    U {c['U']:+.4f} +- {c['sU']:.4f}   V {c['V']:+.4f} +- {c['sV']:.4f}")
    P("")
    P("TWINS:")
    for k, r in twv.items():
        P(f"  {k}: mean {r['mean']:+.5f} +- {r['se']:.5f}, SD {r['sd']:.4f}" + (f", SD ratio {r['ratio']:.2f}" if "ratio" in r else "")
          + f": {'PASS' if r['pass_'] else 'FAIL'}")
    P("")
    P("WORDS (graded: reading B against companions C; HI / LO information):")
    for k in X.GRADED:
        for Bn, r in words[k].items():
            zs = "" if r["zB"] is None else f" (z_B {r['zB']:+.2f}, z_C {r['zC']:+.2f})"
            P(f"  {k:3s} {Bn:5s} data {comb[k]['val']:+.4f} +- {comb[k]['sig']:.4f}; mu_B {r['muB']:+.4f}, mu_C {r['muC']:+.4f}; "
              f"forecast sep {r['sep_fore']:.2f}: {r['word']}{zs}"
              + (f" [frozen rule alone: {r['frozen_rule']}]" if r['word'] != r['frozen_rule'] else "") + f"; HI: {r['HI']}; LO: {r['LO']}")
    out = dict(header=X.HDR, data=data, boot=boot, sref=sref, comb=comb, twins=twv, words=words)
    json.dump(out, open(os.path.join(X.HERE, "ts2_data.json"), "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    P(f"wall {time.time() - t0:.0f} s. " + X.HDR)
    open(os.path.join(X.HERE, "ts2_data.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
