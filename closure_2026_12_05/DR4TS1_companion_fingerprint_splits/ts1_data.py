#!/usr/bin/env python3
"""DR4TS1 data run (criteria FROZEN_CRITERIA.md, 2fed88a0a8; forecasts committed first as c3a1f1dc95).  One run.
K3, the data statistics of every test, bootstrap errors (B = 200), the data twins TW-S, and the frozen words against the
committed forecasts (ts1_forecast.json).
  caffeinate -i nice -n 17 python3 -I -B ts1_data.py
POST HOC, information only (earlier lanes saw these velocities). The registered Gaia DR4 wide-binary label stays UNDECIDED on
both footings whatever this reads. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ts1_lib as Y  # noqa: E402
sys.path.pop(0)
L = Y.L
PARTS = os.path.join(Y.WORK, "parts")
SX1 = os.path.join(Y.ROOT, "closure_2026_12_03/DR4SX1_rb_outside_2_30_kau/sx1_results.json")
TIDX = {"T1": 1, "T2": 2, "T4": 4, "T5": 5, "T7": 7, "T8": 8}
NBOOT = 200
lines = []


def P(s=""):
    print(s, flush=True); lines.append(s)


def part(t, fam, k):
    return np.load(os.path.join(PARTS, f"{t}_{fam}_{k:03d}.npz"))


def boot_split(vt, bi, A, B, ref, pool, seed, cache):
    gA = Y.group_stats(vt, bi, A, ref, cache); gB = Y.group_stats(vt, bi, B, ref, cache)
    rng = np.random.default_rng(seed)
    iA, iB = np.flatnonzero(A), np.flatnonzero(B)
    out, perbin = [], []
    for _ in range(NBOOT):
        jA = iA[rng.integers(0, len(iA), len(iA))]; jB = iB[rng.integers(0, len(iB), len(iB))]
        rA, nA = Y.rb_of(vt[jA], bi[jA], np.ones(len(jA), bool), ref.model.med)
        rB, nB = Y.rb_of(vt[jB], bi[jB], np.ones(len(jB), bool), ref.model.med)
        dA, dB = rA - gA["mu"], rB - gB["mu"]
        pa = Y.pooled(dA, gA["w"], pool, gA["n"]); pb = Y.pooled(dB, gB["w"], pool, gB["n"])
        out.append(pa - pb); perbin.append(dA - dB)
    perbin = np.array(perbin)
    return float(np.nanstd(out, ddof=1)), np.nanstd(perbin, 0, ddof=1), gA, gB


def boot_t4(vt, bi, win, ref, seed):
    R = Y.t4_ref(ref, win)
    rng = np.random.default_rng(seed)
    iw = np.flatnonzero(win)
    res = {"wide": [], "close": []}
    pb = []
    for _ in range(NBOOT):
        j = iw[rng.integers(0, len(iw), len(iw))]
        m = np.ones(len(j), bool)
        core, n = Y.rb_of(vt[j], bi[j], m, ref.model.med)
        tail = Y.tail_of(vt[j], bi[j], m, ref.model.q)
        S = (tail - R["muT"]) - (core - R["muC"])
        pb.append(S)
        for pool in res:
            res[pool].append(Y.pooled(S, 1 / R["sdS"] ** 2, pool, n))
    return {p: float(np.nanstd(v, ddof=1)) for p, v in res.items()}, np.nanstd(np.array(pb), 0, ddof=1)


def word(yd, sd, fam, key, tm, pw):
    sC, sT = fam["C"][key], fam[tm][key]
    zC = (yd - sC["mu"]) / math.hypot(sd, sC["sem"])
    zT = (yd - sT["mu"]) / math.hypot(sd, sT["sem"])
    if not pw:
        return "NO POWER", zC, zT
    if abs(zC) < 2 <= abs(zT):
        return "SPLIT AS COMPANIONS PREDICT", zC, zT
    if abs(zT) < 2 <= abs(zC):
        return "SPLIT AS A BOOST PREDICTS", zC, zT
    if abs(zC) < 2 and abs(zT) < 2:
        return "BETWEEN (within 2 sigma of both)", zC, zT
    # more than 2 sigma from both: which side
    side = "companion" if abs(yd - sC["mu"]) < abs(yd - sT["mu"]) else "boost"
    inside = (min(sC["mu"], sT["mu"]) <= yd <= max(sC["mu"], sT["mu"]))
    return (f"BETWEEN (more than 2 sigma from both, {'inside the bracket' if inside else 'outside the bracket'}, "
            f"on the {side} side)"), zC, zT


def main():
    dry = "--dry" in sys.argv          # code test: the data vtilde replaced by Newton sky N 0 (mock); official outputs not written
    t0 = time.time()
    P("DR4TS1 DATA RUN (one run). " + Y.HDR)
    P("Everything below is POST HOC and information only; earlier lanes saw these velocities.")
    FC = json.load(open(os.path.join(Y.HERE, "ts1_forecast.json")))
    smp = L.load()
    model = Y.Model()
    RES = {"keys": {}, "twins": {}, "words": {}, "info": {}}
    for t in ("U", "V"):
        sm = smp[t]
        o, _ = L.transformed2(sm)
        vt, sk = o["vt"], o["sk"]
        if dry:
            z = part(t, "N", 0); vt, sk = z["vt"], z["sk"]
            o = dict(o); o["dist"] = z["dist"]
        bi = Y.bin_index(sk)
        obs = dict(sk=sk, dist=o["dist"], g1=sm["raw"]["g1"], g2=sm["raw"]["g2"])
        pin = Y.pair_inputs(sm, t)
        VT = np.stack([part(t, "REF", k)["vt"] for k in range(64)]); SK = np.stack([part(t, "REF", k)["sk"] for k in range(64)])
        ref = Y.Ref(VT, SK, model)
        cache = {}
        if t == "U":
            sx = json.load(open(SX1))["measured"]["all"]["rb"][:Y.NB]
            r_all, _ = Y.rb_of(vt, bi, np.ones(len(vt), bool), model.med)
            k3 = float(np.max(np.abs(r_all - np.array(sx))))
            P(f"K3 data r_b of all U pairs in the 12 bins vs DR4SX1 sx1_results.json: max abs difference {k3:.2e} -> "
              f"{'PASS' if k3 < 1e-9 else 'FAIL'}")
            RES["K3"] = k3
            if k3 >= 1e-9 and not dry:
                raise SystemExit("K3 failed")
        st, M = Y.analyse(vt, sk, obs, pin, t, ref, cache=cache)
        fam = FC["families"][t]; pwr = FC["power"][t]; sepd = FC["sep"][t]
        # ---- split tests
        for test, pool in Y.SPLIT_TESTS[t]:
            key = f"{test}:{pool}"
            A, B, el = M[test]
            sb, sbin, gA, gB = boot_split(vt, bi, A, B, ref, pool, 20261205700 + TIDX[test], cache)
            s = st[key]
            sd = math.hypot(sb, s["mc"])
            # twins: label permuted among A u B (sizes kept)
            idx = np.flatnonzero(A | B); nA = int(A.sum())
            tw = []
            for seed in range(11, 31):
                rng = np.random.default_rng(seed)
                perm = rng.permutation(idx)
                A2 = np.zeros(len(vt), bool); B2 = np.zeros(len(vt), bool)
                A2[perm[:nA]] = True; B2[perm[nA:]] = True
                g2A = Y.group_stats(vt, bi, A2, ref); g2B = Y.group_stats(vt, bi, B2, ref)
                tw.append(Y.dd_of(g2A, g2B, pool)[0] / sd)
            RES["twins"][f"{t}:{key}"] = dict(z_seed11=float(tw[0]), frac_beyond2=float(np.mean(np.abs(tw) >= 2)), ok=bool(abs(tw[0]) < 2))
            RES["keys"][f"{t}:{key}"] = dict(Y=s["Y"], sigma=sd, sigma_boot=sb, mc=s["mc"], PA=s["PA"], PB=s["PB"], nA=s["nA"], nB=s["nB"],
                                             perbin=s["perbin"], perbin_sigma=sbin.tolist(),
                                             PA_err=None, PB_err=None)
        # ---- T4
        sbt, sbin4 = boot_t4(vt, bi, M["win"], ref, 20261205704)
        for pool in ("wide", "close"):
            key = f"T4:{pool}"
            s = st[key]
            sd = math.hypot(sbt[pool], s["mc"])
            RES["keys"][f"{t}:{key}"] = dict(Y=s["Y"], sigma=sd, sigma_boot=sbt[pool], mc=s["mc"], core=s["core"], tail=s["tail"],
                                             perbin=s["perbin"], perbin_sigma=sbin4.tolist())
        # ---- T8 A_G (information) and seeds 7-16
        for pool in ("wide", "close"):
            RES["info"][f"{t}:T8AG:{pool}"] = st[f"T8AG:{pool}"]["Y"]
        spread = []
        for seed in range(7, 17):
            A8, B8, _ = Y.match_groups(M["win"] & (np.abs(pin["b_gal"]) < 20), M["win"] & (np.abs(pin["b_gal"]) >= 40), sk, pin["dq"], seed)
            spread.append(Y.dd_of(Y.group_stats(vt, bi, A8, ref, cache), Y.group_stats(vt, bi, B8, ref, cache), "wide")[0])
        RES["info"][f"{t}:T8:wide:seeds7-16"] = spread
        if t == "U":
            # T2 sub-variants (information) and the kept-pair excesses
            for nm in ("T2nss", "T2dr3", "T2ipd"):
                A, B, _ = M[nm]
                for pool in ("close", "far5", "wide"):
                    g_A = Y.group_stats(vt, bi, A, ref, cache); g_B = Y.group_stats(vt, bi, B, ref, cache)
                    RES["info"][f"U:{nm}:{pool}"] = dict(DD=Y.dd_of(g_A, g_B, pool)[0], nA=int((A & Y.POOLmask(sk, pool)).sum()))
            for test in ("T2", "T5", "T7"):
                A, B, _ = M[test]
                for pool in ("close", "far5", "wide"):
                    g_B = Y.group_stats(vt, bi, B, ref, cache); g_A = Y.group_stats(vt, bi, A, ref, cache)
                    RES["info"][f"U:{test}:{pool}:kept_PB_PA"] = [Y.pooled(g_B["delta"], g_B["w"], pool, g_B["n"]),
                                                                  Y.pooled(g_A["delta"], g_A["w"], pool, g_A["n"])]
            g_all = Y.group_stats(vt, bi, M["win"], ref, cache)
            for pool in ("close", "wide", "far5"):
                RES["info"][f"U:all:{pool}"] = Y.pooled(g_all["delta"], g_all["w"], pool, g_all["n"])
            RES["info"]["U:T5:wide:nA_data"] = int((M["T5"][0] & Y.POOLmask(sk, "wide")).sum())
            RES["info"]["U:T5:hasS_missing_pairs"] = int((M["win"] & ~(np.isfinite(pin["S1"]) & np.isfinite(pin["S2"]))).sum())
        # ---- words
        order = Y.HEADLINE[t] + [(a, b) for a, b in Y.SPLIT_TESTS[t] if (a, b) not in Y.HEADLINE[t]] + [("T4", "close")]
        for test, pool in order:
            key = f"{test}:{pool}"
            if f"{t}:{key}" not in RES["keys"] or key not in fam["C"]:
                continue
            r = RES["keys"][f"{t}:{key}"]
            headline = (test, pool) in Y.HEADLINE[t]
            ka1 = FC["KA1"][t].get(key, {}).get("ok", True)
            ka2 = FC["KA2"].get(key, {}).get("ok", True) if t == "U" else True
            twok = RES["twins"].get(f"{t}:{key}", {}).get("ok", True)
            tw4ok = FC["TW4"].get(t, {}).get(key, {}).get("ok", True) if test == "T4" else True
            ws = {}
            for tm in Y.TEMPL:
                w, zC, zT = word(r["Y"], r["sigma"], fam, key, tm, pwr[key][tm])
                if not (ka1 and ka2 and twok and tw4ok):
                    w = "NO WORD (check failed)"
                ws[tm] = dict(word=w, zC=zC, zT=zT, sep=sepd[key][tm])
            RES["words"][f"{t}:{key}"] = dict(headline=headline, words=ws,
                                              muC=fam["C"][key]["mu"], muHI=fam["HI"][key]["mu"], muLO=fam["LO"][key]["mu"],
                                              muN=fam["N"][key]["mu"], muT={tm: fam[tm][key]["mu"] for tm in Y.TEMPL},
                                              muLEAK=fam["LEAK"][key]["mu"])
    # ---------------- print
    P("\n=== Data statistics and words (Y = DD = P(A) - P(B), or S4 for T4; sigma = bootstrap (B = 200) + REF Monte Carlo)")
    for k, w in RES["words"].items():
        r = RES["keys"][k]
        P(f"\n{k}{'  [HEADLINE]' if w['headline'] else '  [information]'}")
        if "PA" in r:
            P(f"  data DD = {r['Y']:+.4f} +- {r['sigma']:.4f}   (P(A) {r['PA']:+.4f}, n {r['nA']}; P(B) {r['PB']:+.4f}, n {r['nB']})")
        else:
            P(f"  data S4 = {r['Y']:+.4f} +- {r['sigma']:.4f}   (pooled core excess {r['core']:+.4f}, pooled tail excess {r['tail']:+.4f})")
        P(f"  forecasts: Newton {w['muN']:+.4f}; companions C {w['muC']:+.4f} (HI {w['muHI']:+.4f}, LO {w['muLO']:+.4f}); "
          + ", ".join(f"{tm} {w['muT'][tm]:+.4f}" for tm in Y.TEMPL) + f"; LEAK {w['muLEAK']:+.4f}")
        for tm, v in w["words"].items():
            P(f"    {tm}: sep {v['sep']:.2f}; z vs companions {v['zC']:+.2f}, z vs boost {v['zT']:+.2f} -> {v['word']}")
        if k in RES["twins"]:
            tw = RES["twins"][k]
            P(f"  twin TW-S (label shuffled, seed 11): {tw['z_seed11']:+.2f} sigma -> {'PASS' if tw['ok'] else 'FAIL'}; seeds 11-30 beyond 2 sigma: {tw['frac_beyond2']:.2f}")
        P("  per bin (A - B excess, or S4), 0.3 ... 30 kAU: " + " ".join(f"{x:+.3f}" if np.isfinite(x) else "nan" for x in r["perbin"]))
        P("  per-bin bootstrap sigma:                        " + " ".join(f"{x:.3f}" if np.isfinite(x) else "nan" for x in r["perbin_sigma"]))
    P("\n=== Information")
    for k, v in RES["info"].items():
        P(f"  {k}: {v}")
    # multiple comparisons over headline words with power
    nC = nT = ncmp = 0
    for k, w in RES["words"].items():
        if not w["headline"]:
            continue
        for tm, v in w["words"].items():
            if v["word"].startswith("NO POWER") or v["word"].startswith("NO WORD"):
                continue
            ncmp += 1
            nC += int(abs(v["zC"]) >= 2); nT += int(abs(v["zT"]) >= 2)
    RES["multiple"] = dict(n_comparisons=ncmp, n_beyond2_from_companions=nC, n_beyond2_from_boost=nT, chance_expected=0.0455 * ncmp)
    P(f"\nMultiple comparisons (headline words with power): {ncmp} comparisons per reading; more than 2 sigma from the companion "
      f"reading in {nC}, from the boost reading in {nT}; chance alone (4.55 % each, two-sided) would give about {0.0455 * ncmp:.1f} "
      f"per reading (the four templates of one test are strongly correlated, so the effective count is smaller).")
    P(f"\nwall {time.time() - t0:.0f} s. " + Y.HDR)
    tag = "_DRY_MOCK" if dry else ""
    dest = Y.WORK if dry else Y.HERE
    json.dump(RES, open(os.path.join(dest, f"ts1_data{tag}.json"), "w"), indent=1, default=float)
    open(os.path.join(dest, f"ts1_data{tag}.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
