"""LAW2 rule 0: does any variable separate the lift-needing galaxies from SPARC at the measured radius?
Writes law2_rule0.json.  Usage: python3 -B law2_rule0.py.  Adopts nothing."""
import json, math, copy, itertools
import numpy as np
import law2_core as C

def auc(a, b):
    a = np.asarray(a); b = np.asarray(b); a = a[np.isfinite(a)]; b = b[np.isfinite(b)]
    if len(a) == 0 or len(b) == 0: return float("nan")
    allv = np.concatenate([a, b]); rk = allv.argsort().argsort() + 1.0
    # average ranks for ties
    _, inv, cnt = np.unique(allv, return_inverse=True, return_counts=True); sums = np.bincount(inv, rk); rk = (sums / cnt)[inv]
    return float((rk[:len(a)].sum() - len(a) * (len(a) + 1) / 2) / (len(a) * len(b)))

def vals(O, grp, f, a0):
    return np.array([f(o, a0) for o in O if o["group"] == grp], float)

def test(O, f, a0, jitter=True, seed=20261209):
    H, Fr, S, Ag, Co = (vals(O, g, f, a0) for g in ("HUD", "FRIDA", "SPARC", "AGC114905", "COMA"))
    lg = lambda x: np.log10(np.where(x > 0, x, np.nan)) if np.nanmin(np.where(np.isfinite(x), x, 1)) > 0 else x
    aH = auc(H, S); sgn = 1.0 if aH >= 0.5 else -1.0
    aHo = aH if sgn > 0 else 1 - aH; aF = auc(Fr, S); aFo = aF if sgn > 0 else 1 - aF
    # threshold maximising balanced accuracy HUD vs SPARC (lift side = sgn * v > sgn * t)
    cand = np.unique(np.concatenate([H[np.isfinite(H)], S[np.isfinite(S)]]))
    best = (-1, None)
    for t in cand:
        tpr = np.mean(sgn * H[np.isfinite(H)] >= sgn * t); fpr = np.mean(sgn * S[np.isfinite(S)] >= sgn * t)
        ba = 0.5 * (tpr + 1 - fpr)
        if ba > best[0]: best = (ba, t, tpr, fpr)
    _, t, tpr, fpr = best
    ag_lift = bool(np.isfinite(Ag[0]) and sgn * Ag[0] >= sgn * t)
    co_ok = bool(np.all(~np.isfinite(Co))) or bool(sgn * np.nanmedian(Co) < sgn * t)
    co_med = float(np.nanmedian(Co)) if np.any(np.isfinite(Co)) else float("nan")
    out = dict(AUC_HUD=aHo, AUC_FRIDA=aFo, sense="higher" if sgn > 0 else "lower", t_star=float(t), HUD_lift_frac=float(tpr),
               SPARC_leak_frac=float(fpr), AGC114905=float(Ag[0]), AGC_lift=ag_lift, COMA_median=co_med, COMA_sparc_side=co_ok,
               HUD_median=float(np.nanmedian(H)), FRIDA_median=float(np.nanmedian(Fr)), SPARC_median=float(np.nanmedian(S)),
               SPARC_p05_p95=[float(np.nanpercentile(S, 5)), float(np.nanpercentile(S, 95))])
    c1 = aHo >= 0.90 and aFo >= 0.90; c2 = tpr >= 0.70 and fpr <= 0.10
    if jitter and c1:
        rng = np.random.default_rng(seed); held = 0
        for _ in range(20):
            Oj = []
            for o in O:
                p = dict(o); fM, fR, fs, fg, fr = 10 ** rng.normal(0, 0.05, 5)
                p["Mb"] = o["Mb"] * fM; p["Ms"] = o["Ms"] * fs; p["Mgas"] = max(p["Mb"] - p["Ms"], 0.0) if o["Mgas"] > 0 else 0.0
                p["R"] = o["R"] * fR; p["rh"] = o["rh"] * fr; p["gbar"] = o["gbar"] * fM / fR ** 2; Oj.append(p)
            r = test(Oj, f, a0, jitter=False)
            held += (r["AUC_HUD"] >= 0.85 and r["AUC_FRIDA"] >= 0.85 and r["sense"] == out["sense"])
        out["R2_held"] = held; c5 = held >= 19
    else:
        out["R2_held"] = None; c5 = False
    out["conditions"] = dict(auc=c1, fractions=c2, agc=ag_lift, coma=co_ok, jitter=c5)
    out["word"] = "SEPARATES" if (c1 and c2 and ag_lift and co_ok and c5) else "FAILS SEPARATION"
    return out

def unit_dev(O, v, a0):
    if v in ("M1",): return 0.0
    dev = 0.0
    for u in ((10.0, 1.0, 1.0), (1.0, 10.0, 1.0), (1.0, 1.0, 10.0), (3.0, 0.3, 7.0)):
        for o in O[:40] + O[-40:]:
            x0 = C.var(o, v, a0); x1 = C.var(o, v, a0, units=u)
            if np.isfinite(x0) and x0 != 0: dev = max(dev, abs(x1 / x0 - 1))
    return dev

if __name__ == "__main__":
    O = C.build(); res = {}
    for foot in ("canonical", "alt"):
        a0 = C.A0[foot]; R = {}
        for v in C.VARS:
            r = test(O, lambda o, a, v=v: C.var(o, v, a), a0); r["units_dev"] = unit_dev(O, v, a0); r["name"] = C.VNAME[v]
            if r["units_dev"] > 1e-12 and r["word"] == "SEPARATES": r["word"] = "FAILS SEPARATION"
            R[v] = r
            print(f"[{foot}] {v} {C.VNAME[v]:28s} AUC HUD {r['AUC_HUD']:.3f} FRIDA {r['AUC_FRIDA']:.3f} ({r['sense']}); "
                  f"HUD lift {r['HUD_lift_frac']:.2f} SPARC leak {r['SPARC_leak_frac']:.2f}; AGC {r['AGC_lift']} Coma {r['COMA_sparc_side']} "
                  f"R2 {r['R2_held']} units {r['units_dev']:.1e} -> {r['word']}")
        # pairs: linear discriminant in logs (V1-V9), fitted on HUD vs SPARC
        pairs = {}
        for vi, vj in itertools.combinations([v for v in C.VARS if v != "M1"], 2):
            def X(o, a, vi=vi, vj=vj):
                return np.array([C.var(o, vi, a), C.var(o, vj, a)], float)
            def lx(x): return np.log10(np.clip(x, 1e-300, None))
            H = np.array([lx(X(o, a0)) for o in O if o["group"] == "HUD"]); S = np.array([lx(X(o, a0)) for o in O if o["group"] == "SPARC"])
            ok = lambda Z: Z[np.all(np.isfinite(Z), axis=1)]
            Hh, Ss = ok(H), ok(S)
            Sw = np.cov(Hh.T) + np.cov(Ss.T); w = np.linalg.solve(Sw + 1e-9 * np.eye(2), Hh.mean(0) - Ss.mean(0))
            f = lambda o, a, w=w: float(w @ lx(X(o, a)))
            r = test(O, f, a0); r["w"] = w.tolist(); pairs[f"{vi}x{vj}"] = r
        sep = {k: v for k, v in pairs.items() if v["word"] == "SEPARATES"}
        bestp = max(pairs.items(), key=lambda kv: (kv[1]["AUC_HUD"] + kv[1]["AUC_FRIDA"]))
        print(f"[{foot}] pairs: {len(pairs)} tested, SEPARATES {len(sep)}; best {bestp[0]} AUC HUD {bestp[1]['AUC_HUD']:.3f} FRIDA {bestp[1]['AUC_FRIDA']:.3f} "
              f"leak {bestp[1]['SPARC_leak_frac']:.2f} AGC {bestp[1]['AGC_lift']} Coma {bestp[1]['COMA_sparc_side']} -> {bestp[1]['word']}")
        # K1: planted separation (V1 + 2 dex on HUD, FRIDA, AGC) must pass; the same shuffled across L and S must fail
        def planted(o, a):
            x = C.var(o, "V1", a); return x * (100.0 if o.get("orig", o["group"]) in ("HUD", "FRIDA", "AGC114905") else 1.0)   # DEPARTURES D1
        k1p = test(O, planted, a0)
        rng = np.random.default_rng(7); LS = [o for o in O if o["group"] in ("HUD", "FRIDA", "AGC114905", "SPARC")]
        lab = np.array([o["group"] for o in LS]); perm = rng.permutation(len(LS)); Os = []
        for k, o in enumerate(LS): p = dict(o); p["orig"] = o["group"]; p["group"] = lab[perm[k]]; Os.append(p)
        Os += [o for o in O if o["group"] == "COMA"]
        k1s = test(Os, planted, a0)
        print(f"[{foot}] K1 planted: {k1p['word']} (must SEPARATE); shuffled: {k1s['word']} (must FAIL)")
        res[foot] = dict(single=R, pairs=pairs, n_pairs_separate=len(sep), best_pair=bestp[0],
                         K1=dict(planted=k1p["word"], shuffled=k1s["word"], PASS=k1p["word"] == "SEPARATES" and k1s["word"] == "FAILS SEPARATION"))
    json.dump(res, open("law2_rule0.json", "w"), indent=1, default=float)
