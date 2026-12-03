#!/usr/bin/env python3
"""DR4TR1 aggregation: model predictions per population from the part files, the fixed comparison list (criteria section 4),
corners (section 5), words (section 6), twins (section 7).
  python3 -I -B tr1_aggregate.py --scr DIR --stage corners|final
POST HOC, information only. kappa = 1/2 and 5.41 FITTED; footings never pooled (no a0 enters r_b; gamma-hat per footing);
adopts nothing. No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import argparse, glob, json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
FOOTS = ("canonical", "alt")
CLOSE, MID = list(range(0, 5)), list(range(5, 12))
ONE = ["F_lo", "F_hi", "P_lo", "P_hi", "Q_lo", "Q_hi", "E_lo", "E_hi"]
ITEMS = {"sf": ("F_lo", "F_hi"), "muP": ("P_lo", "P_hi"), "gq": ("Q_lo", "Q_hi"), "ecc": ("E_lo", "E_hi")}
VAL = {"F_lo": 0.75, "F_hi": 1.5, "P_lo": 4.6, "P_hi": 5.4, "Q_lo": -0.5, "Q_hi": 0.5, "E_lo": "u05", "E_hi": "thermal"}
POPS10 = ["C"] + ONE + ["HI", "LO"]
W_COMB = dict(close=(0.6235245457863217, 0.37647545421367834), mid=(0.39449268356664224, 0.6055073164333578),
              rise=(0.4948664897510911, 0.505133510248909))
# ---------------------------------------------------------------- data (criteria section 4)
DATA_RB = [("U close", 0.0377, 0.0063), ("U mid", 0.0545, 0.0090), ("V close", 0.0606, 0.0081), ("V mid", 0.1071, 0.0073),
           ("U clean close", 0.016, 0.013), ("U clean mid", 0.020, 0.014), ("U top close", 0.063, 0.008), ("U top mid", 0.116, 0.016),
           ("V clean close", 0.027, 0.015), ("V clean mid", 0.064, 0.010), ("V top close", 0.088, 0.011), ("V top mid", 0.227, 0.015)]
RB_KEY = [("U", "all", "close"), ("U", "all", "mid"), ("V", "all", "close"), ("V", "all", "mid"), ("U", "clean", "close"),
          ("U", "clean", "mid"), ("U", "top", "close"), ("U", "top", "mid"), ("V", "clean", "close"), ("V", "clean", "mid"),
          ("V", "top", "close"), ("V", "top", "mid")]
DATA_G = {"canonical": [("250 all", 0.131, 0.046), ("shell all", 0.066, 0.030), ("250 bright", -0.055, 0.062), ("250 middle", 0.269, 0.086),
                        ("250 faint", 0.141, 0.084), ("shell bright", 0.093, 0.051), ("shell middle", 0.164, 0.052), ("shell faint", -0.047, 0.047)],
          "alt": [("250 all", 0.145, 0.047), ("shell all", 0.061, 0.029), ("250 bright", -0.012, 0.071), ("250 middle", 0.283, 0.081),
                  ("250 faint", 0.093, 0.081), ("shell bright", 0.083, 0.054), ("shell middle", 0.186, 0.051), ("shell faint", -0.020, 0.051)]}
G_KEY = [("250", "full"), ("shell", "full"), ("250", "A_0"), ("250", "A_1"), ("250", "A_2"), ("shell", "A_0"), ("shell", "A_1"), ("shell", "A_2")]
DERIVED = dict(rise_U=(0.0168, 0.0110), rise_V=(0.0465, 0.0108), rise_comb=(0.0318, 0.0077), close_comb=(0.0463, 0.0049),
               mid_comb=(0.0863, 0.0056), mid_V_minus_U=(0.0526, 0.0116))
CHI2_ROWS = list(range(12)) + list(range(14, 20))


def weights():
    sx = json.load(open(os.path.join(ROOT, "closure_2026_12_03/DR4SX1_rb_outside_2_30_kau/sx1_results.json")))
    ux = json.load(open(os.path.join(ROOT, "closure_2026_12_03/DR4UX1_union_rise_with_separation/ux1_results.json")))
    sU = np.array(sx["words_data"]["sigma"], float)
    sV = np.array(ux["sigma_V"], float)
    W = {("U", "all"): sU, ("V", "all"): sV, ("V", "clean"): sV, ("V", "top"): sV}
    for sn in ("clean", "top"):
        W[("U", sn)] = np.array(sx["info_subsets"][sn]["sigma"], float)
    return W


def wpool(x, s, idx):
    x, s = np.asarray(x, float)[idx], np.asarray(s, float)[idx]
    ok = np.isfinite(x) & np.isfinite(s) & (s > 0)
    w = 1 / s[ok] ** 2
    return float(np.sum(x[ok] * w) / np.sum(w))


def ms(v):
    v = np.asarray(v, float); v = v[np.isfinite(v)]
    return dict(mean=float(v.mean()), sem=float(v.std(ddof=1) / math.sqrt(len(v))), sd=float(v.std(ddof=1)), n=int(len(v)))


def load_rb(scr):
    P = {}
    for s in ("U", "V"):
        for f in sorted(glob.glob(os.path.join(scr, f"rb_{s}_k*.json"))):
            P.setdefault(s, []).append(json.load(open(f)))
    return P


def load_g(scr):
    return [json.load(open(f)) for f in sorted(glob.glob(os.path.join(scr, "gam_k*.json")))]


def rb_pred(P, W, pop):
    """per realisation: the 12 pooled r_b rows plus derived quantities (population minus reference; reference H0 for 'all',
    TW0 for the RUWE subsets, D-TR1-01)."""
    out = []
    by_k = {}
    for s in ("U", "V"):
        for d in P.get(s, []):
            if pop in d and "H0" in d and "TW0" in d:
                by_k.setdefault(id(d), None)
    ks = {s: [d for d in P.get(s, []) if pop in d and "H0" in d and "TW0" in d] for s in ("U", "V")}
    n = min(len(ks["U"]), len(ks["V"]))
    for i in range(n):
        row = {}
        for s in ("U", "V"):
            d = ks[s][i]
            for sn in ("all", "clean", "top"):
                ref = d["H0"]["rb"][sn] if sn == "all" else d["TW0"]["rb"][sn]
                x = np.array(d[pop]["rb"][sn], float) - np.array(ref, float)
                for pn, idx in (("close", CLOSE), ("mid", MID)):
                    row[(s, sn, pn)] = wpool(x, W[(s, sn)], idx)
        vals = [row[k] for k in RB_KEY]
        der = dict(rise_U=row[("U", "all", "mid")] - row[("U", "all", "close")], rise_V=row[("V", "all", "mid")] - row[("V", "all", "close")])
        der["rise_comb"] = W_COMB["rise"][0] * der["rise_U"] + W_COMB["rise"][1] * der["rise_V"]
        der["close_comb"] = W_COMB["close"][0] * row[("U", "all", "close")] + W_COMB["close"][1] * row[("V", "all", "close")]
        der["mid_comb"] = W_COMB["mid"][0] * row[("U", "all", "mid")] + W_COMB["mid"][1] * row[("V", "all", "mid")]
        der["mid_V_minus_U"] = row[("V", "all", "mid")] - row[("U", "all", "mid")]
        out.append((vals, der))
    return out


def g_pred(Gp, pop):
    out = {f: [] for f in FOOTS}
    for d in Gp:
        if not all(pop in d[s] and "H0" in d[s] for s in ("250", "shell")):
            continue
        for f in FOOTS:
            out[f].append([d[s][pop]["g"][g][f] - d[s]["H0"]["g"][g][f] for s, g in G_KEY])
    return {f: np.array(v, float) for f, v in out.items()}


def summarise(P, Gp, W, pop):
    rp = rb_pred(P, W, pop)
    if not rp:
        return None
    R = np.array([v for v, _ in rp])
    res = dict(R_rb=len(rp), rb=[ms(R[:, j]) for j in range(12)], derived={k: ms([d[k] for _, d in rp]) for k in rp[0][1]})
    gp = g_pred(Gp, pop)
    res["R_g"] = int(len(gp["canonical"]))
    res["g"] = {f: [ms(gp[f][:, j]) for j in range(8)] if len(gp[f]) > 1 else None for f in FOOTS}
    return res


def compare(S, f, mutate=None):
    """z = (data - model) / sqrt(sd^2 + sem^2) for rows 1-20 of footing f; chi2 over CHI2_ROWS."""
    rows = []
    data = [(nm, v, e) for nm, v, e in DATA_RB] + DATA_G[f]
    model = S["rb"] + S["g"][f]
    for j, ((nm, v, e), m) in enumerate(zip(data, model)):
        if mutate is not None and j == mutate[0]:
            v = v + mutate[1] * e
        sig = math.hypot(e, m["sem"])
        rows.append(dict(row=j + 1, name=nm, data=v, sigma_data=e, model=m["mean"], sem=m["sem"], z=(v - m["mean"]) / sig))
    chi2 = float(sum(rows[j]["z"] ** 2 for j in CHI2_ROWS))
    return rows, chi2, all(abs(r["z"]) < 2 for r in rows)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--scr", required=True); ap.add_argument("--stage", required=True)
    ap.add_argument("--second", default=""); a = ap.parse_args()
    W = weights()
    P = load_rb(a.scr)
    Gp = load_g(a.scr)
    lines = []
    Pr = lambda s="": (print(s, flush=True), lines.append(s))
    if a.stage == "corners":
        mids = {p: summarise(P, [], W, p)["derived"]["mid_comb"]["mean"] for p in ONE + ["C"]}
        hi, lo = {}, {}
        for item, (pl, ph) in ITEMS.items():
            if mids[ph] >= mids[pl]:
                hi[item], lo[item] = (item, VAL[ph]), (item, VAL[pl])
            else:
                hi[item], lo[item] = (item, VAL[pl]), (item, VAL[ph])
        json.dump(dict(HI=hi, LO=lo, mid_comb_model=mids, note="chosen from model output only (criteria section 5)"),
                  open(os.path.join(HERE, "tr1_corners.json"), "w"), indent=1)
        print(json.dumps(dict(HI=hi, LO=lo, mids=mids), indent=1))
        return
    S = {p: summarise(P, Gp, W, p) for p in POPS10 + ["TW0", "TW2"]}
    RES = dict(criteria_commit="cc97183313", pops={p: v for p, v in S.items()}, corners=json.load(open(os.path.join(HERE, "tr1_corners.json"))))
    Pr("DR4TR1: standard unresolved inner binaries through the conditioned mocks (POST HOC, information only). kappa = 1/2 and 5.41 FITTED; "
       "footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory.")
    Pr(f"realisations: r_b {', '.join(f'{p} {S[p]['R_rb']}' for p in S)}; gamma {', '.join(f'{p} {S[p]['R_g']}' for p in S)}")
    # ---------------- table of every row for central, HI, LO
    for f in FOOTS:
        Pr(f"\n[{f}] rows (data | central | HI corner | LO corner; model = mean +- SEM; z = (data - model) / sigma)")
        rc, cc, _ = compare(S["C"], f); rh, ch, _ = compare(S["HI"], f); rl, cl, _ = compare(S["LO"], f)
        for x, y, z in zip(rc, rh, rl):
            Pr(f"  {x['row']:2d} {x['name']:<14s} {x['data']:+.4f} +- {x['sigma_data']:.4f} | {x['model']:+.4f} +- {x['sem']:.4f} (z {x['z']:+.1f}) | "
               f"{y['model']:+.4f} (z {y['z']:+.1f}) | {z['model']:+.4f} (z {z['z']:+.1f})")
        Pr(f"  chi2 over 18 rows (diagonal, information): central {cc:.1f}, HI {ch:.1f}, LO {cl:.1f}")
    # ---------------- every population: chi2, rows outside 2 sigma
    RES["compare"] = {}
    for f in FOOTS:
        Pr(f"\n[{f}] population: chi2 (18 rows), rows outside 2 sigma")
        RES["compare"][f] = {}
        for p in POPS10:
            rows, c2, ok = compare(S[p], f)
            bad = [f"{r['row']}({r['z']:+.1f})" for r in rows if abs(r["z"]) >= 2]
            RES["compare"][f][p] = dict(rows=rows, chi2=c2, all_within_2=ok)
            Pr(f"  {p:<5s} chi2 {c2:6.1f}  all within 2 sigma: {ok}; outside: {' '.join(bad)}")
    # ---------------- derived quantities
    Pr("\nderived (data | central | HI | LO), r_b footing-free")
    for k, (v, e) in DERIVED.items():
        c, h, l = (S[p]["derived"][k] for p in ("C", "HI", "LO"))
        Pr(f"  {k:<14s} {v:+.4f} +- {e:.4f} | {c['mean']:+.4f} +- {c['sem']:.4f} | {h['mean']:+.4f} | {l['mean']:+.4f}")
    for f in FOOTS:
        dg = DATA_G[f][1][1] - DATA_G[f][0][1]; eg = math.hypot(DATA_G[f][1][2], DATA_G[f][0][2])
        mg = {p: S[p]["g"][f][1]["mean"] - S[p]["g"][f][0]["mean"] for p in ("C", "HI", "LO")}
        Pr(f"  gamma shell - 250 [{f}] {dg:+.3f} +- {eg:.3f} | {mg['C']:+.3f} | {mg['HI']:+.3f} | {mg['LO']:+.3f}")
    # ---------------- words
    RES["words"] = {}
    for f in FOOTS:
        reproduce = [p for p in POPS10 if RES["compare"][f][p]["all_within_2"]]
        Q = []
        for k in ("close_comb", "mid_comb", "rise_comb"):
            v, e = DERIVED[k]
            Q.append((k, v, e, S["HI"]["derived"][k], S["LO"]["derived"][k], S["C"]["derived"][k]))
        for j, nm in ((0, "gamma 250 all"), (1, "gamma shell all")):
            _, v, e = DATA_G[f][j]
            Q.append((nm, v, e, S["HI"]["g"][f][j], S["LO"]["g"][f][j], S["C"]["g"][f][j]))
        short, over, rem = [], [], {}
        for nm, v, e, h, l, c in Q:
            zs = (v - h["mean"]) / math.hypot(e, h["sem"]); zo = (l["mean"] - v) / math.hypot(e, l["sem"])
            rem[nm] = dict(data=v, sigma=e, minus_HI=v - h["mean"], minus_HI_sigma=math.hypot(e, h["sem"]), z_short=zs,
                           minus_central=v - c["mean"], minus_central_sigma=math.hypot(e, c["sem"]), z_over_LO=zo)
            if zs >= 3:
                short.append(nm)
            if zo >= 3:
                over.append(nm)
        if reproduce:
            w = "STANDARD COMPANIONS REPRODUCE THE EXCESS"
        elif short and not over:
            w = "COMPANIONS FALL SHORT"
        elif over and not short:
            w = "COMPANIONS OVERSHOOT"
        else:
            w = "UNDECIDED"
        RES["words"][f] = dict(rule_word=w, reproducing=reproduce, short=short, over=over, remainders=rem)
        Pr(f"\n[{f}] rule: populations with all 20 rows within 2 sigma: {reproduce or 'none'}; FALL SHORT on {short or 'none'}; "
           f"OVERSHOOT on {over or 'none'} -> {w}")
        for nm, r in rem.items():
            Pr(f"  {nm:<16s} data - HI {r['minus_HI']:+.4f} +- {r['minus_HI_sigma']:.4f} (z {r['z_short']:+.1f}); data - central "
               f"{r['minus_central']:+.4f} +- {r['minus_central_sigma']:.4f}; LO - data z {r['z_over_LO']:+.1f}")
    # ---------------- twins
    tw = {}
    P0 = load_rb(a.scr)
    mx = 0.0
    for s in ("U", "V"):
        for d in P0.get(s, []):
            if "TW0" in d:
                mx = max(mx, float(np.nanmax(np.abs(np.array(d["TW0"]["rb"]["all"], float) - np.array(d["H0"]["rb"]["all"], float)))))
    for d in Gp:
        for s in ("250", "shell"):
            if "TW0" in d[s]:
                for g in d[s]["TW0"]["g"]:
                    for f in FOOTS:
                        a_, b_ = d[s]["TW0"]["g"][g][f], d[s]["H0"]["g"][g][f]
                        if np.isfinite(a_) or np.isfinite(b_):
                            mx = max(mx, abs(a_ - b_))
    tw["TW0"] = dict(max_abs=mx, pass_=mx <= 1e-12)
    ratio = S["TW2"]["derived"]["mid_comb"]["mean"] / S["C"]["derived"]["mid_comb"]["mean"]
    tw["TW2"] = dict(ratio_mid_comb=ratio, pass_=1.4 <= ratio <= 2.6)
    tm = {}
    for f in FOOTS:
        zs = {p: compare(S[p], f, mutate=(1, 5.0))[0][1]["z"] for p in POPS10}
        dchi = compare(S["C"], f, mutate=(1, 5.0))[1] - compare(S["C"], f)[1]
        tm[f] = dict(z_row2=zs, dchi2_central=dchi, pass_=all(abs(z) > 2 for z in zs.values()) and dchi >= 16)
    tw["TWm"] = tm
    if a.second and os.path.exists(a.second):
        sp = json.load(open(a.second))
        tw["second_path"] = {}
        for f in FOOTS:
            mm = S["C"]["g"][f][0]
            tol = max(2 * math.hypot(mm["sem"], sp[f]["sem"]), 0.03)
            tw["second_path"][f] = dict(main=mm["mean"], main_sem=mm["sem"], second=sp[f]["mean"], second_sem=sp[f]["sem"], tol=tol,
                                        pass_=abs(mm["mean"] - sp[f]["mean"]) <= tol)
    RES["twins"] = tw
    Pr("\ntwins")
    Pr(f"  TW0 (zero fraction = Newton): max |difference| {mx:.2e} -> {'PASS' if tw['TW0']['pass_'] else 'FAIL'}")
    Pr(f"  TW2 (fraction x 2): combined mid excess ratio {ratio:.2f} -> {'PASS' if tw['TW2']['pass_'] else 'FAIL'}")
    for f in FOOTS:
        Pr(f"  TWm [{f}] row 2 + 5 sigma: |z| over the ten populations min {min(abs(z) for z in tm[f]['z_row2'].values()):.1f}; central "
           f"chi2 +{tm[f]['dchi2_central']:.1f} -> {'PASS' if tm[f]['pass_'] else 'FAIL'}")
    if "second_path" in tw:
        for f in FOOTS:
            x = tw["second_path"][f]
            Pr(f"  second path [{f}] 250 pc gamma excess: main {x['main']:+.4f} +- {x['main_sem']:.4f}, second {x['second']:+.4f} +- "
               f"{x['second_sem']:.4f}, tol {x['tol']:.3f} -> {'PASS' if x['pass_'] else 'FAIL'}")
    allpass = tw["TW0"]["pass_"] and tw["TW2"]["pass_"] and all(tm[f]["pass_"] for f in FOOTS) and \
        all(v["pass_"] for v in tw.get("second_path", {"x": {"pass_": False}}).values())
    for f in FOOTS:
        RES["words"][f]["final"] = RES["words"][f]["rule_word"] if allpass else "NO WORD (twin failed)"
        Pr(f"  FINAL [{f}]: {RES['words'][f]['final']}")
    # ---------------- companion statistics
    Pr("\ncompanions (central): fraction of stars with an inner companion after selection, and redraw counts (first realisation)")
    for s in ("U", "V"):
        d = P.get(s, [])[0]
        Pr(f"  {s}: {d['C']['info']}")
    for s in ("250", "shell"):
        Pr(f"  {s}: {Gp[0][s]['C']['info']}")
    json.dump(RES, open(os.path.join(HERE, "tr1_results.json"), "w"), indent=1, default=str)
    open(os.path.join(HERE, "tr1_results.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
