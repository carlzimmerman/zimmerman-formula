#!/usr/bin/env python3
"""DR4TD2 data run (criteria FROZEN_CRITERIA.md, 263c937920).  One run, after td2_skies.py's and td2_twins.py's outputs are
committed.  Q1 matched profile; Q2 calibrated zero-distance limits per template, footing and companion population; Q3 step at
250 pc; Q4 D_UV per g_N bin; Q5 floored close pool and the rise; second path.  POST HOC, information only.  The data
statistics do not depend on the footing; templates are per footing, never pooled.
  caffeinate -i nice -n 17 python3 -I -B td2_run.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import td2_lib as Z  # noqa: E402
from td2_second import Second  # noqa: E402
sys.path.pop(0)
L = Z.L
lines = []
FORMS = ("L1", "L2", "D")


def P(s=""):
    print(s, flush=True); lines.append(s)


def main():
    t0 = time.time()
    P("DR4TD2 data run (POST HOC, information only). " + Z.HDR)
    TW = json.load(open(os.path.join(Z.HERE, "td2_twins.json")))
    g = TW["gates"]
    C = dict(sd=TW["sd"], bref=TW["bref"], pow=TW["pow"])
    ctx = Z.build(P)
    runs = ctx["runs"]
    vt = {t: ctx["R0"][t]["o"]["vt"] for t in Z.TAGS}
    ev = Z.evaluate(ctx, vt, "data", True, (("U", "P0"), ("V", "P0")), own=True)
    fa2 = json.load(open(os.path.join(L.HERE, "fa2_results.json")))
    dK4 = abs(ev["q4"]["DUV"][0] - fa2["Q1"]["D1"])
    P(f"K4 this lane's D_UV {ev['q4']['DUV'][0]:+.4f} +- {ev['q4']['DUV'][1]:.4f} equals DR4FA2's {fa2['Q1']['D1']:+.4f} (diff {dK4:.1e}): "
      f"{'PASS' if dK4 < 1e-4 else 'FAIL'}")
    if dK4 >= 1e-4:
        raise SystemExit("K4 failed")
    DUV = ev["q4"]["DUV"][0]
    rd = Z.readings(ev, C, ctx)
    sec = Second(ctx["smp"])
    e2 = sec.evaluate(sec.data_vt())
    f1 = ev["fit"][("P", "main")]
    spd = {"B": e2["B"] - f1["B"][0], "L1": e2["L1"] - f1["L1"][0], "S": e2["S"] - f1["S"][0]}
    spok = {k: abs(v) <= TW["second"]["tol"][k] for k, v in spd.items()}
    P("Second path on the data (path 2 - path 1, tolerance): " + "; ".join(
        f"{k} {spd[k]:+.5f} ({TW['second']['tol'][k]:.5f}) {'PASS' if spok[k] else 'FAIL'}" for k in spd))
    P("Twin gates (td2_twins.json): " + ", ".join(f"{k} {v}" for k, v in g.items()))
    RES = dict(criteria="263c937920", K4=dK4, DUV=ev["q4"]["DUV"], second=dict(diff=spd, ok=spok), gates=g)

    # ================= Q1
    P("\nQ1: the wide-pool profile at one common cell mix (each slice against its own sample's 64 Newton skies)")
    Q1 = {}
    for key in Z.Q1KEYS:
        ks = Z.kstr(key)
        r = runs.get(key)
        if r is None:
            P(f"  {ks}: no matched range"); Q1[ks] = dict(word="NOT DECIDABLE (no matched range)")
            continue
        pr, ft, cache = ev["prof"][key], ev["fit"][key], ctx["cache"][key]
        sl = [Z.SLICES9[j] for j in r["js"]]
        P(f"  grid {ks}: {sl[0][0]}-{sl[-1][1]} pc, {len(r['cells'])} common cells")
        P("    slice      pool  kept  frac  M_f(med)  x(pc)   matched level")
        for i, j in enumerate(r["js"]):
            P(f"    {str(Z.SLICES9[j]):10s} {r['npool'][i]:5d} {r['kept'][i]:5d} {r['frac'][i]:5.2f}  {cache['mf'][i]:.2f}     {cache['x'][i]:6.1f}  "
              f"{pr['l'][i]:+.4f} +- {pr['s'][i]:.4f}")
        for j, why in r["reasons"].items():
            P(f"    cannot include {Z.SLICES9[j]}: {why}")
        adj = [(pr["l"][i + 1] - pr["l"][i], math.hypot(pr["s"][i + 1], pr["s"][i])) for i in range(len(pr["l"]) - 1)]
        e2e = (pr["l"][-1] - pr["l"][0], math.hypot(pr["s"][-1], pr["s"][0]))
        rr = rd[ks]
        w = rr["word"]
        if key == ("P", "main"):
            if not g["Q1"]:
                w = "NO WORD (a gating twin failed); the rule alone gives " + w
            elif not spok["B"]:
                w = "NO WORD (second path failed); the rule alone gives " + w
        P(f"    adjacent matched differences: " + ", ".join(f"{a:+.4f}+-{s:.4f}" for a, s in adj))
        P(f"    end-to-end {e2e[0]:+.4f} +- {e2e[1]:.4f}; slope B {ft['B'][0]:+.4f} +- {ft['B'][1]:.4f} per 100 pc (sigma_eff {rr['se']:.4f}, "
          f"z {rr['z']:+.2f}; B_ref {C['bref'][ks]:+.4f}; power {C['pow'].get(ks, float('nan')):.1f}) -> {w}"
          + ("" if key == ("P", "main") else " (information)"))
        Q1[ks] = dict(range=[sl[0][0], sl[-1][1]], js=r["js"], ncell=len(r["cells"]), pool=r["npool"], kept=r["kept"], frac=r["frac"],
                      mf=cache["mf"], x=cache["x"], l=pr["l"], s=pr["s"], adj=adj, e2e=e2e, B=ft["B"], se=rr["se"], word=w,
                      ndrop=pr["ndrop"])
    Lv = np.array(TW["cov_P_main"]["cor"])
    P(f"  correlation between primary matched levels (16 Newton skies): off-diagonal mean {np.mean(Lv[~np.eye(len(Lv), dtype=bool)]):+.2f}")
    om = ev["own"]
    P("  own-mix nine-slice levels (DR4FA2 style, information): " + " ".join(f"{x:+.3f}" for x in om["l"])
      + f"; own-mix slope {om['B'][0]:+.4f} +- {om['B'][1]:.4f}; own-mix L1 {om['L1'][0]:+.4f} +- {om['L1'][1]:.4f}")
    P("  companion model matched profile P main (calibration means): " + "; ".join(
        f"{f} " + " ".join(f"{x:+.3f}" for x in TW["model_profiles"][f]["P_main"]) for f in ("N", "C", "HI", "LO")))
    RES["Q1"] = Q1
    RES["own"] = om

    # ================= Q2
    P("\nQ2: zero-distance limit on the matched profile, against calibrated limits (sigma_eff = max(own, SD over P's skies))")
    Q2 = {}
    for ks in ("P_main", "P_near"):
        key = tuple(ks.split("_"))
        if key not in ev["fit"]:
            continue
        Q2[ks] = {}
        CAL = TW["CAL"][ks]
        for form in FORMS:
            l, s = ev["fit"][key][form]
            row = dict(l=l, s=s, mu={f: (CAL[f][form]["mu"], CAL[f][form]["sem"]) for f in CAL}, words={})
            P(f"  {ks} {form}: data {l:+.4f} +- {s:.4f}; companions-only mu: " + ", ".join(
                f"{p} {CAL[p][form]['mu']:+.4f} (z {(l - CAL[p][form]['mu']) / math.hypot(max(s, CAL[p][form]['sd']), CAL[p][form]['sem']):+.2f})"
                for p in Z.POPS))
            for tp in Z.TEMPLATES:
                per = {}
                for p in Z.POPS:
                    cP, cT = CAL[p][form], CAL[f"{tp}_{p}"][form]
                    se = max(s, cP["sd"])
                    w, z = Z.q3_word(l, se, cP["mu"], cP["sem"], cT["mu"], cT["sem"])
                    gate = TW["G2"][ks][f"{tp}_{form}"][p]["gate"]
                    per[p] = dict(word=w, gate=gate, mu_T=cT["mu"], sig_eff=se, **z)
                words = {per[p]["word"] for p in Z.POPS}
                if not all(per[p]["gate"] for p in Z.POPS) or not g["Q2_TNb"]:
                    comb = "NO WORD (a gating twin failed)"
                elif ks == "P_main" and form == "L1" and not spok["L1"]:
                    comb = "NO WORD (second path failed)"
                else:
                    comb = words.pop() if len(words) == 1 else "DEPENDS ON THE COMPANION POPULATION"
                rule_alone = ({per[p]["word"] for p in Z.POPS}.pop() if len({per[p]["word"] for p in Z.POPS}) == 1
                              else "DEPENDS ON THE COMPANION POPULATION")
                row["words"][tp] = dict(combined=comb, rule_alone=rule_alone, per=per)
                P(f"      {tp}: " + "; ".join(f"{p}: mu_T+P {per[p]['mu_T']:+.4f}, sep {per[p]['sep']:+.2f}, z_T {per[p]['zT']:+.2f}, "
                                            f"z_P {per[p]['zC']:+.2f} -> {per[p]['word']}" for p in Z.POPS)
                  + f"  => {comb}" + ("" if ks == "P_main" else " (near run, information)"))
            Q2[ks][form] = row
    RES["Q2"] = Q2

    # ================= Q3
    P("\nQ3: the step at 250 pc on the primary common mix")
    r = runs[("P", "main")]
    pr = ev["prof"][("P", "main")]
    js = r["js"]
    st = rd["step"]
    if 3 in js and 4 in js:
        i3, i4 = js.index(3), js.index(4)
        db = (pr["l"][i4] - pr["l"][i3], math.hypot(pr["s"][i4], pr["s"][i3]))
        insU = [(pr["l"][i + 1] - pr["l"][i], math.hypot(pr["s"][i + 1], pr["s"][i])) for i in range(len(js) - 1) if js[i + 1] <= 3]
        insV = [(pr["l"][i + 1] - pr["l"][i], math.hypot(pr["s"][i + 1], pr["s"][i])) for i in range(len(js) - 1) if js[i] >= 4]
        ins = insU + insV
        w_ = np.array([1 / s ** 2 for _, s in ins]); m_ = float(np.sum(w_ * np.array([a for a, _ in ins])) / w_.sum())
        P(f"  boundary difference l(250-300) - l(200-250): {db[0]:+.4f} +- {db[1]:.4f}")
        P(f"  adjacent differences inside U: " + ", ".join(f"{a:+.4f}+-{s:.4f}" for a, s in insU) + "; inside V: "
          + ", ".join(f"{a:+.4f}+-{s:.4f}" for a, s in insV) + f"; weighted mean inside {m_:+.4f} +- {1 / math.sqrt(w_.sum()):.4f}")
    else:
        db, insU, insV, m_ = None, [], [], None
    c4 = ev["fit"][("P", "main")].get("C4")
    if c4:
        P(f"  local contrast C4 = d_boundary - 0.5 (d_below + d_above): {c4[0]:+.4f} +- {c4[1]:.4f} (Newton SD {C['sd']['P_main']['C4']:.4f})")
    w3 = st["word"]
    if not g["Q3"]:
        w3 = "NO WORD (a gating twin failed); the rule alone gives " + w3
    elif not spok["S"]:
        w3 = "NO WORD (second path failed); the rule alone gives " + w3
    bound = (st["S"] - 2 * st["se"], st["S"] + 2 * st["se"])
    P(f"  line + step fit: S = {st['S']:+.4f} +- {st['sS']:.4f} (sigma_eff {st['se']:.4f}, z {st['z']:+.2f}); S / D_UV = {st['S'] / DUV:+.2f}; "
      f"2-sigma interval [{bound[0]:+.4f}, {bound[1]:+.4f}] = [{bound[0] / DUV:+.2f}, {bound[1] / DUV:+.2f}] x D_UV; "
      f"power for a step of half D_UV {C['pow']['step']:.1f} (full D_UV {C['pow']['stepfull']:.1f}) -> {w3}")
    RES["Q3"] = dict(S=st["S"], sS=st["sS"], se=st["se"], z=st["z"], frac_DUV=st["S"] / DUV, bound=bound,
                     bound_frac=(bound[0] / DUV, bound[1] / DUV), boundary=db, insideU=insU, insideV=insV, inside_mean=m_, C4=c4,
                     power=C["pow"]["step"], power_full=C["pow"]["stepfull"], word=w3)

    # ================= Q4
    P("\nQ4: D_UV per g_N bin (DR4FA2's grid; matched M_abs inside each bin); sigma_eff = max(own, Newton SD)")
    q = ev["q4"]
    sdq = C["sd"]["q4"]
    for i, (v, s, n) in enumerate(q["bins"]):
        P(f"  g bin {i}: D {v:+.4f} +- {s:.4f} (sigma_eff {max(s, sdq['bins'][i]):.4f}, {n} cells)")
    P(f"  low (0-2) {q['low'][0]:+.4f} +- {q['low'][1]:.4f}; high (3-5) {q['high'][0]:+.4f} +- {q['high'][1]:.4f}; "
      f"low - high {q['LH'][0]:+.4f} +- {q['LH'][1]:.4f}; chi2 {rd['q4'].get('chi2', float('nan')):.2f} / {rd['q4'].get('dof', 0)} "
      f"(p {rd['q4'].get('p', float('nan')):.3f})")
    TT = TW["twins"]
    P("  predictions (mean D_i over twins, low to high): " + "; ".join(
        f"{pk} " + " ".join(f"{x:+.3f}" for x in TT[pk]["q4_bins"]) for pk in ("none", "tp6c", "tp6a", "boost", "trend", "low", "mix")))
    P("  companion model (twin skies): " + "; ".join(f"{p} " + " ".join(f"{x:+.3f}" for x in TW["companions"][p]["q4_bins"]) for p in ("C", "HI", "LO")))
    w4 = rd["q4"]["word"] if g["Q4"] else "NO WORD (a gating twin failed); the rule alone gives " + rd["q4"]["word"]
    P(f"  power: SAME on the trend plant {C['pow']['q4_same']:.1f}; ONLY LOW on the low-only plant {C['pow']['q4_low']:.1f} -> {w4}")
    RES["Q4"] = dict(bins=q["bins"], low=q["low"], high=q["high"], LH=q["LH"], info=rd["q4"], word=w4)

    # ================= Q5
    P("\nQ5: the close pool with a common angular floor (3.0 arcsec; 2.0 and 4.0 information) and the rise")
    Q5 = {}
    for ck in ("C3", "C2", "C4"):
        key = (ck, "main")
        r = runs.get(key)
        if r is None:
            P(f"  floor {ck}: no matched range"); Q5[ck] = dict(word="NOT DECIDABLE (no matched range)")
            continue
        pr, cache = ev["prof"][key], ctx["cache"][key]
        sl = [Z.SLICES9[j] for j in r["js"]]
        P(f"  floor {ck[1:]} arcsec: {sl[0][0]}-{sl[-1][1]} pc, {len(r['cells'])} common cells")
        for i, j in enumerate(r["js"]):
            P(f"    {str(Z.SLICES9[j]):10s} pool {r['npool'][i]:5d} kept {r['kept'][i]:5d} ({r['frac'][i]:.2f}) M_f {cache['mf'][i]:.2f} "
              f"close level {pr['l'][i]:+.4f} +- {pr['s'][i]:.4f}")
        for j, why in r["reasons"].items():
            P(f"    cannot include {Z.SLICES9[j]}: {why}")
        rc, rr_ = rd[f"{ck}_main"], rd[f"rise_{ck}"]
        wc, wr = rc["word"], rr_["word"]
        if ck == "C3" and not g["Q5"]:
            wc = "NO WORD (a gating twin failed); the rule alone gives " + wc
            wr = "NO WORD (a gating twin failed); the rule alone gives " + wr
        prr = ev["prof"].get(("rise", ck))
        P(f"    close slope {rc['B']:+.4f} +- {rc.get('sB', float('nan')):.4f} (sigma_eff {rc['se']:.4f}, z {rc['z']:+.2f}; B_ref "
          f"{C['bref'][f'{ck}_main']:+.4f}; power {C['pow'].get(f'{ck}_main', float('nan')):.1f}) -> {wc}" + ("" if ck == "C3" else " (information)"))
        if prr is not None:
            js_ = ev[("rise_js", ck)]
            P("    rise (wide matched - close matched): " + ", ".join(f"{Z.SLICES9[j][0]}-{Z.SLICES9[j][1]} {a:+.4f}+-{s:.4f}"
                                                                   for j, a, s in zip(js_, prr["l"], prr["s"])))
            P(f"    rise slope {rr_['B']:+.4f} +- {rr_.get('sB', float('nan')):.4f} (sigma_eff {rr_['se']:.4f}, z {rr_['z']:+.2f}; B_ref "
              f"{C['bref'][f'rise_{ck}']:+.4f}; power {C['pow'].get(f'rise_{ck}', float('nan')):.1f}) -> {wr}" + ("" if ck == "C3" else " (information)"))
        Q5[ck] = dict(js=r["js"], ncell=len(r["cells"]), kept=r["kept"], npool=r["npool"], frac=r["frac"], mf=cache["mf"], l=pr["l"], s=pr["s"],
                      B=rc["B"], se=rc["se"], word=wc, rise=(None if prr is None else dict(js=ev[("rise_js", ck)], l=prr["l"], s=prr["s"],
                                                                                         B=rr_["B"], se=rr_["se"], word=wr)))
    RES["Q5"] = Q5

    P("\nWORDS (data statistics the same on both footings):")
    P(f"  Q1 (primary grid, {Q1['P_main'].get('range')} pc): {Q1['P_main']['word']}")
    P(f"     variants (information): near run {Q1['P_near'].get('word')} over {Q1['P_near'].get('range')}; "
      f"A {Q1['A_main'].get('word')} over {Q1['A_main'].get('range')}; M (total mass) {Q1['M_main'].get('word')} over {Q1['M_main'].get('range')}")
    for tp in Z.TEMPLATES:
        P(f"  Q2 {tp} (L1): {Q2['P_main']['L1']['words'][tp]['combined']}; L2: {Q2['P_main']['L2']['words'][tp]['combined']}; "
          f"D: {Q2['P_main']['D']['words'][tp]['combined']}")
    P(f"  Q3: {RES['Q3']['word']}")
    P(f"  Q4: {RES['Q4']['word']}")
    P(f"  Q5 close pool (3.0 arcsec): {Q5['C3']['word']}; rise: {Q5['C3']['rise']['word'] if Q5['C3'].get('rise') else 'n/a'}")
    RES["words"] = dict(Q1=Q1["P_main"]["word"], Q2={tp: {form: Q2["P_main"][form]["words"][tp]["combined"] for form in FORMS} for tp in Z.TEMPLATES},
                        Q3=RES["Q3"]["word"], Q4=RES["Q4"]["word"], Q5_close=Q5["C3"]["word"],
                        Q5_rise=Q5["C3"]["rise"]["word"] if Q5["C3"].get("rise") else None)
    P(f"wall {time.time() - t0:.0f} s. No registered label changes. " + Z.HDR)
    json.dump(RES, open(os.path.join(Z.HERE, "td2_results.json"), "w"), indent=1, default=Z.jdump)
    open(os.path.join(Z.HERE, "td2_results.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
