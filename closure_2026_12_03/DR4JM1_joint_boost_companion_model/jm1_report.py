#!/usr/bin/env python3
"""DR4JM1 report: words (criteria section 5), twins (section 6), calibrated LR and goodness of fit, power, information rows.
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing."""
import sys
sys.dont_write_bytecode = True
import json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
sys.path.insert(0, HERE)
import jm1_fit as F  # noqa: E402
sys.path.pop(0)


def jl(name):
    p = os.path.join(OUT, name)
    return [json.loads(x) for x in open(p) if x.strip()] if os.path.exists(p) else []


def sd_log(q):
    return 0.5 * (math.log(q["q84"]) - math.log(q["q16"]))


def twin_eval(foot):
    T = jl(f"twins_{foot}.jsonl")
    tp = f"TP6_{foot}"
    res = {}
    a = [d for d in T if d["tw"] == "a"]
    if a:
        d = a[0]
        ok = abs(d["A"]["med"] - 1) < 2 * d["sigA"] and all(f["q16"] < 0.025 for f in d["f"])
        res["a"] = dict(pass_=bool(ok), A=d["A"]["med"], sigA=d["sigA"], f_q16=[f["q16"] for f in d["f"]], f_med=[f["med"] for f in d["f"]])
    res["b"] = {}
    for cb in F.TEMPL[foot]:
        z = [d["z0"] for d in T if d["tw"] == "b" and d["combo"] == cb]
        A = [d["A"]["med"] for d in T if d["tw"] == "b" and d["combo"] == cb]
        if z:
            ok = len(z) == 4 and max(abs(x) for x in z) < 3 and sum(abs(x) >= 2 for x in z) <= 1
            res["b"][cb] = dict(pass_=bool(ok), z0=z, A=A)
    c = [d for d in T if d["tw"] == "c"]
    if c:
        d = c[0]; pl = d["plant"]
        w = np.array([d["n"]])  # placeholder
        fb_pl = None
        sig_fb = math.sqrt(sum((0.5 * (f["q84"] - f["q16"])) ** 2 for f in d["f"]) / 9.0)
        # planted pair-weighted f: use the same tercile weights as the fitted one (counts of the sky)
        fb_pl = float(np.mean(pl["f"]))
        okA = abs(d["A"]["med"] - 1) < 2 * d["sigA"]
        okv = abs(math.log(d["vc"]["med"]) - math.log(pl["vc"])) < 2 * sd_log(d["vc"])
        okf = abs(np.mean([f["med"] for f in d["f"]]) - fb_pl) < 2 * sig_fb
        res["c"] = dict(pass_=bool(okA and okv and okf), A=d["A"]["med"], sigA=d["sigA"], vc=d["vc"]["med"], vc_plant=pl["vc"],
                        f_med=[f["med"] for f in d["f"]], f_plant=pl["f"])
    dd = [d for d in T if d["tw"] == "d"]
    if dd:
        d = dd[0]
        exc = int(np.sum(np.array(d["dev_cal"]) >= d["dev"]))
        res["d"] = dict(pass_=bool(exc == 0), dev=d["dev"], dev_cal_mean=float(np.mean(d["dev_cal"])), dev_cal_sd=float(np.std(d["dev_cal"])),
                        n_exceed=exc, p_cal=d["p_cal"])
    e = [d for d in T if d["tw"] == "e"]
    if e:
        d = e[0]
        sa = 0.5 * (d["alpha"]["q84"] - d["alpha"]["q16"])
        res["e"] = dict(pass_=bool(abs(d["alpha"]["med"] - 1.8) < 2 * sa), alpha=d["alpha"]["med"], sig=sa)
    return res


def word(r, tb_pass):
    z0, z1 = r["z0"], r["z1"]
    if z0 >= 3:
        w = "BOOST SEPARATED FROM COMPANIONS"
        if abs(z1) > 3:
            w += " + PREDICTED SIZE DISFAVOURED"
    elif abs(z1) > 3:
        w = "PREDICTED SIZE DISFAVOURED"
    elif abs(z0) < 2 and abs(z1) >= 2:
        w = "NO BOOST NEEDED"
    else:
        w = "UNDECIDED"
    edge = any(r[nm]["edge_frac"] > 0.05 for nm in ("k", "A", "alpha", "vc")) or any(f["edge_frac"] > 0.05 for f in r["f"])
    if edge:
        w += " (EDGE)"
    return w if tb_pass else f"NO WORD (twin b failed; the rule alone gives {w})"


def main():
    L, RES = [], {}
    P = lambda s="": (print(s), L.append(s))
    P("DR4JM1: one per-pair model (k, alpha, companions free per RUWE tercile, boost A x template common to all terciles), sample U 0.3-30 kAU.")
    P("POST HOC, information only, no weight for any registered label. " + F.HDR)
    for foot in F.FOOTS:
        tw = twin_eval(foot)
        RES[f"twins_{foot}"] = tw
        P(f"\n== footing {foot} ==")
        P("twins: " + "; ".join(f"{k} {'PASS' if v['pass_'] else 'FAIL'}" for k, v in tw.items() if k != "b")
          + "; b: " + ", ".join(f"{cb} {'PASS' if v['pass_'] else 'FAIL'} (z0 {', '.join(f'{x:+.2f}' for x in v['z0'])})" for cb, v in tw["b"].items()))
        P("| template | A (f per tercile) | z0 | z1 | A (f equal) | k | alpha | v_c km/s | f_1 / f_2 / f_3 | corr(A,C) | LR0 (p) | LR1 (p) | dev p | grid shift | word |")
        P("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for cb in F.TEMPL[foot]:
            pth = os.path.join(OUT, f"fit_{cb}.json")
            if not os.path.exists(pth):
                P(f"| {cb} | (missing) |"); continue
            r = json.load(open(pth))
            cal = jl(f"cal_{cb}.jsonl")
            c0 = [d["LR0"] for d in cal if d["pt"] == "A0"]; c1 = [d["LR1"] for d in cal if d["pt"] == "A1"]
            cf = [d for d in cal if d["pt"] == "free"]
            p0 = (sum(x >= r["LR0"] for x in c0) + 1) / (len(c0) + 1) if c0 else float("nan")
            p1 = (sum(x >= r["LR1"] for x in c1) + 1) / (len(c1) + 1) if c1 else float("nan")
            pd = (sum(d["dev"] >= r["deviance"] for d in cf) + 1) / (len(cf) + 1) if cf else float("nan")
            tb = tw["b"].get(cb, {}).get("pass_", False)
            wd = word(r, tb)
            M0, Mc = F.model(cb)
            pexp = F.summ(F.probs_at(M0, Mc, r["nodes"]["free"]) * np.bincount(F.blk_of_cell, weights=F.counts_of(F.data_counts()["cell"]),
                                                                               minlength=F.NBLK)[F.blk_of_cell])
            sc = F.summ_cmp(r["summ_data"], [d["summ"] for d in cf], pexp) if cf else None
            a = r["A"]; e = r["equal_f"]["A"]
            RES[cb] = dict(word=wd, A=a, z0=r["z0"], z1=r["z1"], sigA=r["sigA"], A_equal_f=e, sigA_equal_f=r["equal_f"]["sigA"],
                           z0_equal_f=r["equal_f"]["z0"], k=r["k"], alpha=r["alpha"], vc=r["vc"], f=r["f"], f_equal=r["equal_f"]["f"],
                           corr_A_C=r["corr_A_C"], corr_A_k=r["corr_A_k"], corr_A_vc=r["corr_A_vc"], corr_A_fbar=r["corr_A_fbar"],
                           C_med=r["C_med"], LR0=r["LR0"], p_LR0=p0, LR1=r["LR1"], p_LR1=p1, deviance=r["deviance"], p_dev=pd,
                           n_cal=[len(c0), len(c1), len(cf)], summ=sc, grid_shift_sig=r["grid_check_shift_sig"], alpha_split=r["alpha_split"],
                           nodes=r["nodes"], twin_b=tw["b"].get(cb), n_pairs=r["n_pairs"])
            P(f"| {cb} | {a['med']:+.3f} (+{a['q84'] - a['med']:.3f}/-{a['med'] - a['q16']:.3f}) | {r['z0']:+.2f} | {r['z1']:+.2f} | "
              f"{e['med']:+.3f} +- {r['equal_f']['sigA']:.3f} | {r['k']['med']:.4f} +- {0.5 * (r['k']['q84'] - r['k']['q16']):.4f} | "
              f"{r['alpha']['med']:.3f} +- {0.5 * (r['alpha']['q84'] - r['alpha']['q16']):.3f} | {r['vc']['med']:.3f} ({r['vc']['q16']:.3f}-{r['vc']['q84']:.3f}) | "
              f"{' / '.join(f'{x['med']:.3f}' for x in r['f'])} | {r['corr_A_C']:+.2f} | {r['LR0']:.2f} ({p0:.3f}) | {r['LR1']:.2f} ({p1:.3f}) | "
              f"{pd:.3f} | {r['grid_check_shift_sig']:+.3f} | {wd} |")
        tpf = json.load(open(os.path.join(OUT, f"fit_TP6_{foot}.json")))
        n0 = tpf["nodes"]["A0"]
        P(f"A = 0 fit (TP6 run): k node {n0['k']:.3f}, alpha {n0['alpha']:.2f}, v_c {n0['vc']:.2f}, f {[round(x, 3) for x in n0['f']]}")
        r = RES[f"TP6_{foot}"]
        if r["summ"]:
            for g in ("close", "wide"):
                s = r["summ"][g]
                P(f"GOF {g} (TP6, A free fit, {r['n_cal'][2]} skies): median vtilde data {s['med']['data']:.4f} vs model {s['med']['mock_mean']:.4f} "
                  f"(z {s['med']['z']:+.2f}); q75/q25 {s['w']['data']:.4f} vs {s['w']['mock_mean']:.4f} (z {s['w']['z']:+.2f}); angle x2 {s['ang']['x2']:.4f} "
                  f"(p {s['ang']['p_cal']:.3f})")
        asp = r["alpha_split"]
        P(f"alpha split (TP6, information): alpha_close {asp['alpha_close']['med']:.3f} (+{asp['alpha_close']['q84'] - asp['alpha_close']['med']:.3f}/-"
          f"{asp['alpha_close']['med'] - asp['alpha_close']['q16']:.3f}), alpha_wide {asp['alpha_wide']['med']:.3f}, A {asp['A']['med']:+.3f} "
          f"(+{asp['A']['q84'] - asp['A']['med']:.3f}/-{asp['A']['med'] - asp['A']['q16']:.3f})")
        for s, ri in tpf.get("info", {}).items():
            P(f"information row {s} (TP6, {ri['n_pairs']} pairs): A = {ri['A']['med']:+.3f} (+{ri['A']['q84'] - ri['A']['med']:.3f}/-"
              f"{ri['A']['med'] - ri['A']['q16']:.3f}), z0 {ri['z0']:+.2f}, z1 {ri['z1']:+.2f}; k {ri['k']['med']:.4f}; alpha {ri['alpha']['med']:.3f}; "
              f"v_c {ri['vc']['med']:.3f}; f {[round(x['med'], 3) for x in ri['f']]}")
            RES[f"info_{s}_{foot}"] = dict(A=ri["A"], z0=ri["z0"], z1=ri["z1"], k=ri["k"], alpha=ri["alpha"], vc=ri["vc"], f=ri["f"], n=ri["n_pairs"])
        pw = jl(f"power_{foot}.jsonl")
        prow = {}
        for sc_ in (1, 2, 5):
            z = np.array([d["z0"] for d in pw if d["scale"] == sc_]); A_ = np.array([d["Amed"] for d in pw if d["scale"] == sc_])
            sg = np.array([d["sigA"] for d in pw if d["scale"] == sc_])
            if len(z):
                prow[sc_] = dict(n=len(z), f2=float(np.mean(z >= 2)), f3=float(np.mean(z >= 3)), A_mean=float(A_.mean()), sigA_med=float(np.median(sg)))
                P(f"power TP6 A = 1 with fitted companions, sample x{sc_}: z0 >= 2 in {prow[sc_]['f2']:.2f}, >= 3 in {prow[sc_]['f3']:.2f} "
                  f"({len(z)} skies; mean A {prow[sc_]['A_mean']:.3f}, median sigma_A {prow[sc_]['sigA_med']:.3f})")
        RES[f"power_{foot}"] = prow
    sp = os.path.join(HERE, "jm1_second.json")
    if os.path.exists(sp):
        RES["second_path"] = json.load(open(sp))
        P("\n" + open(os.path.join(HERE, "jm1_second.out")).read().strip())
    json.dump(RES, open(os.path.join(HERE, "jm1_results.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "jm1_results.out"), "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
