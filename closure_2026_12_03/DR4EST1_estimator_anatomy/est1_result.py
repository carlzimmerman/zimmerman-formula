#!/usr/bin/env python3
"""DR4EST1 stage B (FROZEN_CRITERIA.md sections 3-6): references, the four data numbers, influence table, fixed-normalisation
Deltas, transfer table, twins, linear mixes (writes est1_mix.json), and with --final the direct mix verification, the CLI
second path and the words. POST HOC, information only.
  caffeinate -i nice -n 17 python3 -I -B est1_result.py <scratch_dir> [--final]
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."""
import sys, os
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import glob, itertools, json, math, re
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SCR = sys.argv[1]
FINAL = "--final" in sys.argv
FOOTS, SAMPLES = ("canonical", "alt"), ("250", "shell")
L = []
TP6 = {"canonical": 0.0725, "alt": 0.0900}
HDR = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."


def P(s=""):
    print(s, flush=True); L.append(s)


def wmean(r, s):
    r, s = np.asarray(r, float), np.asarray(s, float)
    ok = np.isfinite(r) & np.isfinite(s) & (s > 0)
    w = 1.0 / s[ok] ** 2
    return float(np.sum(r[ok] * w) / np.sum(w)), float(1.0 / math.sqrt(np.sum(w)))


def parts(prefix):
    return [json.load(open(f)) for f in sorted(glob.glob(os.path.join(SCR, f"{prefix}_k*.json")))]


def msd(x):
    x = np.asarray([v for v in x if v is not None and np.isfinite(v)], float)
    return float(np.mean(x)), float(np.std(x, ddof=1)), len(x)


def main():
    A = json.load(open(os.path.join(HERE, "est1_data_A.json")))
    KC = A["k_common"]
    PM = parts("main")
    R = {"k_common": KC}
    P("DR4EST1 stage B (POST HOC, information only; changes no registered word). " + HDR)
    P(f"Newton skies per sample: {len(PM)} (COMP in {sum(1 for p in PM if 'COMP' in p['250'])})")

    # ---------------- references and the four data numbers
    ref, D = {}, {}
    for s in SAMPLES:
        a = A["samples"][s]
        H0 = [p[s]["H0"] for p in PM]
        rbref = np.nanmean(np.array([h["rb"] for h in H0], float), axis=0)
        ref[(s, "rb")] = rbref
        sig = np.array(a["rb"]["sig"], float)
        ex, ee = wmean(np.array(a["rb"]["rb"]) - rbref, sig)
        D[(s, "rb")] = (ex, ee)
        for f in FOOTS:
            for est, get, dval, dsig in (("free", lambda h: h["g"][f], a[f]["g"], a[f]["s"]),
                                         ("k1", lambda h: h["gk"][f]["1"], a[f]["gk"]["1"][0], a[f]["gk"]["1"][1]),
                                         ("kc", lambda h: h["gk"][f]["kc"], a[f]["gk"]["kc"][0], a[f]["gk"]["kc"][1])):
                m, sd, n = msd([get(h) for h in H0])
                ref[(s, f, est)] = (m, sd)
                D[(s, f, est)] = (dval - m, max(dsig, sd), dval, m)
            ref[(s, f, "kap")] = msd([h["kap"][f] for h in H0])[:2]
    P("\n[1] the four data numbers (registered catalogues) and the fixed-normalisation refits")
    P("  sample | r_b excess | per footing: E-free gamma-hat (ref) Delta +- sigma | the fit's normalisation data / Newton skies | "
      "k = 1: raw (ref) Delta | k = k_common: raw (ref) Delta")
    R["data"] = {}
    for s in SAMPLES:
        row = {"rb": D[(s, "rb")]}
        txt = f"  {s:5s} | r_b {D[(s, 'rb')][0]:+.4f} +- {D[(s, 'rb')][1]:.4f}"
        for f in FOOTS:
            row[f] = {e: D[(s, f, e)] for e in ("free", "k1", "kc")}
            row[f]["kap"] = [A["samples"][s][f]["kap"], ref[(s, f, "kap")]]
            fr, k1, kc = D[(s, f, "free")], D[(s, f, "k1")], D[(s, f, "kc")]
            txt += (f" | {f[:3]} {fr[2]:.4f} ({fr[3]:.4f}) {fr[0]:+.4f}+-{fr[1]:.4f}; k {A['samples'][s][f]['kap']:.4f} / "
                    f"{ref[(s, f, 'kap')][0]:.4f}+-{ref[(s, f, 'kap')][1]:.4f}; k=1 {k1[2]:.4f} ({k1[3]:.4f}) {k1[0]:+.4f}+-{k1[1]:.4f}; "
                    f"k={KC[f]:.4f} {kc[2]:.4f} ({kc[3]:.4f}) {kc[0]:+.4f}+-{kc[1]:.4f}")
        R["data"][s] = row
        P(txt)
    P("  (UX1's broader samples, information: mid-pool r_b +0.0545 +- 0.0090 / +0.1071 +- 0.0073)")
    P("  profile and degeneracy (stage A): " + "; ".join(
        f"{s} {f[:3]} slope d gamma/d k {A['samples'][s][f]['slope_dg_dk']:+.3f}, corr {A['samples'][s][f]['corr']:+.3f}"
        for s in SAMPLES for f in FOOTS))
    NORM = {}
    for f in FOOTS:
        NORM[f] = {}
        for e in ("free", "k1", "kc"):
            d2, s2 = D[("250", f, e)][:2]; d5, s5 = D[("shell", f, e)][:2]
            diff, sd = d5 - d2, math.hypot(s2, s5)
            ok = bool(diff > 0 and abs(diff) < 2 * sd)
            NORM[f][e] = dict(diff=diff, sig=sd, z=diff / sd, same_order_as_rb=bool(diff > 0), consistent=bool(abs(diff) < 2 * sd), meets=ok)
            P(f"  {f:9s} {e:4s}: Delta_shell - Delta_250 = {diff:+.4f} +- {sd:.4f} ({diff / sd:+.2f} sigma); shell above 250 (r_b's "
              f"order: r_b shell - 250 = {D[('shell', 'rb')][0] - D[('250', 'rb')][0]:+.4f}): {'yes' if diff > 0 else 'no'}; "
              f"normalisation condition {'MET' if ok else 'not met'}" + (" (information: free k is the frozen fit)" if e == "free" else ""))
    R["norm"] = NORM

    # ---------------- influence table
    P("\n[2] influence: I = Delta(full) - Delta(without group); z against the Newton skies; UP = shift when the group counts twice; "
      "1 % = shift when the group's velocities are scaled by 1.01 (gamma: refined minimum; r_b: weighted excess)")
    R["influence"] = {}
    for s in SAMPLES:
        a = A["samples"][s]; H0 = [p[s]["H0"] for p in PM]
        sig0 = np.array(a["rb"]["sig"], float)
        ex_k_full = [wmean(np.array(h["rb"]) - ref[(s, "rb")], sig0)[0] for h in H0]
        for g, row in a["groups"].items():
            out = {"n": a["sizes"][g], "share": a["sizes"][g] / a["n"]}
            parts_txt = []
            for f in FOOTS:
                if f not in row["loo"]["g"]:
                    continue
                gfull = a[f]["g"]; rf = ref[(s, f, "free")][0]
                vals = {}
                for op in ("loo", "up"):
                    mref = np.nanmean([h["grp"][g][op]["g"][f] for h in H0])
                    dat = (gfull - rf) - (row[op]["g"][f] - mref)
                    mk = np.array([(h["g"][f] - rf) - (h["grp"][g][op]["g"][f] - mref) for h in H0], float)
                    mk = mk[np.isfinite(mk)]
                    sd = float(np.std(mk, ddof=1)) if len(mk) > 2 else float("nan")
                    vals[op] = (float(dat), float((dat - mk.mean()) / sd) if sd > 0 else float("nan"))
                d1 = row["s1"]["ref"][f] - a["base_refined"][f]
                out[f] = dict(I_loo=vals["loo"][0], z_loo=vals["loo"][1], up_shift=-vals["up"][0], z_up=vals["up"][1], resp1=d1)
                parts_txt.append(f"{f[:3]} I {vals['loo'][0]:+.4f} (z {vals['loo'][1]:+.1f}) UP {-vals['up'][0]:+.4f} 1% {d1:+.4f}")
            if "rb" in row["loo"]:
                vals = {}
                for op in ("loo", "up"):
                    rbm = np.nanmean(np.array([h["grp"][g][op]["rb"] for h in H0], float), axis=0)
                    sg = np.array(row[op]["sig"], float)
                    exd = wmean(np.array(row[op]["rb"]) - rbm, sg)[0]
                    exf = D[(s, "rb")][0]
                    dat = exf - exd
                    mk = np.array([ex_k_full[i] - wmean(np.array(h["grp"][g][op]["rb"]) - rbm, sg)[0] for i, h in enumerate(H0)], float)
                    sd = float(np.std(mk, ddof=1))
                    vals[op] = (float(dat), float((dat - mk.mean()) / sd))
                e1 = wmean(np.array(row["s1"]["rb"]) - ref[(s, "rb")], np.array(row["s1"]["sig"]))[0] - D[(s, "rb")][0]
                out["rb"] = dict(I_loo=vals["loo"][0], z_loo=vals["loo"][1], up_shift=-vals["up"][0], z_up=vals["up"][1], resp1=e1)
                parts_txt.append(f"r_b I {vals['loo'][0]:+.4f} (z {vals['loo'][1]:+.1f}) UP {-vals['up'][0]:+.4f} 1% {e1:+.4f}")
            R["influence"][f"{s}:{g}"] = out
            P(f"  {s:5s} {g:9s} {out['share']:5.3f} | " + " | ".join(parts_txt))
    # carriers
    P("  carriers (|z_loo| >= 3): " + "; ".join(
        f"{k} {st}" + f" z {v[st]['z_loo']:+.1f}" for k, v in R["influence"].items() for st in ("canonical", "alt", "rb")
        if st in v and np.isfinite(v[st]["z_loo"]) and abs(v[st]["z_loo"]) >= 3))

    # ---------------- transfer table
    P("\n[3] transfer: mean over skies of stat(input) - stat(Newton), paired; +- SE")
    INP = ["U4", "U8", "TP6", "TAIL", "COMP"]
    T = {}
    for s in SAMPLES:
        sig0 = np.array(A["samples"][s]["rb"]["sig"], float)
        for i in INP:
            for f in FOOTS:
                h = f"TP6_{f}" if i == "TP6" else i
                rows = [p[s] for p in PM if h in p[s]]
                for e, get in (("free", lambda x: x["g"][f]), ("k1", lambda x: x["gk"][f]["1"]), ("kc", lambda x: x["gk"][f]["kc"])):
                    dd = np.array([get(r[h]) - get(r["H0"]) for r in rows], float); dd = dd[np.isfinite(dd)]
                    T[(i, s, f, e)] = (float(dd.mean()), float(dd.std(ddof=1) / math.sqrt(len(dd))), len(dd))
                dd = np.array([wmean(np.array(r[h]["rb"]) - np.array(r["H0"]["rb"]), sig0)[0] for r in rows], float)
                T[(i, s, f, "rb")] = (float(dd.mean()), float(dd.std(ddof=1) / math.sqrt(len(dd))), len(dd))
    R["transfer"] = {"|".join(k): v for k, v in T.items()}
    for f in FOOTS:
        P(f"  {f}: input | gamma E-free 250 / shell | gamma k=1 250 / shell | gamma k=k_common 250 / shell | r_b 250 / shell")
        for i in INP:
            P(f"    {i:4s} | " + " | ".join(
                " / ".join(f"{T[(i, s, f, e)][0]:+.4f}+-{T[(i, s, f, e)][1]:.4f}" for s in SAMPLES) for e in ("free", "k1", "kc", "rb")))
        P(f"    data | " + " | ".join(" / ".join(f"{(D[(s, f, e)][0] if e != 'rb' else D[(s, 'rb')][0]):+.4f}" for s in SAMPLES)
                                    for e in ("free", "k1", "kc", "rb")))
    P("  the fit's normalisation under each input (mean over skies, data in brackets): " + "; ".join(
        f"{s} {f[:3]} " + " ".join(f"{i} {np.mean([p[s][('TP6_' + f) if i == 'TP6' else i]['kap'][f] for p in PM if (('TP6_' + f) if i == 'TP6' else i) in p[s]]):.4f}"
                                   for i in ["H0"] + INP) + f" [{A['samples'][s][f]['kap']:.4f}]" for s in SAMPLES for f in FOOTS))

    # ---------------- twins
    P("\n[4] twins")
    TW = {}
    for f in FOOTS:
        tu = all(T[(i, s, f, "rb")][0] >= 3 * T[(i, s, f, "rb")][1] for i in ("U4", "U8") for s in SAMPLES)
        tb_g = all(abs(T[("TP6", s, f, "free")][0] - TP6[f]) <= max(2 * T[("TP6", s, f, "free")][1], 0.02) for s in SAMPLES)
        tb_r = all(T[("TP6", s, f, "rb")][0] >= 3 * T[("TP6", s, f, "rb")][1] for s in SAMPLES)
        TW[f] = dict(TWU_rb=bool(tu), TWB_gamma=bool(tb_g), TWB_rb=bool(tb_r))
        P(f"  {f}: TW-U r_b bite (U4, U8, both samples >= 3 SE) {'PASS' if tu else 'FAIL'}; gamma E-free under U4 / U8: " + ", ".join(
            f"{s} {T[('U4', s, f, 'free')][0]:+.4f} / {T[('U8', s, f, 'free')][0]:+.4f}" for s in SAMPLES) + "; k = 1: " + ", ".join(
            f"{s} {T[('U4', s, f, 'k1')][0]:+.4f} / {T[('U8', s, f, 'k1')][0]:+.4f}" for s in SAMPLES) + " (reported as found)")
        P(f"  {f}: TW-B gamma E-free recovers {TP6[f]:.4f}: " + ", ".join(f"{s} {T[('TP6', s, f, 'free')][0]:+.4f}+-{T[('TP6', s, f, 'free')][1]:.4f}" for s in SAMPLES)
          + f" -> {'PASS' if tb_g else 'FAIL'}; r_b " + ", ".join(f"{s} {T[('TP6', s, f, 'rb')][0]:+.4f}+-{T[('TP6', s, f, 'rb')][1]:.4f}" for s in SAMPLES)
          + f" -> {'PASS' if tb_r else 'FAIL'}")
    PMU = parts("mut")
    if PMU:
        for s in SAMPLES:
            a = A["samples"][s]; H0 = [p[s]["H0"] for p in PM]
            sig0 = np.array(a["rb"]["sig"], float)
            fam = ["B_0", "B_1", "B_2"]
            res = {}
            for st in ("canonical", "alt", "rb"):
                caught = []
                for p in PMU:
                    mu = p[s]["MUT"]; zs = []
                    for g in fam:
                        if st == "rb":
                            rbm = np.nanmean(np.array([h["grp"][g]["loo"]["rb"] for h in H0], float), axis=0)
                            sg = np.array(a["groups"][g]["loo"]["sig"], float)
                            exf = lambda x: wmean(np.array(x["rb"]) - ref[(s, "rb")], sig0)[0]
                            exl = lambda x: wmean(np.array(x["grp"][g]["loo"]["rb"]) - rbm, sg)[0]
                        else:
                            rf = ref[(s, st, "free")][0]
                            mref = np.nanmean([h["grp"][g]["loo"]["g"][st] for h in H0])
                            exf = lambda x: x["g"][st] - rf
                            exl = lambda x: x["grp"][g]["loo"]["g"][st] - mref
                        mk = np.array([exf(h) - exl(h) for h in H0], float); mk = mk[np.isfinite(mk)]
                        zs.append((exf(mu) - exl(mu) - mk.mean()) / mk.std(ddof=1))
                    zs = np.array(zs)
                    caught.append(bool(np.nanargmax(np.abs(zs)) == 1 and abs(zs[1]) >= 3))
                res[st] = float(np.mean(caught))
            TW[f"M_{s}"] = res
            P(f"  TW-M {s}: B_1 caught (largest |z| in B and >= 3) in gamma can {res['canonical']:.2f}, alt {res['alt']:.2f}, r_b {res['rb']:.2f} "
              f"of {len(PMU)} skies -> " + ", ".join(f"{k} {'PASS' if v >= 0.8 else 'FAIL'}" for k, v in res.items()))
    R["twins"] = TW

    # ---------------- linear mixes
    P("\n[5] linear mixes (same amplitudes in both samples; a_i >= 0)")
    S_U = np.round(np.arange(0, 0.12001, 0.005), 4); A_T = np.round(np.arange(0, 3.0001, 0.1), 3)
    A_C = np.round(np.arange(0, 2.0001, 0.1), 3); A_L = np.round(np.arange(0, 0.20001, 0.01), 3)
    MIX = {}
    for f in FOOTS:
        keys = [("250", "free"), ("shell", "free"), ("250", "rb"), ("shell", "rb")]
        dat = np.array([D[(s, f, "free")][0] if e == "free" else D[(s, "rb")][0] for s, e in keys])
        sdat = np.array([D[(s, f, "free")][1] if e == "free" else D[(s, "rb")][1] for s, e in keys])

        def tr(i, s, e):
            return T[(i, s, f, e)][:2]

        def uni(sv, s, e):
            t4, e4 = tr("U4", s, e); t8, e8 = tr("U8", s, e)
            sv = np.asarray(sv, float)
            t = np.where(sv <= 0.04, sv / 0.04 * t4, t4 + (sv - 0.04) / 0.04 * (t8 - t4))
            se = np.where(sv <= 0.04, sv / 0.04 * e4, e4 + (sv - 0.04) / 0.04 * (e8 - e4))
            return t, np.abs(se)
        g_u, g_t, g_c, g_l = np.meshgrid(S_U, A_T, A_C, A_L, indexing="ij")
        pred, var = [], []
        for s, e in keys:
            tu, eu = uni(g_u, s, e)
            tt, et = tr("TP6", s, e); tc, ec = tr("COMP", s, e); tl, el = tr("TAIL", s, e)
            pred.append(tu + g_t * tt + g_c * tc + (g_l / 0.05) * tl)
            var.append(eu ** 2 + (g_t * et) ** 2 + (g_c * ec) ** 2 + ((g_l / 0.05) * el) ** 2)
        pred, var = np.array(pred), np.array(var)
        z = (dat[:, None, None, None, None] - pred) / np.sqrt(sdat[:, None, None, None, None] ** 2 + var)
        az = np.abs(z); mx = az.max(0); chi = (z ** 2).sum(0)
        rep = mx < 2
        if rep.any():
            idx = np.unravel_index(np.argmin(np.where(rep, mx, np.inf)), mx.shape); how = "reproduces (all four |z| < 2)"
        else:
            idx = np.unravel_index(np.argmin(chi), chi.shape); how = "NO mix reproduces; global chi2 minimum (information)"
        amps = dict(uni=float(S_U[idx[0]]), tp6=float(A_T[idx[1]]), comp=float(A_C[idx[2]]), tail=float(A_L[idx[3]]))
        zbest = z[(slice(None),) + idx]
        nr = {}
        for j, (s, e) in enumerate(keys):
            others = np.ones(mx.shape, bool)
            for jj in range(4):
                if jj != j:
                    others &= az[jj] < 2
            nr[f"{e}_{s}"] = float(az[j][others].min()) if others.any() else None
        # best single inputs and pairs (information)
        MIX[f] = dict(chosen=dict(amps=amps, z=zbest.tolist(), how=how, n_reproducing=int(rep.sum())), not_reached=nr,
                      data=dat.tolist(), sig=sdat.tolist())
        P(f"  {f}: {how}; {int(rep.sum())} of {rep.size} grid mixes reproduce. Chosen: uniform {amps['uni'] * 100:.1f} %, TP6 x {amps['tp6']:.1f}, "
          f"companions x {amps['comp']:.1f}, tail {amps['tail'] * 100:.0f} % -> z (gamma 250, gamma shell, r_b 250, r_b shell) "
          + " ".join(f"{x:+.2f}" for x in zbest))
        P(f"  {f}: smallest |z| of each number over mixes keeping the other three within 2 sigma: " + ", ".join(
            f"{k} {('%.2f' % v) if v is not None else 'no mix fits the other three'}" for k, v in nr.items()))
        # each input alone (information)
        for nm, sl in (("uniform", (slice(None), 0, 0, 0)), ("TP6", (0, slice(None), 0, 0)), ("companions", (0, 0, slice(None), 0)),
                       ("tail", (0, 0, 0, slice(None)))):
            cc = chi[sl]; i0 = int(np.argmin(cc))
            P(f"      alone, best {nm}: chi2 {cc[i0]:.1f}, z " + " ".join(f"{x:+.2f}" for x in z[(slice(None),) + tuple(i0 if isinstance(q, slice) else q for q in sl)]))
    R["mix"] = MIX
    mp_ = os.path.join(HERE, "est1_mix.json")
    old = json.load(open(mp_)) if os.path.exists(mp_) else {}
    newc = {f: MIX[f]["chosen"] for f in FOOTS}
    if FINAL and old.get("chosen") and any(old["chosen"][f]["amps"] != newc[f]["amps"] for f in FOOTS):
        P("  NOTE: the mix chosen now differs from the planted one in est1_mix.json; the planted one is verified below")
    if not FINAL:
        old["chosen"] = newc
        json.dump(old, open(mp_, "w"), indent=1)
    XM = json.load(open(mp_))

    # ---------------- final: verification, second path, words
    if FINAL:
        PX = parts("mix")
        P(f"\n[6] direct planting of the chosen mixes and of companions alone (D-EST1-03); "
          f"{len(PX)} skies per sample, paired with Newton skies of the same draws")
        VER = {}
        labels = [(f"MIX_{f}", XM["chosen"][f]["amps"]) for f in FOOTS] + [(f"MIX_{k}", v) for k, v in XM.get("extra", {}).items()]
        for lab, amps in labels:
            P(f"  {lab}: uniform {amps['uni'] * 100:.1f} %, TP6 x {amps['tp6']:.1f}, companions x {amps['comp']:.1f}, tail {amps['tail'] * 100:.0f} %")
            for f in FOOTS:
                zs = []
                for s in SAMPLES:
                    sig0 = np.array(A["samples"][s]["rb"]["sig"], float)
                    rows = [p[s] for p in PX if lab in p.get(s, {}) and "H0" in p[s]]
                    dg = np.array([r[lab]["g"][f] - r["H0"]["g"][f] for r in rows], float)
                    dr = np.array([wmean(np.array(r[lab]["rb"]) - np.array(r["H0"]["rb"]), sig0)[0] for r in rows], float)
                    for nm, dd, dv, sv in (("gamma", dg, D[(s, f, "free")][0], D[(s, f, "free")][1]), ("r_b", dr, D[(s, "rb")][0], D[(s, "rb")][1])):
                        t, se = float(np.nanmean(dd)), float(np.nanstd(dd, ddof=1) / math.sqrt(np.isfinite(dd).sum()))
                        zz = (dv - t) / math.hypot(sv, se); zs.append(zz)
                        VER[f"{lab}:{f}:{s}:{nm}"] = dict(model=t, se=se, data=dv, z=zz, n=len(rows), within2=bool(abs(zz) < 2))
                        P(f"    {f:9s} {s:5s} {nm:5s}: planted {t:+.4f} +- {se:.4f} (n {len(rows)}), data {dv:+.4f} +- {sv:.4f}, "
                          f"data - planted {dv - t:+.4f}, z {zz:+.2f} -> {'within 2 sigma' if abs(zz) < 2 else 'NOT within 2 sigma'}")
                VER[f"{lab}:{f}"] = bool(np.all(np.abs(zs) < 2))
            P(f"    -> all four within 2 sigma: canonical {'yes' if VER[f'{lab}:canonical'] else 'no'}, alt {'yes' if VER[f'{lab}:alt'] else 'no'}")
        for f in FOOTS:
            VER[f] = VER[f"MIX_{f}:{f}"]
        R["verify"] = VER
        P("\n[7] second path: the frozen pipeline's command line (wrapped; fixed-k lines)")
        SP = {}
        for s in SAMPLES:
            lp = os.path.join(SCR, f"cli_{s}.log")
            if not os.path.exists(lp):
                P(f"  {s}: CLI log missing -> NOT EVALUABLE"); continue
            for line in open(lp):
                m = re.match(r"\s+EST1 FIXED-K (canonical|alt) (1|kc) k=([0-9.]+) gamma_inf = ([0-9.]+) \+- ([0-9.]+)", line)
                if m:
                    f, nm = m.group(1), m.group(2)
                    gm, sm = A["samples"][s][f]["gk"][nm]
                    gc = float(m.group(4)); ok = abs(gc - gm) <= max(0.0025, sm / 2) + 1e-9
                    SP[f"{s}:{f}:{nm}"] = dict(cli=gc, cli_sig=float(m.group(5)), main=gm, agree=bool(ok))
                    P(f"  {s:5s} {f:9s} k={m.group(3)}: CLI {gc:.4f} +- {m.group(5)} vs main {gm:.4f} +- {sm:.4f} -> {'PASS' if ok else 'FAIL'}")
                m2 = re.match(r"\s+catalog \[a0 (canonical|alt footing)\]\s+gamma_inf = ([0-9.]+) \+- ([0-9.]+).*kappa=([0-9.]+)", line)
                if m2:
                    P(f"  {s:5s} CLI E-free {m2.group(1)}: {m2.group(2)} +- {m2.group(3)}, the fit's normalisation {m2.group(4)}")
        R["second_path"] = SP
        P("\n[8] words (per footing)")
        R["words"] = {}
        k1ok = all(A["samples"][s][f]["K1"] for s in SAMPLES for f in FOOTS)
        for f in FOOTS:
            normw = NORM[f]["k1"]["meets"] or NORM[f]["kc"]["meets"]
            respw = MIX[f]["chosen"]["how"].startswith("reproduces") and VER[f]
            rule = ("DISAGREEMENT EXPLAINED BY THE NORMALISATION" if normw else
                    "DISAGREEMENT EXPLAINED BY THE ESTIMATORS' RESPONSE" if respw else "DISAGREEMENT NOT EXPLAINED")
            tw = TW[f]["TWU_rb"] and TW[f]["TWB_gamma"] and TW[f]["TWB_rb"] and k1ok and all(
                v >= 0.8 for s in SAMPLES for v in TW.get(f"M_{s}", {"x": 0}).values())
            word = rule if tw else "NO WORD (twin failed)"
            R["words"][f] = dict(word=word, rule=rule, normalisation_condition=bool(normw), response_condition=bool(respw), twins_ok=bool(tw))
            P(f"  {f:9s}: **{word}**" + ("" if tw else f" (the rule alone: {rule})") + f"; normalisation condition {'met' if normw else 'not met'}, "
              f"response condition {'met' if respw else 'not met'}")
    json.dump(R, open(os.path.join(HERE, "est1_result.json" if FINAL else "est1_result_prelim.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "est1_result.out" if FINAL else "est1_result_prelim.out"), "w").write("\n".join(L) + "\n")
    P("Done. " + HDR)


if __name__ == "__main__":
    main()
