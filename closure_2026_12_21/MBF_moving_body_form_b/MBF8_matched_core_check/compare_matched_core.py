#!/usr/bin/env python3
"""MBF8 matched-core check (FROZEN_LINES.md, POST HOC): compare MBF8 with a 0.3 r_M core against MBF7, by L1 and L2.

Reads out/MC03_*.json (this folder), MBF8's graded 0.25 r_M runs (../MBF8_circular_blind/out, read only) and MBF7's
F_TABLE.tsv (rows PHYS_ii, wide binary; read only). Writes COMPARE.md and compare.json here.
settled(), word() and same_t_diff() are MBF8's own rules (../MBF8_circular_blind/analyze.py), copied unchanged in
substance. Information only; adopts nothing; moves no gate word; footings never pooled.
"""
import csv, json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE8 = os.path.join(HERE, "..", "MBF8_circular_blind", "out")
F7 = os.path.join(HERE, "..", "MBF7_circular_numerics", "F_TABLE.tsv")
AU = 1.495978707e11
LINE = 0.05


def load(p):
    return json.load(open(p))


def series(d, i):
    t = np.array(d["record"]["t"])
    f = np.array([x[i] for x in d["record"]["f_efe"]])
    return t, f


def settled(d, window):
    out = []
    for i in range(len(d["f_efe_final"])):
        t, f = series(d, i)
        if f[-1] < 0.05:
            out.append(True)
            continue
        m = t >= t[-1] - window
        out.append(bool(np.max(np.abs(f[m] - f[-1])) <= 0.02))
    return out


def word(d, window, t_f_plunge, prefix="CIRCULAR-"):
    ci = d["inputs"]["compared"]
    f = d["f_efe_final"]
    st = settled(d, window)
    if f[ci] < 0.5:
        return prefix + "STRIPPED"
    if all(x >= 0.9 for x in f) and all(st) and (t_f_plunge is None or d["t_end"] >= 5 * t_f_plunge):
        return prefix + "LAW-KEPT"
    return prefix + "PARTIAL"


def same_t_diff(d1, d2, i):
    t1, f1 = series(d1, i)
    t2, f2 = series(d2, i)
    sp1 = np.median(np.diff(t1)) if len(t1) > 1 else 0
    sp2 = np.median(np.diff(t2)) if len(t2) > 1 else 0
    if sp1 >= sp2:
        tt = t1[t1 <= t2[-1]]
    else:
        tt = t2[t2 <= t1[-1]]
    return float(np.max(np.abs(np.interp(tt, t1, f1) - np.interp(tt, t2, f2)))) if len(tt) else None


def mbf7_rows():
    rows = {}
    with open(F7) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["group"] == "PHYS_ii" and r["system"] == "WB":
                rows.setdefault(r["footing"], []).append((float(r["r"]), float(r["f"]), r["settled"]))
    return {k: sorted(v) for k, v in rows.items()}


def main():
    m7 = mbf7_rows()
    res, L = {}, []
    L.append("# MBF8 matched-core check: comparison (written by compare_matched_core.py)")
    L.append("")
    L.append("POST HOC (FROZEN_LINES.md). Wide binary, circular orbit, multi-stream, MBF8's solver with MBF7's 0.3 r_M held "
             "core. Information only; adopts nothing; no gate word moves; footings never pooled.")
    L.append("")
    L.append("| footing | radius (kAU) | MBF8, core 0.3: f_EFE end | its core's own share | MBF7 f_EFE end | difference | "
             "line 0.05 | MBF8, core 0.25 (graded) | settled | word MBF8 0.3 / MBF7 |")
    L.append("|---|---|---|---|---|---|---|---|---|---|")
    for fo, ab in (("canonical", "can"), ("alt", "alt")):
        c = load(os.path.join(HERE, "out", f"MC03_C_WB_{ab}_MS.json"))
        g = load(os.path.join(LANE8, f"C_WB_{ab}_MS.json"))
        pfile = os.path.join(HERE, "out", f"MC03_P_WB_{ab}_MS.json")
        p = load(pfile) if os.path.exists(pfile) else None
        S = c["inputs"]
        ci = S["compared"]
        rk = S["radii"]
        tfp = p["t_f"][ci] if (p and p["t_f"][ci] is not None) else None
        window = tfp if tfp is not None else S["t_est"]
        st = settled(c, window)
        wd = word(c, window, tfp)
        idx = [int(np.argmin(np.abs(np.array(c["r_list"]) - r))) for r in rk]
        core = [c["Q_core_share"][j] for j in idx]
        rows7 = m7[fo]
        out = []
        for i, r in enumerate(rk):
            r7, f7, s7 = min(rows7, key=lambda x: abs(x[0] - r))
            assert abs(r7 - r) / r < 1e-3, (r7, r)
            f8 = c["f_efe_final"][i]
            d = f8 - f7
            kau = r * S["rM_m"] / (1e3 * AU)
            graded = i == ci
            ok = abs(d) <= LINE
            w7 = "CIRCULAR-STRIPPED" if f7 < 0.5 else "not STRIPPED"
            out.append(dict(r_kAU=kau, f8=f8, core_share=core[i], f7=f7, diff=d, within=ok, f8_graded025=g["f_efe_final"][i],
                            settled=st[i], graded=graded))
            L.append(f"| {fo} | {kau:.1f}{' (graded)' if graded else ''} | {f8:.4f} | {core[i]:.4f} | {f7:.4f} | {d:+.4f} | "
                     f"{'within' if ok else 'OUTSIDE'}{'' if graded else ' (information)'} | {g['f_efe_final'][i]:.4f} | "
                     f"{st[i]} | {wd if graded else ''}{' / ' + w7 if graded else ''} |")
        res[fo] = dict(radii=out, word_mbf8=wd, t_end_over_test=c["t_end_over_test"], stalled=c["stalled"],
                       hold_unsolvable_steps=c["hold_unsolvable_steps"], r_s=c["r_s"], r_s_over_core=c["r_s_over_core"],
                       t_f=c["t_f"], wall_s=c["wall_s"], absorbed=c["absorbed"],
                       L1=bool(out[ci]["within"]), L2=(wd == "CIRCULAR-STRIPPED" and out[ci]["f7"] < 0.5))
        if p is not None:
            res[fo]["plunge"] = dict(f_end=p["f_efe_final"], t_end_over_test=p["t_end_over_test"],
                                     circ_minus_plunge_end=[a - b for a, b in zip(c["f_efe_final"], p["f_efe_final"])],
                                     max_abs_same_t=[same_t_diff(c, p, i) for i in range(len(rk))],
                                     word=word(p, window, tfp, prefix="plunge "))
    L.append("")
    L.append("| footing | L1 (10 kAU within 0.05 of MBF7) | L2 (same word) | run end (t_est) | hold unsolvable steps | r_s / core | "
             "circular minus plunge, end (5 / 10 / 20 kAU) | largest abs, same times | plunge word |")
    L.append("|---|---|---|---|---|---|---|---|---|")
    for fo in ("canonical", "alt"):
        e = res[fo]
        pl = e.get("plunge")
        cmp_end = " / ".join(f"{x:+.4f}" for x in pl["circ_minus_plunge_end"]) if pl else "-"
        cmp_max = " / ".join(f"{x:.4f}" for x in pl["max_abs_same_t"]) if pl else "-"
        L.append(f"| {fo} | {'MET' if e['L1'] else 'MISSED'} | {'MET' if e['L2'] else 'MISSED'} | {e['t_end_over_test']:.2f} | "
                 f"{e['hold_unsolvable_steps']} | {e['r_s_over_core'] if e['r_s_over_core'] is None else round(e['r_s_over_core'], 2)} | "
                 f"{cmp_end} | {cmp_max} | {pl['word'] if pl else '-'} |")
    open(os.path.join(HERE, "COMPARE.md"), "w").write("\n".join(L) + "\n")
    json.dump(res, open(os.path.join(HERE, "compare.json"), "w"), indent=1)
    print("\n".join(L))


if __name__ == "__main__":
    main()
